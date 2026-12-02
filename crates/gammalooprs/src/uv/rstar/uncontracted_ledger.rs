//! The per-diagram accounting of `GAMMALOOP_UNCONTRACTED_NUMERATOR` (U7a
//! delta: Astra's U7a verdict findings 1 and 4 and its timing note, helper
//! VH's round 2 R2-I1, R2-M2 and R2-M3; the beta project's
//! results/consolidation/U7-PLAN.md requirements 16 and 17).
//!
//! # The ledger of a diagram
//!
//! A diagram's records are counted in ONE ledger ([`DiagramLedger`]), keyed
//! by the graph name and the diagram key: the beta opens one per diagram job
//! with the diagram's integral index (the `NNNNNN` of `integral-NNNNNN.json`);
//! a root evaluation outside such a ledger opens its own
//! (`diagram=root#<n>`, a process-wide ordinal), so that two root
//! evaluations of one graph name never share or split a line (R2-M2). The
//! ledger is a thread-local stack of frames: an evaluation, the R* of its UV
//! children and their Δ-cache fills run on one thread (a plan computes its
//! children in a serial loop, a fill runs on the claiming thread), so every
//! record of the diagram lands in its frame, whichever of its root
//! evaluations (insertion surrogates included) made it. The frames are
//! restored on unwinding (a guard), so a panicking diagram never leaves a
//! frame to the next diagram of its worker. A record outside every frame of
//! its thread prints an `UNCONTRACTED_ORPHAN` line (never silently
//! uncounted).
//!
//! Every EXPECTED record (a remainder of an enabled kind at the hook) is
//! exactly one disposition:
//!
//! * `taken` (vakint's value, or a zero Δ, replaced today's);
//! * `error:<code>` (a refusal: the diagram fails; there are no designed
//!   refusals, tag `pre-removal/designed-declines`);
//! * `hit:<the fill's disposition>`: a Δ-cache hit serves a child Δ that
//!   another evaluation filled; the hit counts the fill's records with the
//!   fill's dispositions (so `expected` does not depend on the cache order),
//!   and prints one `UNCONTRACTED_CACHE_HIT` line. A hit whose fill left no
//!   note (a fill made with the switch off) is `hit:unchecked`.
//!
//! A K3 term that builds no record by design (`zero_loops`: Δ(γ) inserted,
//! no vakint call today; `order_zero`: K8) is not expected; the lines list
//! it as `no_record=<code>:<n>`.
//!
//! The close prints ONE `UNCONTRACTED_DISPOSITION` line per diagram and
//! enabled kind (also when nothing was expected, so a missing line is a
//! missing diagram) and one `UNCONTRACTED_SUMMARY` line per diagram.
//!
//! # Coverage
//!
//! An error outcome fails the diagram. A diagram-kind with expected records
//! must have taken them all (a hit whose fill left no note is `unchecked`
//! and fails the verdict). Over a run ([`RunTally`]), an enabled kind with no
//! taken record fails when the kind was named in a `:<kinds>` list. (The
//! check mode and its exception list `GAMMALOOP_UNCONTRACTED_EXCEPTIONS` are
//! removed: tag `pre-removal/designed-declines`.)
//!
//! # Resume evidence
//!
//! The close returns the dispositions as JSON (`u7a-disposition.v3`) for the
//! beta's integral record; [`resumed`] reads them back when the beta reuses
//! a saved record: matching evidence (the same switch identity, graph and
//! diagram, counts that pass the verdict again) re-prints its lines with
//! `source=checkpoint`; anything else makes the beta recompute the diagram.
//! The code that wrote the evidence is bound by the beta's checkpoint
//! identity (its pipeline fingerprint hashes every path dependency's
//! sources), so a rebuilt binary never reuses another binary's records.
//!
//! # Occurrence keys and `UNCONTRACTED_TIMING`
//!
//! Every hook occurrence of a record has a key, the same in an off and an on
//! run of one input: `occurrence=<digest>#<ordinal>`, the digest (FNV-1a
//! 64) of the graph, the diagram key, the kind, the evaluation path
//! (`root`, then `/child{<edges>}` per R* child fill), the integration id and
//! the forest-term label (`rem{<remaining edges>}ct{<child supports>}`; K3:
//! the correction, term, attempt and hard part), the ordinal counting equal
//! digests in the diagram. The record lines carry it with the record text's
//! digest (`record=`). `GAMMALOOP_UNCONTRACTED_TIMING=1` (any mode, off
//! included; nothing is computed without it in mode off) prints one
//! `UNCONTRACTED_TIMING` line per hook occurrence with the hook's wall time
//! and its route, for timing claims from uniquely paired off / on
//! occurrences only.

use std::{
    any::Any,
    cell::RefCell,
    collections::BTreeMap,
    sync::{
        Arc, LazyLock,
        atomic::{AtomicUsize, Ordering},
    },
    time::Instant,
};

use eyre::{Result, eyre};
use linnet::half_edge::subgraph::SuBitGraph;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use symbolica::atom::Atom;

use crate::{
    graph::Graph,
    model::Model,
    uv::counterterm_cache::{CacheLookup, CountertermCache},
};

use super::{
    plan::GraphRegion,
    uncontracted::{self, Attempt, Kind, Mode, Outcome, Switch},
};

// ---------------------------------------------------------------------------
// The switches of the ledger: strict (a no-op), the timing
// ---------------------------------------------------------------------------

/// The per-occurrence timing lines.
pub(crate) const TIMING_VARIABLE: &str = "GAMMALOOP_UNCONTRACTED_TIMING";

/// `GAMMALOOP_UNCONTRACTED_STRICT` (R2-I1): on and check always fail a
/// diagram on an error outcome, so `1` / `on` (and unset, empty) are
/// accepted as a no-op and `0` / `off` are refused with the reason.
pub(crate) fn parse_strict(value: Option<&str>) -> std::result::Result<(), String> {
    match value.map(str::trim) {
        None | Some("" | "1" | "on") => Ok(()),
        Some("0" | "off") => Err(format!(
            "{}={} is refused: the non-strict mode is removed (helper VH round 2 R2-I1); with {} on or check an error outcome always fails its diagram. Unset {} (1 is accepted as a no-op)",
            uncontracted::STRICT_VARIABLE,
            value.unwrap_or_default().trim(),
            uncontracted::VARIABLE,
            uncontracted::STRICT_VARIABLE
        )),
        Some(other) => Err(format!(
            "{} must be unset or 1 (a no-op; strict is the only behaviour), not `{other}`",
            uncontracted::STRICT_VARIABLE
        )),
    }
}

/// `GAMMALOOP_UNCONTRACTED_TIMING`: unset, empty, `0`, `off` (no lines) or
/// `1`, `on`.
pub(crate) fn parse_timing(value: Option<&str>) -> std::result::Result<bool, String> {
    match value.map(str::trim) {
        None | Some("" | "0" | "off") => Ok(false),
        Some("1" | "on") => Ok(true),
        Some(other) => Err(format!("{TIMING_VARIABLE} must be 0 or 1, not `{other}`")),
    }
}

/// The routes that produce the records of a kind (review of the U7a delta,
/// zero-comparison lens, finding 2): `child` records exist only when UV
/// children take the R* route (`GAMMALOOP_UV_CHILDREN` not `massive`),
/// `ir-hard` records only on the IR hard child route (`GAMMALOOP_IR_HARD`
/// `child` or `child-check`). `ir_quotient` is the decorated IR quotient's
/// route (`GAMMALOOP_IR_QUOTIENT`; `Err`: a value that variable refuses),
/// which the records of every kind can see ([`initialise`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Routes {
    pub uv_children_rstar: bool,
    pub ir_hard_child: bool,
    pub ir_quotient: std::result::Result<super::top_mass::IrQuotient, String>,
    /// `GAMMALOOP_IR_DIRAC_CLOSURE`.
    pub ir_dirac: std::result::Result<super::ir_dirac::IrDiracMode, String>,
}

impl Routes {
    /// The production routes (both on, the quotient by R*, the IR Dirac
    /// closure on).
    pub(crate) const PRODUCTION: Routes = Routes {
        uv_children_rstar: true,
        ir_hard_child: true,
        ir_quotient: Ok(super::top_mass::IrQuotient::Rstar),
        ir_dirac: Ok(super::ir_dirac::IrDiracMode::On),
    };
}

/// The value of `GAMMALOOP_IR_QUOTIENT` that selects `route`.
fn ir_quotient_name(route: super::top_mass::IrQuotient) -> &'static str {
    use super::top_mass::IrQuotient;
    match route {
        IrQuotient::Off => "off",
        IrQuotient::Massive => "massive",
        IrQuotient::Rstar => "rstar",
        IrQuotient::Auto => "auto",
        IrQuotient::Check => "check",
    }
}

/// What the switch's initialisation checks besides the switch itself
/// ([`uncontracted::validate`]): the timing switch (every mode, off
/// included: it keys an off run's occurrences), and with the switch on or
/// check `GAMMALOOP_UNCONTRACTED_STRICT`, an enabled kind whose route is
/// off (refused: the kind would expect nothing, a check that compares
/// nothing), the PINT6 dump (refused in on and check: every record would
/// decline `pint6_dump`; since the pre-review of the U7a delta, finding 7,
/// mode on too) and the exception list (on and check: mode on applies the
/// all-declined rule too; read here), and `GAMMALOOP_IR_QUOTIENT` other
/// than `rstar` (refused in on and check: helper VH's C7 settings
/// exception E2), and with `ir-hard` enabled `GAMMALOOP_IR_DIRAC_CLOSURE=off`
/// (refused in on and check: quark-line K3 records would decline
/// `vakint:open_spinor` by the setting). With the switch off nothing else is
/// read, as before the switch existed. `pint6` is whether
/// `PINT6_CLOSURE_DUMP` is set, `routes` the routes in force; the values
/// are the environment's.
///
/// U8: under a DEFAULT switch (the variable unset, [`Switch::is_default`])
/// none of these settings refuses the run: a setting the user wrote wins
/// over a default. A kind whose route is off (`ir-hard` off the IR hard
/// child route, `ir-hard` with `GAMMALOOP_IR_DIRAC_CLOSURE=off`) is DROPPED
/// ([`Initialised::dropped`]); a setting that would refuse or fail every
/// kind (`GAMMALOOP_IR_QUOTIENT` other than `rstar`,
/// `GAMMALOOP_UV_CHILDREN=massive`, `PINT6_CLOSURE_DUMP`) turns the switch
/// OFF ([`Initialised::demoted`]). Both are printed as notices.
/// Every written value (`on`, `check`, a list) keeps the refusals exactly.
pub(crate) fn initialise(
    switch: Switch,
    strict: Option<&str>,
    timing: Option<&str>,
    routes: impl FnOnce() -> Routes,
    pint6: impl FnOnce() -> bool,
) -> std::result::Result<Initialised, String> {
    parse_timing(timing)?;
    if switch.mode == Mode::Off {
        return Ok(Initialised::off(None));
    }
    let mut switch = switch;
    let mut dropped = Vec::new();
    parse_strict(strict)?;
    if switch.enabled_kinds().is_empty() {
        return Err(format!(
            "{}: `{}` enables no kind this build emits (inert: {}); the switch would build no record",
            uncontracted::VARIABLE,
            switch.mode.as_str(),
            switch
                .inert_kinds()
                .iter()
                .map(|kind| kind.as_str())
                .collect::<Vec<_>>()
                .join(",")
        ));
    }
    let routes = routes();
    // massive UV children under a DEFAULT switch: OFF as a whole (beta's
    // ruling of 2026-11-23: a default must never fail a configuration that
    // succeeds with the switch off). The massive children's Δ reach the
    // records of the other kinds as insertions (measured on the gate sets
    // L2 / L3 with the default on: root `insertion_nonlocal` and vakint
    // `UnsupportedTensor`, ir-hard `UnsupportedTensor`), so dropping child
    // alone would fail diagrams that succeed off. A written value keeps
    // today's behaviour: an enabled child is refused below, the other kinds
    // run and their errors fail the diagram.
    if switch.is_default() && !routes.uv_children_rstar {
        return Ok(Initialised::off(Some("uv_children:massive".to_owned())));
    }
    for (kind, active, variable) in [
        (
            Kind::Child,
            routes.uv_children_rstar,
            "GAMMALOOP_UV_CHILDREN=massive",
        ),
        (
            Kind::IrHard,
            routes.ir_hard_child,
            "GAMMALOOP_IR_HARD (not child or child-check)",
        ),
    ] {
        if switch.enabled(kind) && !active && switch.is_default() {
            switch = switch.without(kind);
            dropped.push((kind, "route_off"));
        } else if switch.enabled(kind) && !active {
            return Err(format!(
                "{}={}:{} enables `{}`, whose route is off ({variable}): the kind would expect no record and its check would compare nothing; enable the route or drop the kind from the list",
                uncontracted::VARIABLE,
                switch.mode.as_str(),
                switch
                    .enabled_kinds()
                    .iter()
                    .map(|kind| kind.as_str())
                    .collect::<Vec<_>>()
                    .join(","),
                kind.as_str()
            ));
        }
    }
    // helper VH's C7, settings exception E2 (c7-normalisation.md sections
    // 7-8): only the R* quotient route. The massive route's Z̃_F(G/γ)
    // (`massive`, `off`, `check`, which uses the massive value, and `auto`,
    // massive for every quotient of at most four loops) carries non-local
    // log(m_uv_vacuum) pieces that cancel only in the complete sum
    // (`ir_hard_child`'s `equal_mod_log_mUV`), and m_uv_vacuum is not a
    // mass symbol of the records (no `insertion_mass_symbol`). Z̃ enters
    // the R̄ of every UV child with an IR correction (the IR rearrangement
    // of the child's R*), whose Δ the records of EVERY kind carry as `ct:`
    // insertions (root: the root's children; child: the child's; ir-hard:
    // the hard part's), and it multiplies the K3 values after the call. So
    // refused for any kind list, at start-up: a per-record decline would be
    // setting-wide (pre-review of the U7a delta, finding 7). The start-up
    // refusal is not the only defence: under `rstar` a quotient the R*
    // route declines (`IR_QUOTIENT ... declined=`) still falls back to the
    // massive Z̃ (`massive_declined`), so a Δ with m_uv_vacuum (polynomial
    // or in a log) is the record's ERROR `insertion_nonlocal`
    // (`uncontracted::nonlocal_form`).
    match &routes.ir_quotient {
        Ok(super::top_mass::IrQuotient::Rstar) => {}
        Ok(route) if switch.is_default() => {
            return Ok(Initialised::off(Some(format!(
                "ir_quotient:{}",
                ir_quotient_name(*route)
            ))));
        }
        Ok(route) => {
            return Err(format!(
                "{}={}:{} with GAMMALOOP_IR_QUOTIENT={} is refused: the massive quotient route's Z̃_F carries non-local log(m_uv_vacuum) pieces that cancel only in the complete sum, and Z̃ enters the Δ of every UV child with an IR correction, which the records of every kind carry as insertions (C7 settings exception E2); unset GAMMALOOP_IR_QUOTIENT or set it to rstar (production)",
                uncontracted::VARIABLE,
                switch.mode.as_str(),
                switch
                    .enabled_kinds()
                    .iter()
                    .map(|kind| kind.as_str())
                    .collect::<Vec<_>>()
                    .join(","),
                ir_quotient_name(*route)
            ));
        }
        Err(error) => {
            return Err(format!("{}: {error}", uncontracted::VARIABLE));
        }
    }
    // review of the follow-ups (ledger lens, finding 3): without the IR
    // Dirac closure a hard part's open quark line stays open, so every
    // quark-line K3 record declines the designed `vakint:open_spinor`
    // because of a setting, while gluon-line K3 records of the same class
    // compare: a setting-caused decline of a sub-class that neither the
    // kind-wide nor the class rule sees. Refused with `ir-hard` enabled.
    if switch.enabled(Kind::IrHard) {
        match &routes.ir_dirac {
            Ok(super::ir_dirac::IrDiracMode::Off) if switch.is_default() => {
                switch = switch.without(Kind::IrHard);
                dropped.push((Kind::IrHard, "ir_dirac_off"));
            }
            Ok(super::ir_dirac::IrDiracMode::Off) => {
                return Err(format!(
                    "{}={}:{} with GAMMALOOP_IR_DIRAC_CLOSURE=off is refused: the hard part's open quark line stays open, so every quark-line K3 record would decline vakint:open_spinor because of the setting while the gluon-line records compare; unset GAMMALOOP_IR_DIRAC_CLOSURE or set it to on (production) or check, or drop ir-hard from the list",
                    uncontracted::VARIABLE,
                    switch.mode.as_str(),
                    switch
                        .enabled_kinds()
                        .iter()
                        .map(|kind| kind.as_str())
                        .collect::<Vec<_>>()
                        .join(",")
                ));
            }
            Ok(_) => {}
            Err(error) => {
                return Err(format!("{}: {error}", uncontracted::VARIABLE));
            }
        }
    }
    let pint6 = pint6();
    if pint6 && switch.is_default() {
        return Ok(Initialised::off(Some("pint6_dump".to_owned())));
    }
    if pint6 {
        // mode on too since the pre-review of the U7a delta (finding 7): a
        // setting-wide decline would make it fall back entirely
        return Err(format!(
            "{}={} with PINT6_CLOSURE_DUMP set is refused: the PINT6 dump keeps today's records, so no record would be taken; unset one of them",
            uncontracted::VARIABLE,
            switch.mode.as_str(),
        ));
    }
    Ok(Initialised {
        switch,
        dropped,
        demoted: None,
    })
}

/// What the switch's initialisation gives ([`initialise`]).
#[derive(Clone, Debug)]
pub(crate) struct Initialised {
    /// The switch in force: the one given, or (U8, a default switch only)
    /// with dropped kinds or off.
    pub switch: Switch,
    /// U8: the default kinds dropped by a setting, with the reason
    /// (`route_off`, `ir_dirac_off`).
    pub dropped: Vec<(Kind, &'static str)>,
    /// U8: why a default switch was turned off (`ir_quotient:<route>`,
    /// `uv_children:massive`, `pint6_dump`).
    pub demoted: Option<String>,
}

impl Initialised {
    fn off(demoted: Option<String>) -> Self {
        Self {
            switch: Switch::OFF,
            dropped: Vec::new(),
            demoted,
        }
    }
}

/// U8: the text of the notice for a default kind dropped by a setting.
pub(crate) fn dropped_text(kind: Kind, reason: &str) -> String {
    match (kind, reason) {
        (Kind::Child, "route_off") => {
            "the default kind child is off: GAMMALOOP_UV_CHILDREN=massive turns its route off"
                .to_owned()
        }
        (Kind::IrHard, "route_off") => {
            "the default kind ir-hard is off: GAMMALOOP_IR_HARD (not child or child-check) turns its route off".to_owned()
        }
        (Kind::IrHard, "ir_dirac_off") => {
            "the default kind ir-hard is off: GAMMALOOP_IR_DIRAC_CLOSURE=off leaves the hard part's quark line open".to_owned()
        }
        (kind, reason) => format!("the default kind {} is off ({reason})", kind.as_str()),
    }
}

/// `GAMMALOOP_UNCONTRACTED_TIMING=1`: the per-occurrence timing lines.
pub(crate) fn timing_enabled() -> bool {
    // validated at the switch's initialisation (a bad value refuses the run
    // at start-up); a value that is not unicode is off
    static TIMING: LazyLock<bool> = LazyLock::new(|| {
        parse_timing(std::env::var(TIMING_VARIABLE).ok().as_deref())
            .unwrap_or_else(|error| panic!("{error}"))
    });
    TEST_TIMING
        .with(std::cell::Cell::get)
        .unwrap_or_else(|| *TIMING)
}

thread_local! {
    static TEST_TIMING: std::cell::Cell<Option<bool>> = const { std::cell::Cell::new(None) };
}

/// Tests: run `f` with the timing lines `on` on this thread.
#[cfg(test)]
pub(crate) fn with_timing<T>(on: bool, f: impl FnOnce() -> T) -> T {
    struct Restore(Option<bool>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0;
            TEST_TIMING.with(|slot| slot.set(previous));
        }
    }
    let _restore = Restore(TEST_TIMING.with(|slot| slot.replace(Some(on))));
    f()
}

/// The identity of the switch for a checkpoint (`None` off): the mode, the
/// enabled kinds and strictness (always, R2-I1); e.g.
/// `on:root,child,ir-hard:strict`. The
/// beta appends it to its computation fingerprint (U7a.1 (i)); the code
/// (gammaloop, vakint) is bound there by the beta's source provenance,
/// which hashes the sources of every path dependency (pre-review of the
/// U7a delta, finding 1).
pub(crate) fn identity_of(switch: Switch) -> Option<String> {
    if switch.mode == Mode::Off {
        return None;
    }
    let kinds = switch
        .enabled_kinds()
        .iter()
        .map(|kind| kind.as_str())
        .collect::<Vec<_>>()
        .join(",");
    let mut identity = format!("{}:{kinds}:strict", switch.mode.as_str());
    // U7c (K5): the hole-cut mode decides which surrogate records exist (a
    // resumed run under another mode recomputes; delta pre-review N3)
    if switch.enabled(Kind::Surrogate) {
        identity.push_str(&format!(
            ":hole_cut={}",
            uncontracted::k5::hole_cut_name(uncontracted::k5::hole_cut())
        ));
    }
    if let Some(witness) = witness() {
        identity.push_str(&format!(":witness={witness}"));
    }
    Some(identity)
}

/// The identity of the switch in force ([`identity_of`]).
pub(crate) fn current_identity() -> Option<String> {
    identity_of(uncontracted::switch())
}

/// FNV-1a 64 of the concatenated parts (a field separator between them).
pub(crate) fn fnv64<'a>(parts: impl IntoIterator<Item = &'a [u8]>) -> u64 {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for (n, part) in parts.into_iter().enumerate() {
        if n > 0 {
            hash ^= 0x1f;
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
        for byte in part {
            hash ^= u64::from(*byte);
            hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    hash
}

// ---------------------------------------------------------------------------
// Counts and frames
// ---------------------------------------------------------------------------

/// The records of one kind in a frame: the dispositions (exclusive; module
/// doc) and what the attempts gave.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct Counts {
    /// Records that reached the hook (a hit: its fill's records).
    pub expected: usize,
    /// Records built and handed to vakint, or refused before (this frame).
    pub attempted: usize,
    /// Attempts vakint evaluated (outcome uncontracted) and zero Δs.
    pub uncontracted: usize,
    pub zero: usize,
    /// Disposition -> records (`taken`, `error:<code>`, `hit:<...>`).
    pub classes: BTreeMap<String, usize>,
    /// K3 terms of the kind that build no record by design, by code
    /// (`zero_loops`: Δ(γ) inserted, no vakint call today; `order_zero`: K8):
    /// not expected and never compared, today's path takes them.
    #[serde(default)]
    pub no_record: BTreeMap<String, usize>,
    /// Remainders of this kind that reached a hook while the kind is not
    /// enabled (inert: today's path, never expected): listed on the
    /// summary line as `inert=<kind>:<n>`, so a remainder classified into an
    /// inert kind is visible (review of the U7a delta, zero-comparison lens,
    /// finding 3).
    #[serde(default)]
    pub inert: usize,
    /// The same dispositions by record class, the record's frame shape
    /// ([`uncontracted::Attempt::shape`]: `K1`, `K2`, `K3`; a hit: its
    /// fill's, `hit:`-prefixed): shape -> disposition -> records. Only a
    /// reported attempt has a shape: a [`Section`]'s reclassification moves
    /// the shaped records as it moves the kind's ([`reclassify`]).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub shapes: BTreeMap<String, BTreeMap<String, usize>>,
    /// K5 (U7c): insertion-surrogate evaluations of the diagram under the
    /// enabled kind ([`k5_site`]); a diagram-kind with sites but no expected
    /// record fails ([`verdict`]): its records missed the hook.
    #[serde(default)]
    pub sites: usize,
}

impl Counts {
    fn add(&mut self, class: impl Into<String>, n: usize) {
        if n > 0 {
            *self.classes.entry(class.into()).or_default() += n;
        }
    }

    fn add_shape(&mut self, shape: &str, class: impl Into<String>, n: usize) {
        if n > 0 {
            *self
                .shapes
                .entry(shape.to_owned())
                .or_default()
                .entry(class.into())
                .or_default() += n;
        }
    }

    fn merge(&mut self, other: &Counts) {
        self.expected += other.expected;
        self.attempted += other.attempted;
        self.uncontracted += other.uncontracted;
        self.zero += other.zero;
        for (class, n) in &other.classes {
            self.add(class.clone(), *n);
        }
        for (code, n) in &other.no_record {
            *self.no_record.entry(code.clone()).or_default() += n;
        }
        self.inert += other.inert;
        for (shape, classes) in &other.shapes {
            for (class, n) in classes {
                self.add_shape(shape, class.clone(), *n);
            }
        }
        self.sites += other.sites;
    }

    fn class(&self, name: &str) -> usize {
        self.classes.get(name).copied().unwrap_or(0)
    }

    /// The classes `<prefix><rest>` as `rest -> n`.
    fn with_prefix(&self, prefix: &str) -> BTreeMap<String, usize> {
        self.classes
            .iter()
            .filter_map(|(class, n)| Some((class.strip_prefix(prefix)?.to_owned(), *n)))
            .collect()
    }

    fn accounted(&self) -> usize {
        self.classes.values().sum()
    }

    /// `unchecked` records and any record no disposition accounts for.
    fn unchecked(&self) -> usize {
        self.class("unchecked") + self.expected.saturating_sub(self.accounted())
    }
}

/// A frame of this thread's ledger stack.
enum Scope {
    /// A diagram (closed by its [`DiagramLedger`]), with the ordinals of its
    /// occurrence digests.
    Diagram {
        graph: String,
        diagram: String,
        ordinals: BTreeMap<u64, usize>,
        /// The special scope (`surrogate`, `quotient`, `ir-hard`) this
        /// thread was in when the beta opened the ledger: a scope left set
        /// by an earlier diagram (Astra U7a finding 3), whose records would
        /// all be classified into it. The close fails the diagram.
        leaked: Option<Kind>,
    },
    /// A Δ-cache fill: its counts become the fill's note and join the frame
    /// below.
    Fill,
    /// One IR correction on the child route ([`Section`]): its K3 records
    /// join the frame below when it ends, reclassified when the correction
    /// declines.
    Section,
}

struct Frame {
    id: usize,
    scope: Scope,
    counts: BTreeMap<Kind, Counts>,
}

thread_local! {
    static FRAMES: RefCell<Vec<Frame>> = const { RefCell::new(Vec::new()) };
    /// The evaluation path (module doc), one entry per R* child fill.
    static PATH: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
    /// The occurrences of the hooks in progress (innermost last).
    static HOOKS: RefCell<Vec<Current>> = const { RefCell::new(Vec::new()) };
}

static FRAME_IDS: AtomicUsize = AtomicUsize::new(1);

/// Whether the ledger runs: the switch on or check, or the timing lines.
pub(crate) fn active() -> bool {
    uncontracted::switch().mode != Mode::Off || timing_enabled()
}

fn push(scope: Scope) -> usize {
    let id = FRAME_IDS.fetch_add(1, Ordering::Relaxed);
    FRAMES.with(|frames| {
        frames.borrow_mut().push(Frame {
            id,
            scope,
            counts: BTreeMap::new(),
        })
    });
    id
}

/// Remove the frame `id` (and any frame left above it); never panics (it
/// runs on unwinding).
fn pop(id: usize) -> Option<Frame> {
    FRAMES
        .try_with(|frames| {
            let mut frames = frames.try_borrow_mut().ok()?;
            let at = frames.iter().rposition(|frame| frame.id == id)?;
            let mut popped = frames.split_off(at);
            Some(popped.swap_remove(0))
        })
        .ok()
        .flatten()
}

/// `f` on the innermost frame (nothing without one: a record outside any
/// diagram or fill, e.g. a test calling the emitter directly).
fn with_top(f: impl FnOnce(&mut Frame)) {
    let _ = FRAMES.try_with(|frames| {
        if let Ok(mut frames) = frames.try_borrow_mut()
            && let Some(frame) = frames.last_mut()
        {
            f(frame);
        }
    });
}

fn with_counts(kind: Kind, f: impl FnOnce(&mut Counts)) {
    let mut counted = false;
    with_top(|frame| {
        counted = true;
        f(frame.counts.entry(kind).or_default())
    });
    if !counted && uncontracted::switch().mode != Mode::Off {
        // a record outside every diagram ledger and fill of this thread (a
        // test calling the emitter directly; in a run, a thread the ledger
        // does not reach): loud, never silently uncounted
        eprintln!(
            "UNCONTRACTED_ORPHAN kind={} thread={}",
            kind.as_str(),
            std::thread::current().name().unwrap_or("?")
        );
    }
}

/// The innermost diagram frame's graph and key (`-` outside one).
fn diagram_key() -> (String, String) {
    FRAMES
        .try_with(|frames| {
            frames.try_borrow().ok().and_then(|frames| {
                frames.iter().rev().find_map(|frame| match &frame.scope {
                    Scope::Diagram { graph, diagram, .. } => Some((graph.clone(), diagram.clone())),
                    Scope::Fill | Scope::Section => None,
                })
            })
        })
        .ok()
        .flatten()
        .unwrap_or_else(|| ("-".to_owned(), "-".to_owned()))
}

fn in_diagram() -> bool {
    FRAMES.with(|frames| {
        frames
            .borrow()
            .iter()
            .any(|frame| matches!(frame.scope, Scope::Diagram { .. }))
    })
}

/// The next ordinal of `digest` in the innermost diagram frame.
fn next_ordinal(digest: u64) -> usize {
    FRAMES.with(|frames| {
        let mut frames = frames.borrow_mut();
        match frames
            .iter_mut()
            .rev()
            .find_map(|frame| match &mut frame.scope {
                Scope::Diagram { ordinals, .. } => Some(ordinals),
                Scope::Fill | Scope::Section => None,
            }) {
            Some(ordinals) => {
                let ordinal = ordinals.entry(digest).or_default();
                *ordinal += 1;
                *ordinal
            }
            None => 0,
        }
    })
}

// ---------------------------------------------------------------------------
// The records
// ---------------------------------------------------------------------------

/// A remainder of the enabled `kind` reached the hook.
pub(super) fn expect(kind: Kind) {
    with_counts(kind, |counts| counts.expected += 1);
}

/// A remainder of `kind` reached a hook while the kind is not enabled
/// (switch on or check): counted as inert, today's path takes it.
pub(super) fn inert(kind: Kind) {
    if uncontracted::switch().mode != Mode::Off {
        with_counts(kind, |counts| counts.inert += 1);
    }
}

/// The disposition of one reported attempt ([`uncontracted::report`]):
/// `taken` (a value or a zero) or `error:<code>`.
pub(super) fn record(attempt: &Attempt, _mode: Mode) {
    with_counts(attempt.kind, |counts| {
        counts.attempted += 1;
        let class = match &attempt.outcome {
            Outcome::Value(_) => {
                counts.uncontracted += 1;
                "taken".to_owned()
            }
            Outcome::Zero => {
                counts.zero += 1;
                "taken".to_owned()
            }
            Outcome::Error(decline) => format!("error:{}", decline.code),
        };
        counts.add_shape(attempt.shape, class.clone(), 1);
        counts.add(class, 1);
    });
}

/// Tests: one attempt of `kind` that vakint evaluated and the route took.
#[cfg(test)]
pub(crate) fn record_value(kind: Kind) {
    with_counts(kind, |counts| {
        counts.attempted += 1;
        counts.uncontracted += 1;
        counts.add("taken", 1);
    });
}

/// vakint's unknown-master refusal of an attempt of `kind` (a hard error).
pub(super) fn record_unknown_masters(kind: Kind) {
    with_counts(kind, |counts| {
        counts.attempted += 1;
        counts.add("error:unknown_masters", 1);
    });
}

/// A K3 term of the enabled `kind` that builds no record by design (not
/// expected: listed as `no_record=`).
pub(super) fn record_no_record(kind: Kind, code: &str) {
    with_counts(kind, |counts| {
        *counts.no_record.entry(code.to_owned()).or_default() += 1
    });
}

/// What a Δ-cache fill noted: the records it evaluated, by kind, and where.
#[derive(Clone, Debug)]
pub(crate) struct FillNote {
    pub counts: BTreeMap<Kind, Counts>,
    pub graph: String,
    pub diagram: String,
    pub path: String,
}

/// GAMMALOOP_DELTA_STORE (delta-store lane): a fill's note as JSON, so a
/// store hit in another process stands for the fill's records as a memory
/// hit does.
pub(crate) fn note_to_json(note: &(dyn Any + Send + Sync)) -> Option<String> {
    let note = note.downcast_ref::<FillNote>()?;
    let counts = note
        .counts
        .iter()
        .map(|(kind, counts)| (kind.as_str(), counts))
        .collect::<BTreeMap<_, _>>();
    serde_json::to_string(&json!({
        "counts": counts, "graph": note.graph, "diagram": note.diagram, "path": note.path,
    }))
    .ok()
}

/// The note of [`note_to_json`] back (`None`: unreadable, a miss).
pub(crate) fn note_from_json(text: &str) -> Option<Arc<dyn Any + Send + Sync>> {
    let value: Value = serde_json::from_str(text).ok()?;
    let mut counts = BTreeMap::new();
    for (name, kind_counts) in value["counts"].as_object()? {
        let kind = Kind::ALL.into_iter().find(|kind| kind.as_str() == name)?;
        counts.insert(
            kind,
            serde_json::from_value::<Counts>(kind_counts.clone()).ok()?,
        );
    }
    Some(Arc::new(FillNote {
        counts,
        graph: value["graph"].as_str()?.to_owned(),
        diagram: value["diagram"].as_str()?.to_owned(),
        path: value["path"].as_str()?.to_owned(),
    }))
}

/// A Δ-cache fill in progress (with the switch on or check).
struct FillFrame {
    id: usize,
    done: bool,
}

impl FillFrame {
    fn push() -> Self {
        Self {
            id: push(Scope::Fill),
            done: false,
        }
    }

    /// The fill's counts join the frame below and become its note.
    fn finish(mut self) -> FillNote {
        self.done = true;
        let counts = Self::merge_down(self.id);
        let (graph, diagram) = diagram_key();
        FillNote {
            counts,
            graph,
            diagram,
            path: current_path(),
        }
    }

    fn merge_down(id: usize) -> BTreeMap<Kind, Counts> {
        let counts = pop(id).map(|frame| frame.counts).unwrap_or_default();
        for (kind, counts) in &counts {
            let counts = counts.clone();
            with_counts(*kind, |below| below.merge(&counts));
        }
        counts
    }
}

impl Drop for FillFrame {
    fn drop(&mut self) {
        if !self.done {
            Self::merge_down(self.id);
        }
    }
}

/// A Δ-cache hit on `support` of `graph`: the fill's records join this
/// frame as `hit:<their disposition>` (`hit:unchecked` for one Δ whose fill
/// left no note, under every enabled cacheable kind), and one
/// `UNCONTRACTED_CACHE_HIT` line says what the hit stands for.
fn hit(note: Option<&FillNote>, graph: &Graph, support: &SuBitGraph) {
    let switch = uncontracted::switch();
    let mut stands = BTreeMap::<Kind, Counts>::new();
    match note {
        Some(note) => {
            for (kind, fill) in &note.counts {
                let counts = stands.entry(*kind).or_default();
                counts.expected += fill.expected;
                for (class, n) in &fill.classes {
                    let class = if class.starts_with("hit:") {
                        class.clone()
                    } else {
                        format!("hit:{class}")
                    };
                    counts.add(class, *n);
                }
                for (shape, classes) in &fill.shapes {
                    for (class, n) in classes {
                        let class = if class.starts_with("hit:") {
                            class.clone()
                        } else {
                            format!("hit:{class}")
                        };
                        counts.add_shape(shape, class, *n);
                    }
                }
            }
        }
        None => {
            for kind in switch.enabled_kinds() {
                if kind != Kind::Root {
                    let counts = stands.entry(kind).or_default();
                    counts.expected += 1;
                    counts.add("hit:unchecked", 1);
                }
            }
        }
    }
    let records = stands.values().map(|counts| counts.expected).sum::<usize>();
    for (kind, counts) in &stands {
        with_counts(*kind, |below| below.merge(counts));
    }
    if records == 0 {
        return;
    }
    let (here_graph, diagram) = diagram_key();
    let fill = stands
        .iter()
        .flat_map(|(kind, counts)| {
            counts.classes.iter().map(move |(class, n)| {
                format!(
                    "{}/{}:{n}",
                    kind.as_str(),
                    class.strip_prefix("hit:").unwrap_or(class)
                )
            })
        })
        .collect::<Vec<_>>()
        .join(",");
    print(format!(
        "UNCONTRACTED_CACHE_HIT graph={here_graph} diagram={diagram} path={} support={{{}}} child_graph={} records={records} fill={fill} fill_graph={} fill_diagram={} fill_path={}",
        current_path(),
        super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(graph, support)),
        graph.name,
        note.map_or("none", |note| note.graph.as_str()),
        note.map_or("none", |note| note.diagram.as_str()),
        note.map_or("none", |note| note.path.as_str()),
    ));
}

/// `cache.counterterm_with` for an R* child Δ (`RStarPlan::rstar_child_counterterm`):
/// with the switch on or check, the fill is a ledger frame and leaves its
/// note with the entry, and a hit counts the fill's records
/// ([`hit`]); the evaluation path names the child inside the fill. Off
/// (without the timing lines): exactly `cache.counterterm_with`.
pub(super) fn through_cache(
    cache: &CountertermCache,
    graph: &Graph,
    support: &SuBitGraph,
    model: &Model,
    settings_key: String,
    compute: impl FnOnce() -> Result<Atom>,
) -> Result<Atom> {
    // Terminal sink (H9, I2): no counterterm cache inside a terminal lowering.
    super::sink::refuse_if_armed("through_cache")?;
    if uncontracted::switch().mode == Mode::Off {
        let kind = crate::uv::counterterm_cache::KeyKind::RstarChildDelta;
        if !timing_enabled() {
            return cache.counterterm_with_kind(graph, support, model, settings_key, kind, compute);
        }
        return cache.counterterm_with_kind(graph, support, model, settings_key, kind, || {
            let _path = ChildPath::enter(graph, support);
            compute()
        });
    }
    let kind = crate::uv::counterterm_cache::KeyKind::RstarChildDelta;
    let (value, lookup) =
        cache.counterterm_noted(graph, support, model, settings_key, kind, || {
            let _path = ChildPath::enter(graph, support);
            let fill = FillFrame::push();
            let value = compute();
            let note = fill.finish();
            value.map(|value| (value, Arc::new(note) as Arc<dyn Any + Send + Sync>))
        })?;
    if let CacheLookup::Hit(note) = &lookup {
        hit(
            note.as_deref()
                .and_then(|note| note.downcast_ref::<FillNote>()),
            graph,
            support,
        );
    }
    Ok(value)
}

/// How an IR correction on the child route ended ([`Section::close`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum SectionEnd {
    /// The correction's value is the child route's: the K3 records keep
    /// their dispositions.
    Kept,
    /// The route declined the correction by its own reason (`moments:`,
    /// `dirac_*`, `mass_power`, `depth:`, ...) after its K3 records ran:
    /// each taken record becomes an error (the decline follows the new
    /// values; pre-review of the U7a delta, finding 4), and the correction
    /// fails (there is no other IR route).
    RouteDeclined(String),
}

/// The code head of a decline reason: up to its first `:` (`depth:3` ->
/// `depth`), whitespace-free.
fn reason_head(reason: &str) -> String {
    reason
        .split(':')
        .next()
        .unwrap_or_default()
        .chars()
        .filter(|c| !c.is_whitespace())
        .collect()
}

/// One IR correction on the child route, a frame of the diagram ledger
/// (review of the U7a delta: refusal-integrity findings 2 and 4,
/// values-and-off finding 1; pre-review findings 3 and 4). Its K3 records
/// join the frame below when it closes; when the route declines the
/// correction ([`SectionEnd::RouteDeclined`]) after its records ran, each
/// `taken` record becomes the ERROR `error:ir_hard_route:<reason head>` and
/// the close returns the failure: the lines never say `taken` for a value
/// that did not enter the result.
///
/// Dropped without a close (an error return or an unwind), the counts join
/// the frame below unchanged.
pub(super) struct Section {
    id: usize,
    done: bool,
}

impl Section {
    /// A section with the switch on (`None` off).
    pub(super) fn open() -> Option<Self> {
        (uncontracted::switch().mode != Mode::Off).then(|| Self {
            id: push(Scope::Section),
            done: false,
        })
    }

    /// Close the section by `end`; `Err` (the correction's failure, already
    /// in the counts as an error) when records were taken before a decline.
    pub(super) fn close(mut self, end: SectionEnd) -> Result<()> {
        self.done = true;
        let mut counts = pop(self.id).map(|frame| frame.counts).unwrap_or_default();
        let mut errors = Vec::new();
        for (kind, counts) in counts.iter_mut() {
            if let Some(error) = reclassify(counts, &end) {
                errors.push(format!("kind={}: {error}", kind.as_str()));
            }
        }
        for (kind, counts) in &counts {
            with_counts(*kind, |below| below.merge(counts));
        }
        if errors.is_empty() {
            return Ok(());
        }
        Err(eyre!(
            "UNCONTRACTED: the IR hard child route declined after it took the uncontracted K3 values ({}); {}",
            match &end {
                SectionEnd::RouteDeclined(reason) => reason.as_str(),
                SectionEnd::Kept => "?",
            },
            errors.join("; ")
        ))
    }
}

/// The reclassification of one kind's counts of a [`Section`] by its end;
/// the error it makes, if any. Every move is made in the record classes
/// ([`Counts::shapes`]) too.
fn reclassify(counts: &mut Counts, end: &SectionEnd) -> Option<String> {
    match end {
        SectionEnd::Kept => None,
        SectionEnd::RouteDeclined(reason) => {
            let class = format!("error:ir_hard_route:{}", reason_head(reason));
            let taken = move_records(counts, "taken", &class);
            (taken > 0).then(|| format!("{taken} taken records became {class}"))
        }
    }
}

/// Move the `from` records of `counts` to `to`, in the kind's classes and
/// in every record class; the records moved (the kind's).
fn move_records(counts: &mut Counts, from: &str, to: &str) -> usize {
    let records = counts.classes.remove(from).unwrap_or(0);
    counts.add(to, records);
    move_shaped(counts, from, to);
    records
}

/// Move the `from` records to `to` in every record class of `counts`.
fn move_shaped(counts: &mut Counts, from: &str, to: &str) {
    for classes in counts.shapes.values_mut() {
        if let Some(records) = classes.remove(from).filter(|records| *records > 0) {
            *classes.entry(to.to_owned()).or_default() += records;
        }
    }
}

impl Drop for Section {
    fn drop(&mut self) {
        if !self.done
            && let Some(frame) = pop(self.id)
        {
            for (kind, counts) in &frame.counts {
                with_counts(*kind, |below| below.merge(counts));
            }
        }
    }
}

/// The evaluation path inside an R* child fill.
struct ChildPath;

impl ChildPath {
    fn enter(graph: &Graph, support: &SuBitGraph) -> Self {
        let segment = format!(
            "{}/child{{{}}}",
            current_path(),
            super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(graph, support))
        );
        PATH.with(|path| path.borrow_mut().push(segment));
        ChildPath
    }
}

impl Drop for ChildPath {
    fn drop(&mut self) {
        let _ = PATH.try_with(|path| {
            if let Ok(mut path) = path.try_borrow_mut() {
                path.pop();
            }
        });
    }
}

/// The evaluation path of this thread (`root` outside every child fill).
pub(super) fn current_path() -> String {
    PATH.try_with(|path| path.try_borrow().ok().and_then(|path| path.last().cloned()))
        .ok()
        .flatten()
        .unwrap_or_else(|| "root".to_owned())
}

// ---------------------------------------------------------------------------
// The diagram ledger
// ---------------------------------------------------------------------------

/// One diagram's ledger (module doc): opened by the beta per diagram job, or
/// by a root evaluation outside one. [`Self::close`] prints its lines and
/// applies check mode's coverage rule; dropped without a close (an error
/// return or an unwind) it prints them with `outcome=error`.
pub struct DiagramLedger {
    id: usize,
    closed: bool,
}

impl DiagramLedger {
    /// A ledger for the diagram `diagram` (the beta: its integral index) of
    /// `graph`; `None` with the switch off (and no timing lines).
    ///
    /// The beta opens it between diagrams, outside every special scope: a
    /// thread still in one (a scope an earlier diagram left set, Astra U7a
    /// finding 3) is recorded and fails the diagram at the close, whatever
    /// its records say (a classification check independent of the hooks).
    pub fn open(graph: &str, diagram: &str) -> Option<Self> {
        Self::open_with(graph, diagram, true)
    }

    fn open_with(graph: &str, diagram: &str, between_diagrams: bool) -> Option<Self> {
        active().then(|| {
            let leaked = Some(uncontracted::classify(false))
                .filter(|kind| between_diagrams && *kind != Kind::Root);
            Self {
                id: push(Scope::Diagram {
                    graph: graph.to_owned(),
                    diagram: diagram.to_owned(),
                    ordinals: BTreeMap::new(),
                    leaked,
                }),
                closed: false,
            }
        })
    }

    /// The ledger of a root evaluation of `graph` that runs outside every
    /// diagram ledger (`diagram=root#<n>`); `None` inside one.
    pub(super) fn implicit(graph: &str) -> Option<Self> {
        static ROOTS: AtomicUsize = AtomicUsize::new(1);
        if !active() || in_diagram() {
            return None;
        }
        Self::open_with(
            graph,
            &format!("root#{}", ROOTS.fetch_add(1, Ordering::Relaxed)),
            false,
        )
    }

    /// Close the ledger of a diagram whose evaluation succeeded (`ok`) or
    /// failed: one `UNCONTRACTED_DISPOSITION` line per enabled kind, one
    /// `UNCONTRACTED_SUMMARY` line; in check mode an `ok` diagram whose
    /// coverage fails is an error. The dispositions as JSON (`None` with
    /// the switch off).
    pub fn close(mut self, ok: bool) -> Result<Option<Value>> {
        self.closed = true;
        let Some(frame) = pop(self.id) else {
            return Err(eyre!(
                "UNCONTRACTED: the diagram ledger is not on this thread's stack"
            ));
        };
        finish(frame, ok)
    }
}

impl Drop for DiagramLedger {
    fn drop(&mut self) {
        if !self.closed
            && let Some(frame) = pop(self.id)
        {
            let _ = finish(frame, false);
        }
    }
}

/// The verdict on one diagram-kind.
struct Verdict {
    outcome: &'static str,
    failure: Option<String>,
}

fn list(map: &BTreeMap<String, usize>) -> String {
    if map.is_empty() {
        "none".to_owned()
    } else {
        map.iter()
            .map(|(code, n)| format!("{code}:{n}"))
            .collect::<Vec<_>>()
            .join(",")
    }
}

/// The records of `counts` the route took, here and in the Δ-cache hits'
/// fills.
fn evidence_of(counts: &Counts) -> usize {
    counts.class("taken") + counts.class("hit:taken")
}

/// The verdict on one diagram-kind: `error` (an error outcome, here or in a
/// hit's fill, or the diagram failed), `uncovered` (insertion-surrogate
/// evaluations whose records reached no hook), `unchecked` (records without
/// a disposition, or hits whose fill left no note), else `ok`.
fn verdict(counts: &Counts, ok: bool) -> Verdict {
    let mut verdict = Verdict {
        outcome: "ok",
        failure: None,
    };
    let errors = counts.with_prefix("error:");
    let hits = counts.with_prefix("hit:");
    if !ok || !errors.is_empty() || hits.keys().any(|class| class.starts_with("error:")) {
        // the diagram fails with its own error
        verdict.outcome = "error";
        return verdict;
    }
    if counts.sites > 0 && counts.expected == 0 {
        // U7c: an evaluated insertion surrogate whose records never reached
        // a hook (a missed hook or a misclassified record) takes nothing
        verdict.outcome = "uncovered";
        verdict.failure = Some(format!(
            "{} insertion-surrogate evaluations reached no record of the kind (a missed hook or a misclassified record)",
            counts.sites
        ));
        return verdict;
    }
    if counts.unchecked() > 0 || hits.contains_key("unchecked") {
        verdict.outcome = "unchecked";
    }
    verdict
}

/// The `UNCONTRACTED_DISPOSITION` line of one diagram-kind.
fn disposition_line(
    graph: &str,
    diagram: &str,
    mode: Mode,
    kind: Kind,
    counts: &Counts,
    verdict: &Verdict,
) -> String {
    let hits = counts.with_prefix("hit:");
    format!(
        "UNCONTRACTED_DISPOSITION graph={graph} diagram={diagram} mode={} kind={} expected={} attempted={} uncontracted={} zero={} no_record={} cache_hit={} cache_hit_fill={} unchecked={} error={} outcome={}",
        mode.as_str(),
        kind.as_str(),
        counts.expected,
        counts.attempted,
        counts.uncontracted,
        counts.zero,
        list(&counts.no_record),
        hits.values().sum::<usize>(),
        list(&hits),
        counts.unchecked(),
        list(&counts.with_prefix("error:")),
        verdict.outcome
    )
}

/// The `UNCONTRACTED_SUMMARY` line of a diagram (its kinds summed).
fn summary_line(
    graph: &str,
    diagram: &str,
    mode: Mode,
    kinds: &[Kind],
    total: &Counts,
    outcome: &str,
) -> String {
    format!(
        "UNCONTRACTED_SUMMARY graph={graph} diagram={diagram} mode={} kinds={} attempted={} uncontracted={} zero={} error={} expected={} no_record={} cache_hit={} unchecked={} outcome={outcome}",
        mode.as_str(),
        kinds
            .iter()
            .map(|kind| kind.as_str())
            .collect::<Vec<_>>()
            .join(","),
        total.attempted,
        total.uncontracted,
        total.zero,
        list(&total.with_prefix("error:")),
        total.expected,
        list(&total.no_record),
        total.with_prefix("hit:").values().sum::<usize>(),
        total.unchecked(),
    )
}

/// The diagram outcome of its kinds' outcomes (the worst).
fn worst<'o>(outcomes: impl IntoIterator<Item = &'o str>) -> &'static str {
    let rank = |outcome: &str| match outcome {
        "error" => 3,
        "uncovered" => 2,
        "unchecked" => 1,
        _ => 0,
    };
    match outcomes.into_iter().map(rank).max().unwrap_or(0) {
        3 => "error",
        2 => "uncovered",
        1 => "unchecked",
        _ => "ok",
    }
}

fn print(line: String) {
    eprintln!("{line}");
    #[cfg(test)]
    {
        if line.starts_with("UNCONTRACTED_SUMMARY ") {
            SUMMARIES.with(|lines| lines.borrow_mut().push(line.clone()));
        }
        LINES.with(|lines| lines.borrow_mut().push(line));
    }
}

#[cfg(test)]
thread_local! {
    static LINES: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
    static SUMMARIES: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
}

/// Tests: the `UNCONTRACTED_SUMMARY` lines printed on this thread since the
/// last call (kept apart from [`take_lines`]).
#[cfg(test)]
pub(crate) fn take_summaries() -> Vec<String> {
    SUMMARIES.with(|lines| std::mem::take(&mut *lines.borrow_mut()))
}

/// Tests: the ledger's lines (dispositions, summaries, resumed lines)
/// printed on this thread since the last call.
#[cfg(test)]
pub(crate) fn take_lines() -> Vec<String> {
    LINES.with(|lines| std::mem::take(&mut *lines.borrow_mut()))
}

/// The lines, the coverage rule and the evidence of a closed diagram frame.
fn finish(frame: Frame, ok: bool) -> Result<Option<Value>> {
    let switch = uncontracted::switch();
    if switch.mode == Mode::Off {
        return Ok(None);
    }
    let Scope::Diagram {
        graph,
        diagram,
        leaked,
        ..
    } = frame.scope
    else {
        return Ok(None);
    };
    let kinds = switch.enabled_kinds();
    let mut total = Counts::default();
    let mut outcomes = Vec::new();
    let mut failures = Vec::new();
    let mut per_kind = serde_json::Map::new();
    for kind in &kinds {
        let counts = frame.counts.get(kind).cloned().unwrap_or_default();
        let verdict = verdict(&counts, ok);
        print(disposition_line(
            &graph,
            &diagram,
            switch.mode,
            *kind,
            &counts,
            &verdict,
        ));
        if let Some(failure) = &verdict.failure {
            failures.push(format!("kind={}: {failure}", kind.as_str()));
        } else if verdict.outcome == "error" {
            // an error outcome fails the diagram here too, whether or not
            // the caller propagated the record's error (review of the U7a
            // delta, zero-comparison lens, finding 4)
            failures.push(format!(
                "kind={}: error outcome ({})",
                kind.as_str(),
                list(&counts.with_prefix("error:"))
            ));
        } else if verdict.outcome == "unchecked" {
            // mode on: a record without a disposition (R2-I1: loud)
            failures.push(format!(
                "kind={}: {} records without a disposition (unchecked)",
                kind.as_str(),
                counts.unchecked()
            ));
        }
        let mut value = serde_json::to_value(&counts)?;
        value["outcome"] = json!(verdict.outcome);
        per_kind.insert(kind.as_str().to_owned(), value);
        outcomes.push(verdict.outcome);
        total.merge(&counts);
    }
    if let Some(kind) = leaked {
        failures.push(format!(
            "the diagram ledger was opened inside the {} scope (a scope left set on this thread), so its records are classified into it",
            kind.as_str()
        ));
        outcomes.push("error");
    }
    let outcome = worst(outcomes);
    let inert = frame
        .counts
        .iter()
        .filter(|(kind, counts)| !switch.enabled(**kind) && counts.inert > 0)
        .map(|(kind, counts)| (kind.as_str().to_owned(), counts.inert))
        .collect::<BTreeMap<_, _>>();
    print(format!(
        "{} inert={}{}",
        summary_line(&graph, &diagram, switch.mode, &kinds, &total, outcome),
        list(&inert),
        leaked.map_or_else(String::new, |kind| format!(
            " leaked_scope={}",
            kind.as_str()
        ))
    ));
    let evidence = json!({
        "schema": EVIDENCE_SCHEMA,
        "identity": current_identity(),
        "graph": graph,
        "diagram": diagram,
        "outcome": outcome,
        "kinds": per_kind,
        "inert": inert,
    });
    if ok && !failures.is_empty() {
        return Err(eyre!(
            "UNCONTRACTED_DISPOSITION graph={graph} diagram={diagram} mode={} outcome={outcome}: the diagram fails its ledger: {}",
            switch.mode.as_str(),
            failures.join("; ")
        ));
    }
    Ok(Some(evidence))
}

/// The schema of the dispositions in a beta integral record.
/// v4 (lane sites4): no check mode, no designed declines, no exceptions
/// (`equal`, `hit_equal`, `compared`, `declined:*` and `excepted` are gone);
/// v3 evidence never matches. v2 (pre-review of the U7a delta): `hit_equal` per kind, the verdict's
/// agreement rule; v1 evidence never matches. v3 (item B, the record
/// classes): `shapes` per kind, read by the class rule; v2 evidence has no
/// classes, would deserialise with an empty map and pass the class rule
/// unseen (review of the follow-ups, ledger lens, finding 1: an import
/// across pipeline fingerprints reaches [`resumed`] and [`RunTally::add`]),
/// so it never matches either.
pub(crate) const EVIDENCE_SCHEMA: &str = "u7a-disposition.v4";

/// What a resumed (reused) diagram record says about the switch in force.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Resumed {
    /// The switch is off: nothing to say.
    Off,
    /// The record carries matching dispositions (re-printed with
    /// `source=checkpoint`).
    Checked,
    /// No matching evidence (`reason`): the beta must recompute the diagram
    /// (one `UNCONTRACTED_RESUME ... outcome=recompute` line; pre-review of
    /// the U7a delta, finding 2: a reused record is never reported without
    /// matching evidence, and a run never passes on one).
    Unchecked(String),
}

/// A diagram record reused by the beta (resume or import) under the switch
/// in force: its saved dispositions (`evidence`, the record's
/// `uncontracted` field) are matching evidence when they have this
/// schema, this switch identity, this graph and diagram key, outcome ok and
/// a line per enabled kind whose saved counts pass the verdict again (the
/// coverage rule in force, recomputed from the
/// counts, not read from the saved outcome: review of the U7a delta,
/// zero-comparison lens, finding 5); then the saved lines are printed
/// again with `source=checkpoint`.
/// Otherwise one `UNCONTRACTED_RESUME ... outcome=recompute reason=<why>`
/// line, and the caller recomputes the diagram (which prints its own
/// lines): a reused graph is never reported ok without matching evidence
/// (U7a.1 (ii)), and a check run never ends on reused records it did not
/// check (pre-review of the U7a delta, finding 2).
///
/// What matching evidence proves (pre-review finding 8): the saved counts
/// are self-consistent and pass the verdict in force; they are bound to the
/// switch identity, the graph and diagram key and, through the beta's
/// checkpoint identity (pipeline fingerprint), to the code that wrote them,
/// but not to the record's values: an edit that keeps the counts consistent
/// is not detected here.
pub fn resumed(graph: &str, diagram: &str, evidence: Option<&Value>) -> Resumed {
    let switch = uncontracted::switch();
    if switch.mode == Mode::Off {
        return Resumed::Off;
    }
    let kinds = switch.enabled_kinds();
    let identity = current_identity();
    let reason = match evidence {
        None | Some(Value::Null) => Some("no_evidence".to_owned()),
        Some(evidence) if evidence["schema"] != EVIDENCE_SCHEMA => {
            Some(format!("schema:{}", evidence["schema"]))
        }
        Some(evidence) if evidence["identity"] != json!(identity) => Some(format!(
            "identity:{}",
            evidence["identity"].as_str().unwrap_or("none")
        )),
        Some(evidence) if evidence["outcome"] != "ok" => Some(format!(
            "outcome:{}",
            evidence["outcome"].as_str().unwrap_or("none")
        )),
        Some(evidence) if evidence["graph"] != graph || evidence["diagram"] != diagram => {
            Some(format!(
                "diagram:{}/{}",
                evidence["graph"].as_str().unwrap_or("none"),
                evidence["diagram"].as_str().unwrap_or("none")
            ))
        }
        Some(evidence)
            if kinds
                .iter()
                .any(|kind| !evidence["kinds"][kind.as_str()].is_object()) =>
        {
            Some("kinds".to_owned())
        }
        Some(evidence) => {
            kinds.iter().find_map(|kind| {
                let saved = &evidence["kinds"][kind.as_str()];
                let Ok(counts) = serde_json::from_value::<Counts>(saved.clone()) else {
                    return Some(format!("counts:{}", kind.as_str()));
                };
                let verdict = verdict(&counts, true);
                (verdict.outcome != "ok" || saved["outcome"] != verdict.outcome)
                    .then(|| format!("verdict:{}:{}", kind.as_str(), verdict.outcome))
            })
        }
    };
    let source = "source=checkpoint";
    match (reason, evidence) {
        (None, Some(evidence)) => {
            let mut total = Counts::default();
            for kind in &kinds {
                let saved = &evidence["kinds"][kind.as_str()];
                let counts = serde_json::from_value::<Counts>(saved.clone()).unwrap_or_default();
                let verdict = Verdict {
                    outcome: "ok",
                    failure: None,
                };
                print(format!(
                    "{} {source}",
                    disposition_line(graph, diagram, switch.mode, *kind, &counts, &verdict)
                ));
                total.merge(&counts);
            }
            print(format!(
                "{} {source}",
                summary_line(graph, diagram, switch.mode, &kinds, &total, "ok")
            ));
            Resumed::Checked
        }
        (reason, _) => {
            let reason = reason.unwrap_or_else(|| "no_evidence".to_owned());
            print(format!(
                "UNCONTRACTED_RESUME graph={graph} diagram={diagram} mode={} kinds={} outcome=recompute reason={reason}",
                switch.mode.as_str(),
                kinds
                    .iter()
                    .map(|kind| kind.as_str())
                    .collect::<Vec<_>>()
                    .join(",")
            ));
            Resumed::Unchecked(reason)
        }
    }
}

// ---------------------------------------------------------------------------
// The run: per-kind totals and the run-level coverage rule
// ---------------------------------------------------------------------------

/// The kinds whose joint enabling turns on the per-diagram rule "a nonzero
/// counterterm with no record of any kind fails" ([`RunTally::add`]).
const DIAGRAM_RULE_KINDS: [Kind; 3] = [Kind::Root, Kind::Child, Kind::IrHard];

/// The totals of one enabled kind over a run.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct KindTotals {
    expected: usize,
    taken: usize,
    hit_taken: usize,
    errors: usize,
}

/// The dispositions of a run's diagram records, computed and reused (the
/// beta adds every record it aggregates), for the `UNCONTRACTED_RUN` line
/// (pre-review of the U7a delta, finding 6): per enabled kind the expected,
/// taken, hit and error totals; and the run-level rules:
///
/// * an enabled kind NAMED IN A `:<kinds>` LIST (U8, ruling D1) with no
///   taken record, direct or through a Δ-cache hit, over the whole run
///   fails the run; a kind enabled by the default or a bare `on` with no
///   such record is a notice ([`RunTally::notices`],
///   [`RunTally::default_no_record`]) and leaves the run's outcome alone;
/// * with every kind this build emits enabled (`root,child,ir-hard`), a
///   diagram whose counterterm is nonzero with no taken record in any kind
///   fails the run (with a partial kind list a diagram legitimately has no
///   record of the listed kinds: the kind-level rule covers it); under a
///   DEFAULT switch (the variable unset) it is a notice instead
///   ([`RunTally::notices`]); every WRITTEN value (a bare `on`, a list)
///   keeps the failure;
/// * a record without evidence (or evidence of another identity) fails it.
pub struct RunTally {
    kinds: Vec<Kind>,
    /// U8: the enabled kinds named in a `:<kinds>` list (the kind-level
    /// rule binds them only).
    explicit: Vec<Kind>,
    totals: BTreeMap<Kind, KindTotals>,
    diagrams: usize,
    failures: Vec<String>,
    /// The switch is the DEFAULT (unset): the diagram rule gives a notice.
    default: bool,
    /// The diagram rule's notices under a default switch, one per diagram.
    diagram_notices: Vec<String>,
}

impl RunTally {
    /// A tally for the switch in force (`None` off).
    pub fn new() -> Option<Self> {
        let switch = uncontracted::switch();
        (switch.mode != Mode::Off).then(|| Self {
            kinds: switch.enabled_kinds(),
            explicit: switch.explicit_kinds(),
            totals: BTreeMap::new(),
            diagrams: 0,
            failures: Vec::new(),
            default: switch.is_default(),
            diagram_notices: Vec::new(),
        })
    }

    /// One diagram record: its `uncontracted` evidence and whether its
    /// counterterm is nonzero.
    pub fn add(&mut self, label: &str, evidence: Option<&Value>, nonzero: bool) {
        self.diagrams += 1;
        let identity = current_identity();
        let Some(evidence) = evidence.filter(|evidence| {
            evidence["schema"] == EVIDENCE_SCHEMA && evidence["identity"] == json!(identity)
        }) else {
            self.failures.push(format!(
                "{label}: a record without the run's evidence ({})",
                evidence.map_or("none".to_owned(), |evidence| format!(
                    "schema {} identity {}",
                    evidence["schema"], evidence["identity"]
                ))
            ));
            return;
        };
        let mut evidence_any = 0;
        for kind in &self.kinds {
            let saved = &evidence["kinds"][kind.as_str()];
            let counts = serde_json::from_value::<Counts>(saved.clone()).unwrap_or_default();
            let totals = self.totals.entry(*kind).or_default();
            totals.expected += counts.expected;
            totals.taken += counts.class("taken");
            totals.hit_taken += counts.class("hit:taken");
            totals.errors += counts.with_prefix("error:").values().sum::<usize>()
                + counts.with_prefix("hit:error:").values().sum::<usize>();
            evidence_any += evidence_of(&counts);
        }
        // the diagram rule holds for every list with root, child and
        // ir-hard (the U7b kinds), whatever else is listed: a kind built only
        // for insertion surrogates (U7c: `surrogate`) must not switch it off
        // for these lists (U7c delta pre-review N1)
        let every_kind = DIAGRAM_RULE_KINDS
            .into_iter()
            .all(|kind| self.kinds.contains(&kind));
        if every_kind && nonzero && evidence_any == 0 {
            if self.default {
                self.diagram_notices.push(format!(
                    "{label}: the counterterm is nonzero, and no record of any kind was taken; default kind, not binding"
                ));
            } else {
                self.failures.push(format!(
                    "{label}: the counterterm is nonzero, and no record of any kind was taken"
                ));
            }
        }
    }

    /// The ` kinds=<kind>:expected=..,...;...` field of the run line.
    pub fn fields(&self) -> String {
        format!(
            " records={} kinds={}",
            self.diagrams,
            self.kinds
                .iter()
                .map(|kind| {
                    let totals = self.totals.get(kind).cloned().unwrap_or_default();
                    format!(
                        "{}:expected={},taken={},hit_taken={},error={}",
                        kind.as_str(),
                        totals.expected,
                        totals.taken,
                        totals.hit_taken,
                        totals.errors
                    )
                })
                .collect::<Vec<_>>()
                .join(";")
        )
    }

    /// The enabled kinds with no taken record over the run, with their
    /// totals.
    fn without_record(&self) -> Vec<(Kind, KindTotals)> {
        self.kinds
            .iter()
            .filter_map(|kind| {
                let totals = self.totals.get(kind).cloned().unwrap_or_default();
                (totals.taken + totals.hit_taken == 0).then_some((*kind, totals))
            })
            .collect()
    }

    /// U8: the enabled kinds that are NOT named in a `:<kinds>` list (the
    /// default, a bare `on`) and took no record over the run: a notice, not
    /// a failure (ruling D1).
    pub fn default_no_record(&self) -> Vec<&'static str> {
        self.without_record()
            .into_iter()
            .filter(|(kind, _)| !self.explicit.contains(kind))
            .map(|(kind, _)| kind.as_str())
            .collect()
    }

    /// U8: one notice per [`Self::default_no_record`] kind and, under a
    /// DEFAULT switch, one per diagram that meets the diagram rule
    /// ([`Self::add`]).
    pub fn notices(&self) -> Vec<String> {
        let mut notices = self
            .without_record()
            .into_iter()
            .filter(|(kind, _)| !self.explicit.contains(kind))
            .map(|(kind, totals)| {
                format!(
                    "kind {}: no record taken over the run ({} expected); default kind, not binding",
                    kind.as_str(),
                    totals.expected
                )
            })
            .collect::<Vec<_>>();
        notices.extend(self.diagram_notices.iter().cloned());
        notices
    }

    /// The run-level failures (empty: the run passes these rules).
    pub fn failures(&self) -> Vec<String> {
        let mut failures = self.failures.clone();
        for (kind, totals) in self.without_record() {
            // U8: only a kind named in a list binds (else a notice)
            if self.explicit.contains(&kind) {
                failures.push(format!(
                    "kind {}: no record taken over the run ({} expected)",
                    kind.as_str(),
                    totals.expected
                ));
            }
        }
        failures
    }
}

// ---------------------------------------------------------------------------
// Occurrences and UNCONTRACTED_TIMING
// ---------------------------------------------------------------------------

/// The key of the hook occurrence in progress (read by the record lines).
#[derive(Clone, Debug)]
pub(super) struct Current {
    pub diagram: String,
    pub path: String,
    pub occurrence: String,
}

/// One hook occurrence: its key, and its `UNCONTRACTED_TIMING` line when
/// the timing lines are on.
pub(super) struct Hook {
    started: Instant,
    graph: String,
    kind: Kind,
    id: usize,
    term: String,
    current: Current,
    done: bool,
}

/// The forest-term label of a K1 / K2 remainder:
/// `rem{<remaining edges>}ct{<child supports, ';' separated>}`.
pub(super) fn term_label(graph: &Graph, region: &GraphRegion) -> String {
    let edges = |support: &SuBitGraph| {
        super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(graph, support))
    };
    format!(
        "rem{{{}}}ct{{{}}}",
        edges(&region.remaining),
        region
            .insertions
            .iter()
            .map(|slot| edges(&slot.support))
            .collect::<Vec<_>>()
            .join(";")
    )
}

/// A hook occurrence of `kind` (integration id `id`) on `graph`; `None`
/// when neither a record (`enabled`) nor a timing line needs its key.
pub(super) fn hook(
    graph: &Graph,
    kind: Kind,
    id: usize,
    enabled: bool,
    term: impl FnOnce() -> String,
) -> Option<Hook> {
    if !enabled && !timing_enabled() {
        return None;
    }
    let started = Instant::now();
    let term = term();
    let path = current_path();
    let (_, diagram) = diagram_key();
    let id_text = id.to_string();
    let digest = fnv64([
        graph.name.as_bytes(),
        diagram.as_bytes(),
        kind.as_str().as_bytes(),
        path.as_bytes(),
        id_text.as_bytes(),
        term.as_bytes(),
    ]);
    let current = Current {
        diagram,
        path,
        occurrence: format!("{digest:016x}#{}", next_ordinal(digest)),
    };
    HOOKS.with(|hooks| hooks.borrow_mut().push(current.clone()));
    Some(Hook {
        started,
        graph: graph.name.clone(),
        kind,
        id,
        term,
        current,
        done: false,
    })
}

impl Hook {
    /// The occurrence ends by `route` (`today`, `uncontracted`, `zero`,
    /// `check`, `declined:<code>`, `error:<code>`, `failed`): its timing
    /// line, when on.
    pub(super) fn finish(mut self, route: &str) {
        self.done = true;
        Self::pop();
        if timing_enabled() {
            let line = format!(
                "UNCONTRACTED_TIMING graph={} diagram={} kind={} id={} path={} term={} occurrence={} mode={} route={route} seconds={:.6}",
                self.graph,
                self.current.diagram,
                self.kind.as_str(),
                self.id,
                self.current.path,
                self.term,
                self.current.occurrence,
                uncontracted::switch().mode.as_str(),
                self.started.elapsed().as_secs_f64()
            );
            eprintln!("{line}");
            #[cfg(test)]
            TIMING_LINES.with(|lines| lines.borrow_mut().push(line));
        }
    }

    fn pop() {
        let _ = HOOKS.try_with(|hooks| {
            if let Ok(mut hooks) = hooks.try_borrow_mut() {
                hooks.pop();
            }
        });
    }
}

impl Drop for Hook {
    fn drop(&mut self) {
        if !self.done {
            Self::pop();
        }
    }
}

#[cfg(test)]
thread_local! {
    static TIMING_LINES: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
}

/// Tests: the `UNCONTRACTED_TIMING` lines printed on this thread since the
/// last call.
#[cfg(test)]
pub(crate) fn take_timing_lines() -> Vec<String> {
    TIMING_LINES.with(|lines| std::mem::take(&mut *lines.borrow_mut()))
}

/// The key of the hook occurrence in progress on this thread.
pub(super) fn current() -> Option<Current> {
    HOOKS
        .try_with(|hooks| {
            hooks
                .try_borrow()
                .ok()
                .and_then(|hooks| hooks.last().cloned())
        })
        .ok()
        .flatten()
}

/// The ` diagram= path= occurrence= record=` fields of a record line.
pub(super) fn occurrence_fields(text: Option<&str>) -> String {
    let current = current();
    format!(
        " diagram={} path={} occurrence={} record={}",
        current
            .as_ref()
            .map_or("-", |current| current.diagram.as_str()),
        current
            .as_ref()
            .map_or("-", |current| current.path.as_str()),
        current
            .as_ref()
            .map_or("-", |current| current.occurrence.as_str()),
        text.map_or_else(
            || "-".to_owned(),
            |text| format!("{:016x}", fnv64([text.as_bytes()]))
        )
    )
}

// ---------------------------------------------------------------------------
// Tests: an injected outcome at the hook
// ---------------------------------------------------------------------------

#[cfg(test)]
thread_local! {
    static FAULT: RefCell<Option<(Kind, String)>> = const { RefCell::new(None) };
}

/// Tests: run `f` with every attempt of `kind` refused by `code` at the
/// hook (an error outcome), as if the emitter or vakint's entry had refused
/// it.
#[cfg(test)]
pub(crate) fn with_fault<T>(kind: Kind, code: &str, f: impl FnOnce() -> T) -> T {
    struct Restore(Option<(Kind, String)>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0.take();
            FAULT.with(|slot| *slot.borrow_mut() = previous);
        }
    }
    let _restore = Restore(FAULT.with(|slot| slot.replace(Some((kind, code.to_owned())))));
    f()
}

/// Tests: the attempt with the injected outcome of [`with_fault`], if any.
#[cfg(test)]
pub(super) fn inject(mut attempt: Attempt) -> Attempt {
    FAULT.with(|slot| {
        if let Some((kind, code)) = slot.borrow().as_ref()
            && *kind == attempt.kind
        {
            attempt.text = None;
            attempt.outcome = Outcome::Error(uncontracted::Decline {
                code: code.clone(),
                detail: "injected by the test".to_owned(),
            });
        }
    });
    attempt
}

// ---------------------------------------------------------------------------
// Tests: a changed K3 value, a panic after the records (pre-review of the
// U7a delta, findings 3 and 4)
// ---------------------------------------------------------------------------

#[cfg(test)]
thread_local! {
    static K3_MUTATION: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    static OUTER_PANIC: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The witness variable of a build with the `uncontracted-witness` feature.
pub(crate) const WITNESS_VARIABLE: &str = "GAMMALOOP_UNCONTRACTED_WITNESS";

/// A witness build's `GAMMALOOP_UNCONTRACTED_WITNESS=k3_beyond_order`: the
/// change of [`with_k3_mutation`] on every K3 value of the run (never in a
/// build without the feature; part of the switch identity).
pub(crate) fn witness() -> Option<&'static str> {
    #[cfg(feature = "uncontracted-witness")]
    {
        static WITNESS: LazyLock<bool> = LazyLock::new(|| {
            std::env::var(WITNESS_VARIABLE).is_ok_and(|value| value.trim() == "k3_beyond_order")
        });
        if *WITNESS {
            return Some("k3_beyond_order");
        }
    }
    None
}

/// Whether the K3 values are changed ([`mutate_k3`]).
#[cfg(any(test, feature = "uncontracted-witness"))]
fn k3_mutation_on() -> bool {
    #[cfg(test)]
    if K3_MUTATION.with(std::cell::Cell::get) {
        return true;
    }
    witness().is_some()
}

/// Tests: run `f` with every K3 value vakint returns changed ABOVE its valid
/// order: `+ ε^(order+1) · u7a_mutation(Q(999))`, a term whose hard momentum
/// is not projected, so the IR hard child route's moment split refuses the
/// value (`moments:`) while the comparison through `ε^order` agrees.
#[cfg(test)]
pub(crate) fn with_k3_mutation<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0;
            K3_MUTATION.with(|slot| slot.set(previous));
        }
    }
    let _restore = Restore(K3_MUTATION.with(|slot| slot.replace(true)));
    f()
}

/// Tests and witness builds: the attempt with the change of
/// [`with_k3_mutation`] (a K3 value only).
#[cfg(any(test, feature = "uncontracted-witness"))]
pub(super) fn mutate_k3(mut attempt: Attempt) -> Attempt {
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::{atom::AtomCore, function, symbol};
    if k3_mutation_on()
        && attempt.kind == Kind::IrHard
        && let Outcome::Value(value) = &attempt.outcome
    {
        let vector = function!(
            crate::utils::GS.emr_mom,
            999,
            Minkowski {}.new_rep(crate::utils::GS.dim).to_symbolic([])
        );
        let change = Atom::var(crate::utils::GS.dim_epsilon).pow(Atom::num(attempt.order + 1))
            * function!(symbol!("u7a_mutation"), vector);
        attempt.outcome = Outcome::Value(value + &change);
    }
    attempt
}

/// Tests: run `f` with a panic at the start of the IR hard child route's
/// outer step (after every K3 record of the correction ran).
#[cfg(test)]
pub(crate) fn with_outer_panic<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0;
            OUTER_PANIC.with(|slot| slot.set(previous));
        }
    }
    let _restore = Restore(OUTER_PANIC.with(|slot| slot.replace(true)));
    f()
}

/// Tests: the panic of [`with_outer_panic`].
#[cfg(test)]
pub(super) fn outer_panic() {
    if OUTER_PANIC.with(std::cell::Cell::get) {
        panic!("injected by the test: a panic in the IR hard child route's outer step");
    }
}

// ---------------------------------------------------------------------------
// U7c (K5): surrogate sites (the run-level tally is RunTally's)
// ---------------------------------------------------------------------------

/// One insertion-surrogate evaluation (a non-zero surrogate integrated
/// directly at <= 4 loops, or through its own R* above) under the enabled
/// `kind`: a SITE of the innermost diagram frame. `Err` outside every diagram
/// ledger of this thread: a surrogate record never opens an implicit ledger
/// (it would be counted nowhere the beta's run reads).
pub(super) fn k5_site(kind: Kind, graph: &str) -> Result<()> {
    if !in_diagram() {
        return Err(eyre!(
            "UNCONTRACTED kind={} graph={graph}: an insertion surrogate evaluated outside every diagram ledger of this thread (DiagramLedger::open): its records would be counted nowhere",
            kind.as_str()
        ));
    }
    with_counts(kind, |counts| counts.sites += 1);
    Ok(())
}

/// Whether this thread is inside a diagram ledger (tests of the K5 hooks).
#[cfg(test)]
pub(crate) fn in_diagram_ledger() -> bool {
    in_diagram()
}

/// The expected records of `kind` in the innermost frame of this thread (0
/// outside every frame): a K5 site compares it before and after its
/// surrogate's evaluation (one surrogate's missed records cannot hide behind
/// another's; pre-review of U7c, finding 4).
pub(super) fn expected_now(kind: Kind) -> usize {
    FRAMES
        .try_with(|frames| {
            frames
                .try_borrow()
                .ok()
                .and_then(|frames| {
                    frames
                        .last()
                        .map(|frame| frame.counts.get(&kind).map_or(0, |c| c.expected))
                })
                .unwrap_or(0)
        })
        .unwrap_or(0)
}
