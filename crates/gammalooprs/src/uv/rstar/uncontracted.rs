//! `GAMMALOOP_UNCONTRACTED_NUMERATOR=off|on|check[:<kinds>]` (U7a; the design
//! is results/consolidation/U7a-DESIGN.md of the beta project): an R*
//! remainder is handed to vakint's factorised entry FACTORISED and
//! UNCONTRACTED, and vakint contracts it (idenso) knowing the target topology.
//!
//! One record per ordinary remainder ([`super::evaluate`]'s
//! `integrate_ordinary`, the only hook): a `pint6.factorized-numerator.v3`
//! record of kind closure (WH-RECORD-FORMAT v1.4) built from what the call
//! site holds BEFORE any contraction: the graph's own edge and vertex
//! factors, the routed momentum vectors of the remainder's loop basis, the
//! closing line, the contracted children as `ct:` vertices carrying their Δ as
//! an insertion, the ports and our closure as the projector, the prefactor in
//! convention B and the outer Taylor step unapplied (form A). The record
//! makes a text round trip through vakint's frozen writer and reader, is
//! evaluated by `evaluate_factorized_closure` with our settings, and its value
//! goes through the same `RStarIntegrand::finish_tensor` as today's value,
//! under the same integration id.
//!
//! * Unset (U8): [`UNSET_IS_ON`] decides; `true` is ON for the default kinds
//!   [`DEFAULT_KINDS`] (root, child, ir-hard; source `default`), `false` is
//!   off. A bare `on` and a bare `check` select the same kinds. Surrogate
//!   requires an explicit list naming it. A setting that is incompatible with a
//!   default kind DROPS that kind (`GAMMALOOP_IR_HARD` off the child route,
//!   `GAMMALOOP_IR_DIRAC_CLOSURE=off`), and one that would refuse or fail
//!   every kind turns the default OFF (`GAMMALOOP_IR_QUOTIENT` other than
//!   `rstar`, `GAMMALOOP_UV_CHILDREN=massive`, `PINT6_CLOSURE_DUMP`, the C7
//!   settings, the beta's `--grouping skeletons` via [`demote_default`]),
//!   each with a notice on `UNCONTRACTED_SWITCH`: a setting the user wrote
//!   wins over a default. A written value (`on`, `check`, a list) keeps
//!   every refusal below. A default run and an explicit
//!   `on:root,child,ir-hard` run have one identity.
//! * The run-level rule "an enabled kind with no record over the run fails
//!   the run" binds only the kinds named in a `:<kinds>` list; a default
//!   or bare `on` / `check` kind without a record is a notice
//!   ([`super::uncontracted_ledger::RunTally::notices`]).
//! * Off (`""`, `0`, `off`, and unset without [`UNSET_IS_ON`]): no record is
//!   built, nothing is allocated and nothing is printed; the hook calls
//!   today's body unchanged. Only the switch is read (a thread-local and a
//!   `LazyLock`), at the hook, the quotient scope, the Δ-cache key, the
//!   closed children's [`closure_data`] and the root's summary.
//! * On: the record's value replaces today's for that remainder. A DESIGNED
//!   refusal (the closed lists [`DESIGNED_LOCAL`] and [`DESIGNED_VAKINT`])
//!   falls back to today's path for that record only, with one
//!   `UNCONTRACTED ... outcome=declined:<code>` line. Any other refusal is
//!   `outcome=error:<code>` (a bug of the emitter or of vakint's entry) and
//!   fails the diagram: strict is the only behaviour of on and check (helper
//!   VH round 2 R2-I1; `GAMMALOOP_UNCONTRACTED_STRICT=1` is accepted as a
//!   no-op, `0` is refused when the switch initialises). Unknown master
//!   coefficients are a hard error (the format: an ALARM fails the diagram).
//! * Check: our attempt first (it changes no state), then today's path; the
//!   parts through the record's order (the poles for K1 / K2, `ε^(extra-1)`
//!   for K3) are compared algebraically (`UNCONTRACTED_CHECK`, which also
//!   records the record's depth, that order and the order of the first
//!   difference: U7-PLAN requirement 15); a difference at or below that
//!   order fails the diagram, and so does an error outcome (a designed
//!   refusal is the only way a record goes uncompared); today's value is
//!   returned. Check-mode times are NOT a timing comparison (our attempt runs
//!   first and warms vakint's caches): use paired off / on runs.
//!
//! Every diagram prints one `UNCONTRACTED_DISPOSITION` line per enabled kind
//! and one `UNCONTRACTED_SUMMARY` line (expected, attempted, uncontracted,
//! compared, equal, declined, no-record, Δ-cache-hit, unchecked and error
//! counts by code) with the switch on or check, and check mode fails a
//! diagram its comparisons do not cover: the ledger,
//! [`super::uncontracted_ledger`] (U7a delta, U7a.1 and U7a.4), which also
//! keys every record occurrence for paired off / on timings. The switch's
//! initialisation ([`validate`]) refuses `GAMMALOOP_UNCONTRACTED_STRICT=0`,
//! check mode with `PINT6_CLOSURE_DUMP`, a kind list without a kind this
//! build emits and a bad exception list.
//!
//! Kinds (`root` = K1 root remainders, `child` = K2 UV children, `ir-hard` =
//! K3 IR hard parts, and the inert `quotient`, `surrogate`, `insertion`):
//! the record's kind is the innermost special scope, else root / child. In
//! this build `root`, `child` and `ir-hard` build records (K1: one external
//! folded by σ, the root closure as projector; K2: every crown edge an
//! independent external, the closed child's closure as projector or none for
//! an open child; K3: below). In mode on the Δ-cache key carries
//! `#uncontracted=<enabled cacheable kinds>` ([`cache_key_suffix`]).
//!
//! K3 (U7b): one record per remainder term of an IR hard part `H(γ)` on the
//! child route (`GAMMALOOP_IR_HARD=child`; `evaluate.rs` `ir_hard_child`, at
//! its call of `integrate_ir_hard_term`): the hard part as its own support
//! root, every crown leg (`region.boundary`: soft lines and the scope's root
//! legs) an independent external whose `soft` line says `role=root` when it
//! is a root leg of the scope, the closing line at the FIXED reference mass
//! (`compensate_mass=0`, `orders=all`; the compensation is the caller's),
//! degree `ω`, depth = remainder loops + the quotient's extra loops (raised
//! on a depth retry), the UV children inside γ as `ct:` insertions. Its
//! ports are the open crown slots: Lorentz ones with no projector (gluonic
//! `h_s`), or the two bispinor slots of the open quark line closed by the IR
//! Dirac closure `gamma(c, r, mink(D, ir_dirac_closure_nu))` as the projector
//! (`GAMMALOOP_IR_DIRAC_CLOSURE`, slash kind; `nu` stays open, `1/Tr[1]` and
//! the reassembly stay the caller's, `ir_dirac::reassemble`). The value
//! replaces the return of `integrate_ir_hard_term`; check mode compares
//! through `ε^(depth - loops - 1)`, the orders the quotient product needs.
//! No record is built for a zero-loop term (Δ(γ) inserted, no vakint call
//! today) nor for a correction of order `ω = 0` (the `ir_term_today` path,
//! K8, out of scope; under the production
//! `GAMMALOOP_IR_HARD_CHILD_SELECT=omega1` it never reaches the child route).
//!
//! `GAMMALOOP_UNCONTRACTED_DUMP=<dir>` writes every record
//! (`<dir>/<kind>/<graph>-id<id>-<pid>-<seq>.record.txt`, a drop-in
//! `input.txt`) and its value (`.value.txt`, schema `u7a-value.v0`), at most
//! `GAMMALOOP_UNCONTRACTED_DUMP_MAX` records (default 20000) and 1 GiB.

use std::{
    cell::{Cell, RefCell},
    collections::{BTreeMap, BTreeSet},
    sync::{
        LazyLock, Mutex,
        atomic::{AtomicUsize, Ordering},
    },
    time::Instant,
};

use eyre::{Result, eyre};
use linnet::half_edge::{
    involution::{EdgeIndex, Flow, HedgePair},
    subgraph::{SuBitGraph, SubSetOps},
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function,
};
use vakint::{
    Vakint, VakintSettings,
    p_integral::factorized::{
        ClosureRecordValue, ClosureSpec, Endpoint, FactorizedEdge, FactorizedError, FactorizedKind,
        FactorizedNumerator, FactorizedVertex, Insertion, LineKind, Prefactor, Projector, SoftLeg,
        TaylorOrders, TaylorSpec, ValidatedRecord, evaluate_validated_closure,
    },
};

use crate::{
    graph::Graph,
    model::{Model, ParticleIdGammaLoopExt, VertexRuleIdGammaLoopExt},
    numerator::symbolica_ext::NumeratorAtomExt,
    utils::{GS, W_},
    uv::{UVgenerationSettings, UltravioletGraph},
};

use super::{
    RStarPlan, ScopedSlot, UvPreparationTerm, boundary::ClosedRootNormalization,
    expression::RStarIntegrand, top_mass::TopMassTerms,
};

/// U7c: the K5 insertion-surrogate records (kind `surrogate`).
#[path = "uncontracted_k5.rs"]
pub(super) mod k5;

// ---------------------------------------------------------------------------
// The switch
// ---------------------------------------------------------------------------

/// The environment variable of the switch.
pub(crate) const VARIABLE: &str = "GAMMALOOP_UNCONTRACTED_NUMERATOR";

/// What the switch does with an enabled record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Mode {
    /// No record is built (byte-identical to today).
    Off,
    /// vakint's value is used; a refusal falls back to today's path.
    On,
    /// Both are computed and compared; today's value is used.
    Check,
}

impl Mode {
    pub(crate) fn as_str(self) -> &'static str {
        match self {
            Self::Off => "off",
            Self::On => "on",
            Self::Check => "check",
        }
    }
}

/// The record kinds of the switch, in their canonical order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum Kind {
    /// K1: an ordinary remainder of a diagram root (`a`).
    Root,
    /// K2: an ordinary remainder of a proper UV child evaluated by R* (`b`).
    Child,
    /// K3: a remainder term of an IR hard part `H(γ)` on the child route
    /// (`c`; U7b).
    IrHard,
    /// Inside the R* of a decorated IR quotient (`d`): its ordinary
    /// remainders in the K2 frame, the remainder terms of its own IR hard
    /// parts (three loops and up) in the K3 frame.
    Quotient,
    /// K5 (U7c): an insertion surrogate's records, its direct integral at
    /// <= 4 loops and the remainders of its own R* above (`e`; [`k5`]).
    Surrogate,
    /// Insertion normalisations (`f`; inert here).
    Insertion,
}

impl Kind {
    pub(crate) const ALL: [Kind; 6] = [
        Kind::Root,
        Kind::Child,
        Kind::IrHard,
        Kind::Quotient,
        Kind::Surrogate,
        Kind::Insertion,
    ];

    pub(crate) fn as_str(self) -> &'static str {
        match self {
            Self::Root => "root",
            Self::Child => "child",
            Self::IrHard => "ir-hard",
            Self::Quotient => "quotient",
            Self::Surrogate => "surrogate",
            Self::Insertion => "insertion",
        }
    }

    fn letter(self) -> &'static str {
        match self {
            Self::Root => "a",
            Self::Child => "b",
            Self::IrHard => "c",
            Self::Quotient => "d",
            Self::Surrogate => "e",
            Self::Insertion => "f",
        }
    }

    fn parse(text: &str) -> Option<Self> {
        Self::ALL
            .into_iter()
            .find(|kind| kind.as_str() == text || kind.letter() == text)
    }

    /// Whether this build emits records of this kind (the others are
    /// accepted and inert).
    pub(crate) fn implemented(self) -> bool {
        matches!(
            self,
            Self::Root | Self::Child | Self::IrHard | Self::Quotient | Self::Surrogate
        )
    }

    /// Whether the switch unset (with [`UNSET_IS_ON`]) and `on` / `check`
    /// without a kind list enable this kind: [`DEFAULT_KINDS`] (root, child
    /// and ir-hard; surrogate requires an explicit list naming it).
    pub(crate) fn in_default(self) -> bool {
        DEFAULT_KINDS.contains(&self)
    }

    const fn bit(self) -> u8 {
        1 << (self as u8)
    }
}

/// U8: the kinds the switch enables when it is unset (with [`UNSET_IS_ON`])
/// or set to `on` / `check` without a kind list, in canonical order. ONE
/// list: an unset switch and a bare `on` select the same kinds, so a default
/// run and an explicit `on:root,child,ir-hard` run have one identity and
/// resume each other. The K5 surrogate kind is NOT a default kind (it must be
/// listed): its whole four-loop cost is vakint's lowering of the whole-graph
/// direct record (helper VH 2's measurement, L4-nf3 1.54 x OFF for surrogate
/// alone); it joins the default once that lowering is cheaper.
pub(crate) const DEFAULT_KINDS: [Kind; 3] = [Kind::Root, Kind::Child, Kind::IrHard];

/// U8: what an UNSET `GAMMALOOP_UNCONTRACTED_NUMERATOR` means: `true` is
/// mode on with [`DEFAULT_KINDS`] ([`Switch::DEFAULT_ON`], source
/// `default`), `false` is off. An EMPTY value is off either way, as are `0`
/// and `off`.
pub(crate) const UNSET_IS_ON: bool = true;

/// The test variable of [`unset_is_on`].
#[cfg(test)]
pub(crate) const TEST_DEFAULT_VARIABLE: &str = "GAMMALOOP_UNCONTRACTED_TEST_DEFAULT";

/// What an unset switch means in this process: [`UNSET_IS_ON`]. In this
/// crate's OWN TEST BUILD the unset switch stays off unless
/// `GAMMALOOP_UNCONTRACTED_TEST_DEFAULT=1` (the own-process U8 tests set it):
/// the in-tree suites that do not name the switch (the IR-hard, depth, cache
/// and boundary suites, on synthetic inputs) keep testing the contracted
/// route they were written for, and every uncontracted test sets its switch
/// explicitly (`with_switch`). Production builds (the beta's) read
/// [`UNSET_IS_ON`] alone.
pub(crate) fn unset_is_on() -> bool {
    #[cfg(test)]
    if std::env::var_os(TEST_DEFAULT_VARIABLE).is_none_or(|value| value != "1") {
        return false;
    }
    UNSET_IS_ON
}

/// The bits of [`DEFAULT_KINDS`].
const fn default_bits() -> u8 {
    let mut bits = 0;
    let mut n = 0;
    while n < DEFAULT_KINDS.len() {
        bits |= DEFAULT_KINDS[n].bit();
        n += 1;
    }
    bits
}

/// How the switch's kinds were chosen (U8).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Source {
    /// The variable unset (with [`UNSET_IS_ON`]): [`DEFAULT_KINDS`]. A
    /// setting that is incompatible with a kind drops that kind, or turns
    /// the switch off, with a notice
    /// ([`super::uncontracted_ledger::initialise`], [`demote_default`]):
    /// never a refusal. No kind binds the run-level rule.
    Default,
    /// `on` / `check` (or `1`) without a list: [`DEFAULT_KINDS`]. A written
    /// value: the start-up refusals apply. No kind binds the run-level rule.
    Bare,
    /// `on:<kinds>` / `check:<kinds>`: every listed kind binds the
    /// run-level rule (a listed kind with no record fails the run).
    Listed,
}

impl Source {
    pub(crate) fn as_str(self) -> &'static str {
        match self {
            Self::Default => "default",
            Self::Bare => "bare",
            Self::Listed => "listed",
        }
    }
}

/// `GAMMALOOP_UNCONTRACTED_NUMERATOR`, parsed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Switch {
    pub(crate) mode: Mode,
    /// The listed kinds (bits of [`Kind::bit`]); 0 when off.
    listed: u8,
    /// U8: the kinds named in a `:<kinds>` list (bits of [`Kind::bit`]):
    /// the kinds the run-level "no record taken" rule binds. 0 for the unset
    /// switch, for a bare `on` / `check` and when off.
    explicit: u8,
    /// U8: how the kinds were chosen (meaningful when not off; every off
    /// switch is [`Switch::OFF`]).
    source: Source,
}

impl Switch {
    pub(crate) const OFF: Switch = Switch {
        mode: Mode::Off,
        listed: 0,
        explicit: 0,
        source: Source::Listed,
    };

    /// U8: the switch of an unset variable with [`UNSET_IS_ON`]: mode on,
    /// [`DEFAULT_KINDS`], no explicit kind, source `default`.
    pub(crate) const DEFAULT_ON: Switch = Switch {
        mode: Mode::On,
        listed: default_bits(),
        explicit: 0,
        source: Source::Default,
    };

    /// A switch with `mode` and the listed `kinds` (tests): as
    /// `<mode>:<kinds>`, so every listed kind is explicit.
    #[cfg(test)]
    pub(crate) fn new(mode: Mode, kinds: &[Kind]) -> Self {
        if mode == Mode::Off {
            return Self::OFF;
        }
        let listed = kinds.iter().fold(0, |bits, kind| bits | kind.bit());
        Self {
            mode,
            listed,
            explicit: listed,
            source: Source::Listed,
        }
    }

    /// How the kinds were chosen (U8).
    pub(crate) fn source(self) -> Source {
        self.source
    }

    /// Whether this is the unset switch's default (not off, source
    /// `default`): the only switch whose incompatible settings drop a kind
    /// or turn it off with a notice instead of refusing the run (U8).
    pub(crate) fn is_default(self) -> bool {
        self.mode != Mode::Off && self.source == Source::Default
    }

    /// Whether `kind` was named in a `:<kinds>` list (U8: the run-level
    /// rule binds it).
    pub(crate) fn explicit(self, kind: Kind) -> bool {
        self.explicit & kind.bit() != 0
    }

    /// The enabled kinds named in a `:<kinds>` list, in canonical order.
    pub(crate) fn explicit_kinds(self) -> Vec<Kind> {
        self.enabled_kinds()
            .into_iter()
            .filter(|kind| self.explicit(*kind))
            .collect()
    }

    /// This switch without `kind` (U8: a default kind whose route a setting
    /// turned off).
    pub(crate) fn without(self, kind: Kind) -> Self {
        Self {
            listed: self.listed & !kind.bit(),
            explicit: self.explicit & !kind.bit(),
            ..self
        }
    }

    /// U8: the fields appended to the `UNCONTRACTED_SWITCH` line after the
    /// existing ones (log parsers read `mode=` and `kinds=`):
    /// ` source=<default|bare|listed> binding=<explicit kinds or none>`.
    pub(crate) fn source_fields(self) -> String {
        let binding = self.explicit_kinds();
        format!(
            " source={} binding={}",
            self.source.as_str(),
            if binding.is_empty() {
                "none".to_owned()
            } else {
                join_kinds(&binding)
            }
        )
    }

    /// The switch of a value of the variable (`None`: unset).
    pub(crate) fn parse(value: Option<&str>) -> std::result::Result<Self, String> {
        let bad = |value: &str| {
            format!(
                "{VARIABLE} must be off, on or check[:<kinds>] (kinds: root|a, child|b, ir-hard|c, quotient|d, surrogate|e, insertion|f, comma separated), not `{value}`"
            )
        };
        let Some(value) = value.map(str::trim) else {
            return Ok(if unset_is_on() {
                Self::DEFAULT_ON
            } else {
                Self::OFF
            });
        };
        let (head, kinds) = match value.split_once(':') {
            Some((head, kinds)) => (head.trim(), Some(kinds)),
            None => (value, None),
        };
        let mode = match head {
            "" | "0" | "off" if kinds.is_none() => return Ok(Self::OFF),
            "on" | "1" => Mode::On,
            "check" => Mode::Check,
            _ => return Err(bad(value)),
        };
        let (listed, explicit, source) = match kinds {
            None => (default_bits(), 0, Source::Bare),
            Some(list) => {
                let mut bits = 0;
                for entry in list.split(',') {
                    let Some(kind) = Kind::parse(entry.trim()) else {
                        return Err(bad(value));
                    };
                    bits |= kind.bit();
                }
                (bits, bits, Source::Listed)
            }
        };
        Ok(Self {
            mode,
            listed,
            explicit,
            source,
        })
    }

    /// Whether a record of `kind` is built under this switch.
    pub(crate) fn enabled(self, kind: Kind) -> bool {
        self.mode != Mode::Off && self.listed & kind.bit() != 0 && kind.implemented()
    }

    /// The enabled kinds, in canonical order.
    pub(crate) fn enabled_kinds(self) -> Vec<Kind> {
        Kind::ALL
            .into_iter()
            .filter(|kind| self.enabled(*kind))
            .collect()
    }

    /// The listed kinds this build does not emit (accepted and inert).
    pub(crate) fn inert_kinds(self) -> Vec<Kind> {
        Kind::ALL
            .into_iter()
            .filter(|kind| self.listed & kind.bit() != 0 && !kind.implemented())
            .collect()
    }

    /// `#uncontracted=<enabled cacheable kinds>` in mode on with at least one
    /// enabled kind whose values can reach the Δ cache (every kind but
    /// `root`: a diagram root's value never does, while an IR hard part's
    /// does, through the Δ of the child it belongs to); `None` otherwise,
    /// check mode included (every value is then today's), so the Δ-cache key
    /// is today's (U7a review M2).
    pub(crate) fn cache_key_suffix(self) -> Option<String> {
        if self.mode != Mode::On {
            return None;
        }
        let kinds = self
            .enabled_kinds()
            .into_iter()
            .filter(|kind| *kind != Kind::Root)
            .collect::<Vec<_>>();
        (!kinds.is_empty()).then(|| format!("#uncontracted={}", join_kinds(&kinds)))
    }

    /// The `UNCONTRACTED_SWITCH` line (printed once, at the first read).
    pub(crate) fn line(self) -> String {
        let inert = self.inert_kinds();
        format!(
            "UNCONTRACTED_SWITCH mode={} kinds={} inert={}",
            self.mode.as_str(),
            join_kinds(&self.enabled_kinds()),
            if inert.is_empty() {
                "none".to_owned()
            } else {
                join_kinds(&inert)
            }
        )
    }
}

pub(crate) fn join_kinds(kinds: &[Kind]) -> String {
    kinds
        .iter()
        .map(|kind| kind.as_str())
        .collect::<Vec<_>>()
        .join(",")
}

/// The switch of the environment and the check's exception list.
struct Environment {
    switch: Switch,
    exceptions: super::uncontracted_ledger::Exceptions,
}

/// The switch of the environment, read and checked once
/// ([`super::uncontracted_ledger::initialise`]: strict, the PINT6 dump, the
/// kinds, the exception list): an error refuses the run at [`validate`] (the
/// beta's start-up) and panics at the first use otherwise, as
/// `GAMMALOOP_INSERTION_CLOSURE` does.
static ENVIRONMENT: LazyLock<std::result::Result<Environment, String>> = LazyLock::new(|| {
    let read = |name: &str| match std::env::var(name) {
        Ok(value) => Ok(Some(value)),
        Err(std::env::VarError::NotPresent) => Ok(None),
        Err(std::env::VarError::NotUnicode(value)) => {
            Err(format!("{name}={value:?} is not unicode"))
        }
    };
    ENVIRONMENT_READ.store(true, Ordering::SeqCst);
    let parsed = Switch::parse(read(VARIABLE)?.as_deref())?;
    // U8: a default switch demoted before this read (the beta's
    // `--grouping skeletons`, [`demote_default`]) is off from the start
    let early = DEMOTED
        .get()
        .filter(|_| parsed.is_default())
        .map(String::as_str);
    let super::uncontracted_ledger::Initialised {
        switch,
        exceptions,
        dropped,
        demoted,
    } = super::uncontracted_ledger::initialise(
        if early.is_some() { Switch::OFF } else { parsed },
        read(STRICT_VARIABLE)?.as_deref(),
        read(super::uncontracted_ledger::TIMING_VARIABLE)?.as_deref(),
        || super::uncontracted_ledger::Routes {
            uv_children_rstar: matches!(
                super::plan::UvChildrenRoute::from_environment(),
                super::plan::UvChildrenRoute::Rstar { .. }
            ),
            ir_hard_child: true,
            ir_quotient: super::top_mass::ir_quotient().map_err(|error| error.to_string()),
            ir_dirac: super::ir_dirac::ir_dirac_mode().map_err(|error| error.to_string()),
        },
        || super::pint6_dump::settings().is_some(),
        read(super::uncontracted_ledger::EXCEPTIONS_VARIABLE)?.as_deref(),
    )?;
    // U7c (K5): the hole-cut mode, read and resolved here, the only reader of
    // the variable, and ONLY with the kind `surrogate` enabled: a K5 variable
    // never affects a run without the kind (a bad value refuses a K5 run at
    // start-up and is ignored otherwise, as with the switch off)
    let hole_cut = k5::start_up_hole_cut(switch, || read(k5::HOLE_CUT_VARIABLE))?;
    if switch.mode != Mode::Off {
        eprintln!(
            "{} strict=1 exceptions={}{}{}{}",
            switch.line(),
            match &exceptions.digest {
                Some(digest) => format!("{}:{digest}", exceptions.entries.len()),
                None => "none".to_owned(),
            },
            // a witness build only (feature `uncontracted-witness`)
            super::uncontracted_ledger::witness()
                .map_or_else(String::new, |witness| format!(" witness={witness}")),
            // U8: appended after the existing fields
            switch.source_fields(),
            if dropped.is_empty() {
                String::new()
            } else {
                format!(
                    " dropped={}",
                    dropped
                        .iter()
                        .map(|(kind, reason)| format!("{}:{reason}", kind.as_str()))
                        .collect::<Vec<_>>()
                        .join(",")
                )
            }
        );
        for (kind, reason) in &dropped {
            eprintln!(
                "UNCONTRACTED_SWITCH_NOTICE source=default dropped={}:{reason}: {}",
                kind.as_str(),
                super::uncontracted_ledger::dropped_text(*kind, reason)
            );
        }
        if let Some(hole_cut) = hole_cut {
            eprintln!(
                "UNCONTRACTED_K5_HOLE_CUT mode={} reader_single_hedge={}",
                k5::hole_cut_name(hole_cut),
                k5::reader_accepts_single_hedge()
            );
        }
    }
    if let Some(reason) = early.or(demoted.as_deref()) {
        eprintln!("{}", demoted_line(reason));
    }
    Ok(Environment { switch, exceptions })
});

/// U8: the reason a default switch was turned off ([`demote_default`]; the
/// first reason wins).
static DEMOTED: std::sync::OnceLock<String> = std::sync::OnceLock::new();

/// U8: whether [`ENVIRONMENT`] has been read (a demotion after it prints its
/// own notice).
static ENVIRONMENT_READ: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// The notice of a default switch turned off.
fn demoted_line(reason: &str) -> String {
    format!("UNCONTRACTED_SWITCH mode=off source=default reason={reason}")
}

/// U8: turn a DEFAULT switch (the variable unset, [`Source::Default`]) off
/// for the run, with the notice `UNCONTRACTED_SWITCH mode=off
/// source=default reason=<reason>`: `Ok(true)`. A written value (off, a
/// bare `on` / `check`, a list) is left alone: `Ok(false)`, and the caller
/// keeps its refusal for an explicit switch. A malformed value is the
/// start-up error [`validate`] gives. Call it at start-up, before the first
/// diagram; a caller that read the identity before must read it again.
pub(crate) fn demote_default(reason: &str) -> std::result::Result<bool, String> {
    let value = match std::env::var(VARIABLE) {
        Ok(value) => Some(value),
        Err(std::env::VarError::NotPresent) => None,
        Err(std::env::VarError::NotUnicode(value)) => {
            return Err(format!("{VARIABLE}={value:?} is not unicode"));
        }
    };
    if !Switch::parse(value.as_deref())?.is_default() {
        return Ok(false);
    }
    if DEMOTED.set(reason.to_owned()).is_ok() && ENVIRONMENT_READ.load(Ordering::SeqCst) {
        // read before: the notice now, unless the initialisation had
        // already turned it off (its own notice)
        if matches!(&*ENVIRONMENT, Ok(environment) if environment.switch.mode != Mode::Off) {
            eprintln!("{}", demoted_line(reason));
        }
    }
    Ok(true)
}

fn environment() -> Switch {
    match &*ENVIRONMENT {
        // U8: a default switch demoted after the read
        Ok(environment) if environment.switch.is_default() && DEMOTED.get().is_some() => {
            Switch::OFF
        }
        Ok(environment) => environment.switch,
        Err(error) => panic!("{error}"),
    }
}

/// U8: the source of the switch in force (`None` off).
pub(crate) fn source() -> Option<Source> {
    let switch = switch();
    (switch.mode != Mode::Off).then(|| switch.source())
}

/// The switch's initialisation: `Err` for a value the run refuses (call at
/// start-up for an early error; the beta does).
pub(crate) fn validate() -> Result<()> {
    match &*ENVIRONMENT {
        Ok(_) => Ok(()),
        Err(error) => Err(eyre!("{error}")),
    }
}

/// The hole-cut mode of the environment (U7c, [`k5::hole_cut`]): the one
/// resolved at the switch's initialisation (the default `form` with the
/// switch off or the kind not enabled, where it is never used).
pub(super) fn environment_hole_cut() -> k5::HoleCut {
    match &*ENVIRONMENT {
        Ok(_) => k5::resolved_hole_cut().unwrap_or(k5::HoleCut::Form),
        Err(error) => panic!("{error}"),
    }
}

/// The exception list of the environment (empty unless check mode reads
/// one).
pub(super) fn exceptions() -> super::uncontracted_ledger::Exceptions {
    match &*ENVIRONMENT {
        Ok(environment) => environment.exceptions.clone(),
        Err(error) => panic!("{error}"),
    }
}

thread_local! {
    static TEST_SWITCH: Cell<Option<Switch>> = const { Cell::new(None) };
}

/// The switch in force on this thread (the environment's, or a test's).
pub(crate) fn switch() -> Switch {
    TEST_SWITCH.with(Cell::get).unwrap_or_else(environment)
}

/// Tests: run `f` with `switch` on this thread, never through the
/// environment (restored on unwinding too).
#[cfg(test)]
pub(crate) fn with_switch<T>(switch: Switch, f: impl FnOnce() -> T) -> T {
    struct Restore(Option<Switch>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0;
            TEST_SWITCH.with(|slot| slot.set(previous));
        }
    }
    let _restore = Restore(TEST_SWITCH.with(|slot| slot.replace(Some(switch))));
    f()
}

/// The Δ-cache key suffix of the switch in force (`None` when off), and,
/// on or check, `#uncontracted-inert=<kind>` for an R* child Δ looked up
/// inside a scope whose records are a kind the switch does not enable (an
/// insertion surrogate's R*, a decorated quotient's R*, an IR hard part
/// with `ir-hard` not listed) while a cacheable kind (`child`, `ir-hard`) is
/// enabled: such a fill builds no record, so it must never serve the same
/// child of an enabled kind, which would then be neither compared nor
/// counted (review of the U7a delta, refusal-integrity lens, finding 1).
/// Off (and with no cacheable kind enabled): nothing, today's key.
pub(crate) fn cache_key_suffix() -> Option<String> {
    let switch = switch();
    let mut suffix = switch.cache_key_suffix();
    // only when a fill can hold records at all (a cacheable kind enabled):
    // without one no lookup counts a hit, and the key stays today's
    if switch.mode != Mode::Off
        && (switch.enabled(Kind::Child)
            || switch.enabled(Kind::IrHard)
            || switch.enabled(Kind::Surrogate))
    {
        let kind = classify(true);
        if !switch.enabled(kind) {
            suffix
                .get_or_insert_with(String::new)
                .push_str(&format!("#uncontracted-inert={}", kind.as_str()));
        }
    }
    suffix
}

// ---------------------------------------------------------------------------
// Scopes and kinds
// ---------------------------------------------------------------------------

/// A special scope that makes the records inside it their own kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Scope {
    /// The R* of a decorated IR quotient (`quotient_rstar`).
    Quotient,
}

thread_local! {
    static SCOPE: RefCell<Option<Scope>> = const { RefCell::new(None) };
}

/// Run `f` inside `scope` (restored on unwinding too). With the switch off it
/// just calls `f`, unless `GAMMALOOP_UNCONTRACTED_TIMING=1` keys the off
/// run's occurrences, which then need the kinds an on run gives them.
pub(super) fn scoped<T>(scope: Scope, f: impl FnOnce() -> T) -> T {
    if switch().mode == Mode::Off && !super::uncontracted_ledger::timing_enabled() {
        return f();
    }
    let slot = ScopedSlot::enter(&SCOPE, scope);
    let out = f();
    slot.exit();
    out
}

pub(super) fn in_scope(scope: Scope) -> bool {
    SCOPE.with(|slot| *slot.borrow() == Some(scope))
}

/// The kind of a K3 record (the IR hard part hook of `ir_hard_child`):
/// `ir-hard`, unless the hard part belongs to the R* of a decorated IR
/// quotient or of an insertion surrogate, whose kinds take every record
/// inside them (U7c / U7d enable those, with their own vertices); so
/// `ir-hard` alone never reaches a graph that carries a decorated or
/// surrogate vertex.
pub(super) fn classify_ir_hard() -> Kind {
    if in_scope(Scope::Quotient) {
        Kind::Quotient
    } else if super::expression::dressed_scope() && !super::expression::skeleton_scope() {
        Kind::Surrogate
    } else {
        Kind::IrHard
    }
}

/// The kind of a record at the hook: the innermost special scope, else root
/// (a diagram root, `root_boundary` none) or child (a proper UV child).
pub(super) fn classify(support_root: bool) -> Kind {
    if super::expression::ir_hard_fixed_mass() {
        Kind::IrHard
    } else if in_scope(Scope::Quotient) {
        Kind::Quotient
    } else if super::expression::dressed_scope() && !super::expression::skeleton_scope() {
        Kind::Surrogate
    } else if support_root {
        Kind::Child
    } else {
        Kind::Root
    }
}

// ---------------------------------------------------------------------------
// The call site
// ---------------------------------------------------------------------------

/// The closure of a closed K2 child, as data (today it exists only inside
/// the opaque normalisation callback and, when admitted, in `closed_root`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ChildClosure {
    Isotropic,
    DiracVertex,
    DiracSelfEnergy,
    /// The R* root of a decorated IR quotient closed by the projector of
    /// the root that owns the IR correction (lane quotient3; normalisation 1:
    /// the owner's normalisation is applied to the soft-side coefficient).
    QuotientRoot,
}

impl ChildClosure {
    pub(super) fn as_str(self) -> &'static str {
        match self {
            Self::QuotientRoot => "quotient_root",
            Self::Isotropic => "isotropic",
            Self::DiracVertex => "dirac_vertex",
            Self::DiracSelfEnergy => "dirac_self_energy",
        }
    }
}

/// A closed child's closure: its kind, its normalisation and the slot it
/// leaves open (the Dirac self-energy's fresh `nu`).
#[derive(Clone, Debug)]
pub(super) struct ClosureData {
    pub kind: ChildClosure,
    pub normalization: Atom,
    /// The open slot (diagnostics; vakint derives `open` from the record).
    #[allow(dead_code)]
    pub open: Option<Atom>,
}

/// A closed child's closure as data for its records (read only at the hook,
/// on the evaluation's own thread); `None` with the switch off, so nothing is
/// cloned on today's path.
pub(super) fn closure_data(
    kind: ChildClosure,
    normalization: &Atom,
    open: Option<&Atom>,
) -> Option<ClosureData> {
    (switch().mode != Mode::Off).then(|| ClosureData {
        kind,
        normalization: normalization.clone(),
        open: open.cloned(),
    })
}

/// A borrowed view of one evaluation at the hook ([`super::evaluate`] builds
/// it): this module never touches the evaluation's own fields.
pub(super) struct Site<'a> {
    pub graph: &'a Graph,
    pub model: &'a Model,
    pub plan: &'a RStarPlan,
    pub term: &'a UvPreparationTerm,
    pub children: &'a BTreeMap<SuBitGraph, Atom>,
    pub root_closure: Option<&'a Atom>,
    pub closed_root: Option<&'a ClosedRootNormalization>,
    pub closure_data: Option<&'a ClosureData>,
    /// Whether the evaluation has a root projector (callback).
    pub root_projector: bool,
    /// The carriers of the outer Taylor step (the K2 record's crown).
    pub root_edges: &'a [EdgeIndex],
    pub reference_mass_squared: Symbol,
    pub auxiliary_mass_squared: &'a Atom,
    pub settings: &'a VakintSettings,
    pub vakint: &'a Vakint,
    pub uv_settings: &'a UVgenerationSettings,
    pub top_mass: Option<TopMassTerms>,
    /// The settings' ε (diagnostics).
    #[allow(dead_code)]
    pub epsilon: Symbol,
    /// Which route today's path takes (`boundary`, `whole`,
    /// `declined:<admission reason>`; `ir_hard` for K3), for the log.
    pub today: String,
    /// A K3 record's IR hard part (`None` at the ordinary hook).
    pub ir_hard: Option<IrHardSite<'a>>,
}

/// What the IR hard part hook (`ir_hard_child`) adds to a [`Site`] for one
/// remainder term of `H(γ)`.
#[derive(Clone, Copy, Debug)]
pub(super) struct IrHardSite<'a> {
    /// The correction, its term and the depth attempt (the label).
    pub correction: usize,
    pub term: usize,
    pub attempt: usize,
    /// The hard part's edge ids (the label).
    pub hard: &'a str,
    /// `ω`, the Taylor degree.
    pub degree: usize,
    /// The Laurent terms of the returned value: the remainder's loops plus
    /// the quotient's extra loops (`integrate_ir_hard_term`).
    pub depth: usize,
    /// The IR Dirac closure multiplied into the remainder (the projector).
    pub closure: Option<&'a super::expression::DiracBoundary>,
}

impl Site<'_> {
    /// The record's depth: K3 its own, else the remainder's loops.
    fn depth(&self) -> usize {
        self.ir_hard
            .map_or(self.term.remainder.loops, |ir_hard| ir_hard.depth)
    }
}

/// The Laurent order through which a value of `depth` terms over `loops`
/// loops is complete (`ε^(depth - loops - 1)`; `ε^-1` for K1 / K2).
pub(super) fn valid_order(depth: usize, loops: usize) -> i64 {
    depth as i64 - loops as i64 - 1
}

/// A record that is not built or not evaluated: today's path takes it when
/// the refusal is DESIGNED ([`DESIGNED_LOCAL`], [`DESIGNED_VAKINT`]); any
/// other is an error (U7a review B1).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Decline {
    pub code: String,
    pub detail: String,
    /// A designed refusal (the closed lists), not a bug.
    pub designed: bool,
}

/// The emitter's designed refusals (U7a review B1), a CLOSED list: a record
/// the format or this build does not state. Every other local code
/// (`routing`, `crown` (a K2 / K3 crown that is not the remainder's soft
/// edges, or a graph whose edge ids reach [`PAIRED_LEG_OFFSET`]; helper VH
/// round 2, R2-M4 / R2-M5), `missing_child`, `product_mismatch`, `text`,
/// `taylor`, `closure_data_missing`, `normalisation_mismatch`,
/// `finish_tensor`, `vakint:Empty`, and K3's `ir_hard_site_missing`,
/// `ir_dirac_closure`, ...) is a bug of the emitter or of the site:
/// `outcome=error:<code>`. So are the record builder's states `sigma` (σ
/// does not fold a root leg onto ±p(1)), `root_crown_paired` (a K1 crown
/// edge with both ends in the root) and `root_normalisation_momentum` (a
/// closed-root factor that is not a scalar times a power of p²): they never
/// occur on a correct site (helper VH round 2, R2-I3). So are the C7
/// settings exceptions ([`settings_refusal`]: `vakint_normalization`,
/// `vakint_evaluation_methods`; settings a record must never be built
/// under) and a Δ with a non-local or non-literal form at a `ct:` node
/// (`insertion_nonlocal`, [`nonlocal_form`]).
///
/// `one_loop_tree_cut` (U7-PLAN 14(d), narrowed as Astra U7a asks: "keep the
/// rebase test narrow"): ONLY a remainder whose one internal propagator is
/// the closing line ([`single_propagator`]; after the Taylor step a massive
/// tadpole, which vakint's closure entry refuses as "every line is
/// massive"; B_self_energy_L4_0049 id 8), of any kind. Every other one-loop
/// remainder is a record, although today's route names each of them
/// `one_loop_tree_cut` (it integrates them whole).
///
/// `factor_eps_pole` (second rebase onto the gated G-D, IRH (iii)): a field
/// outside the insertions that is not provably regular at ε = 0
/// ([`factor_eps_pole`], [`record_eps_pole`]), of any kind. The gated
/// grammar lets only insertion coefficients carry poles; such a record is
/// correct but not stateable, so it is declined before it is written (vakint's
/// `NotScalar` "a pole in ε outside an insertion" is NOT a designed row: our
/// record reaching it stays an error). Graph-dependent, not a setting code.
/// No production record has such a field (census of 15,129 dumped records:
/// no ε, negative powers only of d, d-1, d+2 in `prefactor_scalars`); the
/// synthetic `hidden` input of the IRH gates (ε^-1 in a quotient vertex) is
/// its witness.
///
/// `uvind_head` (U8 condition (i), one name for every kind): a record field
/// that carries the UV numerator-index function `gammalooprs::uvind`
/// ([`record_uvind_head`]). vakint's reader refuses that function head (`a
/// function head that is not allowed in <field>`, NOT a designed row, so a
/// record of ours reaching it would be the error `vakint:<variant>` and, with
/// the switch on, a failed diagram); such a record is declined before it is
/// written and today's route takes the remainder. Graph-dependent, not a
/// setting code. No production record has one (0 of 26,929 dumped records).
///
/// K3 (U7b) adds NO code: a K3 record can hit only rows already here,
/// `insertion_mass_symbol` (a UV child's Δ with a mass symbol at a `ct:`
/// node where independent crown legs meet, as K2),
/// `insertions_share_a_vertex`, `pint6_dump` and `one_loop_tree_cut` (a
/// one-loop term whose only line is the closing one); its zero-loop terms
/// and its order-0 corrections are not attempted at all ([`NoRecord`]); the
/// root-only codes (`open_root`, `root_normalisation_opaque`) and
/// `top_mass_mode` cannot occur (its crown is independent, its mass is fixed
/// whatever the top-mass mode).
pub(super) const DESIGNED_LOCAL: &[&str] = &[
    "pint6_dump",
    "zero_loops",
    "kind_not_built",
    "child_not_built",
    "open_root",
    "root_normalisation_opaque",
    "additional_normalization",
    "top_mass_mode",
    "insertion_mass_symbol",
    // lane sites2 (B L4 55, B_self_energy_L4_0219): a VERTEX factor carrying
    // R*'s auxiliary mass (a decorated quotient's decorated vertex: the outer
    // hard part's moment at the fixed auxiliary mass); vakint admits it only
    // as the Taylor line's mass. Declined before the record is written (was a
    // hard error since the quotient kind, f30fdc1704); today's path takes it
    "vertex_mass_symbol",
    "insertions_share_a_vertex",
    "no_closing_line",
    "factor_eps_pole",
    // U7c (K5): a K3-shaped IR hard term inside an insertion surrogate's R*
    // (no verified fixture; Astra #10 keeps such terms out of `ir-hard`):
    // declined before its record is built, today's path takes it
    "surrogate_ir_hard",
    // The scalar closure carries epsilon line powers that the polynomial record cannot encode.
    "surrogate_analytic_line",
    // U7c (K5): a record that holds only part of a hole's chain (a hole of
    // two or more loops above four loops; no verified fixture): declined
    // before its record is built, today's path takes it
    "surrogate_split_chain",
    // U7c (K5): a record that holds a hole's anchor but not its far end, only
    // with GAMMALOOP_UNCONTRACTED_K5_HOLE_CUT=decline (or `auto` on a reader
    // without the single-hedge ins: form); the default `form` emits it
    "surrogate_hole_cut", // U8 condition (i), a route-wide name: a record carrying the function head
    // gammalooprs::uvind, which vakint's reader refuses ("a function head that
    // is not allowed"): declined before it is written, today's path takes it
    // ([`record_uvind_head`]; the surrogate kind here, root / child / ir-hard
    // in beta's U8 commit)
    "uvind_head",
];

/// The designed codes caused by a SETTING of the run or of the calling
/// evaluation, not by the record's graph (a sub-list of [`DESIGNED_LOCAL`]):
/// the PINT6 dump, a kind or child this build does not emit, an open root
/// (no root closure or projector: the caller's entry, e.g. a K5 surrogate
/// root under `GAMMALOOP_SURROGATE_CLOSED_ROOT=0`), a root projector
/// without its normalisation as data, `additional_normalization` other than
/// "1" and a top-mass mode other than keep. Such a code declines every
/// record of its record class ([`Attempt::shape`]) in the evaluation, so
/// the ledger fails a diagram-kind whose records of one shape ALL declined
/// with nothing compared (check) / taken (on) and at least one of these
/// codes, even when records of another shape of the same kind compared
/// (helper VH 2's `k5_beta_ledger_misses_settings_wide_root_declines`:
/// 16 K5 surrogate roots `open_root`, 35 surrogate children compared, the
/// kind-wide all-declined rule passed it). The other designed codes depend
/// on the record's graph (`one_loop_tree_cut`, `insertion_mass_symbol`, ...)
/// and stay under the kind-wide rule only.
pub(super) const SETTING_CODES: &[&str] = &[
    "pint6_dump",
    "kind_not_built",
    "child_not_built",
    "open_root",
    "root_normalisation_opaque",
    "additional_normalization",
    "top_mass_mode",
];

/// Whether `code` (of `declined:<code>`) is a [`SETTING_CODES`] code.
pub(super) fn is_setting_code(code: &str) -> bool {
    SETTING_CODES.contains(&code)
}

/// vakint's designed refusals, matched by the error variant AND the prefix of
/// its detail AND a phrase the detail must contain (`(variant, detail prefix,
/// phrase, code)`, phrase `""`: none; the code is `vakint:<code>`). THE ONE
/// TABLE of the matching: a change of vakint's refusals is an edit of this
/// table, nothing else.
///
/// Rule (U7-PLAN requirements 13 and 14): the source is vakint's refusal
/// table, `crates/vakint/tests/fixtures/factorized_refusals.tsv` (one row
/// `refusal<TAB><variant><TAB><detail template>` per refusal the factorised
/// code constructs, placeholders `<>`; vakint's own test keeps it equal to
/// the source both ways). vakint refuses by the format every variant except
/// `Evaluation` and `Oracle` (failed inside: hard errors). Our designed list
/// is a SUBSET of it: a record we emit is declined (today's path takes it)
/// only for a row whose variant is the error's, whose prefix starts the
/// detail and matches the start of a row's template, and whose phrase the
/// detail contains (checked by
/// `designed_vakint_rows_are_a_subset_of_the_frozen_refusals`). Every other refusal of OUR records is an error,
/// `outcome=error:vakint:<Variant>` (our bug: the reader's `Text*`, the index
/// and momentum rules, `Graph`, `ColourInFactor`, every other `Closure`,
/// `Insertion` and `Ports` row, the entry's wrapped internal failures);
/// `Evaluation` and `Oracle` are always errors.
///
/// Rows and their source rows:
/// * `Taylor degree `: Closure, "Taylor: degree > 2".
/// * `the projector contains Q(`: Closure, "a projector with a momentum
///   under a Taylor step" (frozen prefix `the projector contains `; the
///   narrower `Q(` keeps "the momentum of internal edge" an error).
/// * `a compact slash gamma(a, b, Q(x, mink(D))) in the projector`: Ports,
///   R4 (14(a): Ports, not Closure).
/// * `open slot ` with the phrase `is not a Lorentz slot`: Closure, the
///   closure entry's open bispinor slot (`open slot <> is not a Lorentz
///   slot ...`). The phrase is needed (helper VH round 2, R2-I4): the prefix alone also
///   starts the vacuum entry's "open slot ..: only Lorentz slots .. stay
///   open", which is `Evaluation`.
/// * `contains a mass symbol `: Insertion, OQ-28.
/// * `the factor has `: Insertion, more than 4 open slots or degree > 2.
/// * Gamma5, LeviCivita: by name (struct variants without a free-text
///   detail, so the table has no row for them; refused by the format).
/// * `every line is massive: not a closure`: Closure, a validation refusal
///   (a closure record whose vacuum sector after series merging is the
///   closing line alone, a massive tadpole). A backstop (U7-PLAN 14(d)): the emitter
///   declines that shape first ([`single_propagator`], `one_loop_tree_cut`),
///   so vakint should never see it; a `vakint:all_massive` decline means the
///   emitter's shape test missed one.
///
/// K3 (U7b) adds NO row. Of these, a K3 record can legitimately hit
/// `taylor_degree` (`ω > 2`; r6 has `ω <= 2`), `open_spinor` (a hard part
/// whose open quark line the IR Dirac closure does not close: a declined
/// shape other than r6's `no_spinor`; `GAMMALOOP_IR_DIRAC_CLOSURE=off`, a
/// setting, is refused at the switch's initialisation with `ir-hard`
/// enabled), `insertion_mass_symbol`, `insertion_slots`, `gamma5`,
/// `levi_civita` and the `all_massive` backstop; `projector_momentum` and
/// `compact_slash` cannot occur (the IR Dirac closure
/// `gamma(c, r, mink(D, nu))` is momentum free, and a local check makes a
/// momentum in it an error, `ir_dirac_closure`).
pub(super) const DESIGNED_VAKINT: &[(&str, &str, &str, &str)] = &[
    // (vakint fe7147123e: no Taylor degree cap; a projector with external
    // momenta acts after the step and is refused only when inhomogeneous)
    (
        "Closure",
        "the projector ",
        "is not homogeneous",
        "projector_inhomogeneous",
    ),
    (
        "Ports",
        "a compact slash gamma(a, b, Q(x, mink(D))) in the projector",
        "",
        "compact_slash",
    ),
    (
        "Closure",
        "open slot ",
        "is not a Lorentz slot",
        "open_spinor",
    ),
    (
        "Insertion",
        "contains a mass symbol ",
        "",
        "insertion_mass_symbol",
    ),
    ("Insertion", "the factor has ", "", "insertion_slots"),
    ("Gamma5", "", "", "gamma5"),
    ("LeviCivita", "", "", "levi_civita"),
    (
        "Closure",
        "every line is massive: not a closure",
        "",
        "all_massive",
    ),
];

/// Whether `code` is the code of a designed refusal as an outcome names it
/// (`declined:<code>`): a [`DESIGNED_LOCAL`] code or `vakint:<code>` of a
/// [`DESIGNED_VAKINT`] row. Only these can be named by an exception of a
/// check run ([`super::uncontracted_ledger::parse_exceptions`]): an error is
/// never excepted.
pub(super) fn is_designed_code(code: &str) -> bool {
    DESIGNED_LOCAL.contains(&code)
        || is_designed_section_code(code)
        || code
            .strip_prefix("vakint:")
            .is_some_and(|code| DESIGNED_VAKINT.iter().any(|row| row.3 == code))
}

/// The designed code a K3 record gets when its IR correction declines as a
/// whole after the record ran ([`super::uncontracted_ledger::Section`]):
/// only `ir_hard_guard:budget` (the exhausted budget of
/// `GAMMALOOP_IR_HARD_CHILD_GUARD=1`, a resource decline; today's closed
/// path computes the correction). Never an attempt's outcome.
///
/// Pre-review of the U7a delta (findings 3 and 4): the route's own declines
/// are NOT designed codes of a record. In mode on a route decline after its
/// K3 records were taken is caused by (or at least follows) the new values
/// and is the error `ir_hard_route:<reason head>`; a panic or an error the
/// guard caught is the error `ir_hard_guard:<panic|error>`, inside a record
/// or not. Neither can be named by an exception.
pub(super) fn is_designed_section_code(code: &str) -> bool {
    code == "ir_hard_guard:budget"
}

impl Decline {
    fn new(code: impl Into<String>, detail: impl Into<String>) -> Self {
        let code = code.into();
        Self {
            designed: DESIGNED_LOCAL.contains(&code.as_str()),
            code,
            detail: detail.into(),
        }
    }

    /// A refusal of vakint's frozen reader or entry: designed when its
    /// variant, detail prefix and phrase are a row of [`DESIGNED_VAKINT`],
    /// else an error by variant.
    pub(super) fn vakint(error: &FactorizedError) -> Self {
        let (name, detail) = variant_detail(error);
        let row = DESIGNED_VAKINT.iter().find(|(variant, prefix, phrase, _)| {
            *variant == name
                && detail
                    .is_some_and(|detail| detail.starts_with(prefix) && detail.contains(phrase))
        });
        match row {
            Some((_, _, _, code)) => Self {
                code: format!("vakint:{code}"),
                detail: error.to_string(),
                designed: true,
            },
            None => Self {
                code: format!("vakint:{name}"),
                detail: error.to_string(),
                designed: false,
            },
        }
    }
}

/// The variant name of a vakint factorised error (`Closure`, `Ports`, ...)
/// and its `detail` field ("" for the variants matched by name only).
fn variant_detail(error: &FactorizedError) -> (String, Option<&str>) {
    match error {
        FactorizedError::Closure { detail } => ("Closure".into(), Some(detail)),
        FactorizedError::Ports { detail } => ("Ports".into(), Some(detail)),
        FactorizedError::Insertion { detail, .. } => ("Insertion".into(), Some(detail)),
        FactorizedError::Gamma5 { .. } => ("Gamma5".into(), Some("")),
        FactorizedError::LeviCivita { .. } => ("LeviCivita".into(), Some("")),
        other => (
            format!("{other:?}")
                .split([' ', '{', '('])
                .next()
                .unwrap_or("Unknown")
                .to_owned(),
            None,
        ),
    }
}

/// Whether vakint's error text is the unknown-master refusal (strict
/// unknown-master policy, `UnknownMasterCoefficients`) or its ALARM
/// (`MissingMasterOrders`): a hard error of the record and the diagram, never
/// a fallback (WH-RECORD-FORMAT v1.4 section 7). By text until vakint gives a
/// typed predicate.
pub(super) fn is_unknown_master_text(text: &str) -> bool {
    text.contains("expected master coefficient(s) that are not known yet")
        || text.contains("needs master Laurent coefficients beyond the available expansion depth")
}

/// The hard error of vakint's unknown-master refusal of a record, a
/// diagnostic failure: no fallback may decline it (the IR hard child guard
/// `GAMMALOOP_IR_HARD_CHILD_GUARD=1`, the Δ cache; review of the U7a delta,
/// refusal-integrity finding 2).
pub(super) fn unknown_masters_failure(
    kind: Kind,
    graph: &str,
    id: usize,
    text: &str,
) -> eyre::Report {
    super::ir_dirac::diagnostic_failure(eyre!(
        "UNCONTRACTED kind={} graph={graph} id={id}: vakint refuses the record's unknown master coefficients: {text}",
        kind.as_str()
    ))
}

/// Whether vakint's error text is an exhausted scoped resource budget (the
/// RSS budget of symbolica's `ResourceBudget`, as the closed path's guard
/// detects it by text: `resource budget exhausted`, `exceeds RAM budget`).
pub(super) fn is_budget_text(text: &str) -> bool {
    text.contains("resource budget exhausted") || text.contains("exceeds RAM budget")
}

/// What one attempt gave.
#[derive(Clone, Debug)]
pub(super) enum Outcome {
    /// vakint's value, after `finish_tensor` (today's notation).
    Value(Atom),
    /// A child counterterm Δ is literally zero: the value is 0, no call.
    Zero,
    /// A designed refusal: today's path takes the record.
    Declined(Decline),
    /// Any other refusal (a bug on either side): fails the diagram in check
    /// mode and in mode on (strict is the only behaviour, R2-I1).
    Error(Decline),
}

impl Outcome {
    fn refused(decline: Decline) -> Self {
        if decline.designed {
            Self::Declined(decline)
        } else {
            Self::Error(decline)
        }
    }
}

/// One record attempt at the hook, with everything its log line, its dump
/// and the check need.
#[derive(Clone, Debug)]
pub(super) struct Attempt {
    pub kind: Kind,
    pub graph: String,
    pub id: usize,
    pub loops: usize,
    /// The record's depth and the order `ε^order` through which its value
    /// is complete (and compared in check mode).
    pub depth: usize,
    pub order: i64,
    pub closure: &'static str,
    /// The record's frame shape, its record class for the ledger's
    /// setting-wide rule ([`SETTING_CODES`]): `K1` (a root remainder: the
    /// plan has no root boundary), `K2` (a remainder of a proper UV child),
    /// `K3` (an IR hard term); the kind does not determine it (a K5
    /// surrogate has K1- and K2-shaped records).
    pub shape: &'static str,
    /// The record's text (what vakint read), when built.
    pub text: Option<String>,
    pub outcome: Outcome,
    /// The log fields after `loops=` of a record vakint evaluated.
    fields: String,
    /// Our build (routing, record, round trip), vakint's entry and our
    /// `finish_tensor`, in seconds (0 when not reached).
    pub build_seconds: f64,
    pub evaluate_seconds: f64,
    pub finish_seconds: f64,
    /// vakint::timing over the entry.
    pub delta: Option<vakint::timing::Delta>,
    /// Insertions rewritten by the Δ momentum-conservation step.
    pub conserved: usize,
}

impl Attempt {
    /// The value replacing today's: vakint's, or 0 for a zero insertion.
    pub(super) fn value(&self) -> Option<Atom> {
        match &self.outcome {
            Outcome::Value(value) => Some(value.clone()),
            Outcome::Zero => Some(Atom::Zero),
            Outcome::Declined(_) | Outcome::Error(_) => None,
        }
    }

    /// Whether the attempt is an error (not a designed refusal).
    pub(super) fn is_error(&self) -> bool {
        matches!(self.outcome, Outcome::Error(_))
    }

    pub(super) fn outcome_name(&self) -> String {
        match &self.outcome {
            Outcome::Value(_) => "uncontracted".into(),
            Outcome::Zero => "zero".into(),
            Outcome::Declined(decline) => format!("declined:{}", decline.code),
            Outcome::Error(decline) => format!("error:{}", decline.code),
        }
    }
}

/// Our attempt at one remainder of `kind` (integration id `id`). The routed
/// remainder is built by `remainder` (the untruncated `new_with_closure`
/// remainder today's path routes; K3: the one `ir_hard_child` holds) only
/// when a record is built. `Err`: a hard error (unknown masters), which fails
/// the diagram.
pub(super) fn attempt_build<R: std::borrow::Borrow<RStarIntegrand>>(
    site: &Site<'_>,
    kind: Kind,
    id: usize,
    mode: Mode,
    remainder: impl FnOnce() -> Result<R>,
) -> Result<std::result::Result<Pending, Attempt>> {
    let started = Instant::now();
    let region = &site.term.remainder;
    let depth = site.depth();
    let mut attempt = Attempt {
        kind,
        graph: site.graph.name.clone(),
        id,
        loops: region.loops,
        depth,
        order: valid_order(depth, region.loops),
        closure: closure_name(site, kind),
        shape: shape_of(site),
        text: None,
        outcome: Outcome::Error(Decline::new("unbuilt", "")),
        fields: String::new(),
        build_seconds: 0.0,
        evaluate_seconds: 0.0,
        finish_seconds: 0.0,
        delta: None,
        conserved: 0,
    };
    let built = if super::pint6_dump::settings().is_some() {
        Err(Decline::new(
            "pint6_dump",
            "PINT6 dumps keep today's records",
        ))
    } else if !kind.implemented() {
        Err(Decline::new("kind_not_built", kind.as_str()))
    } else if region.loops == 0 && !matches!(kind, Kind::IrHard | Kind::Quotient) {
        // a zero-loop term (an IR hard part's Δ(γ) alone; a decorated
        // quotient's remainder that is its decorated vertex alone) is vakint's
        // zero-loop closure record (closure/tree.rs); no other kind has one
        Err(Decline::new("zero_loops", "a zero-loop remainder"))
    } else {
        // terminal sink (capture point): the build (routing, children Δ,
        // quotients) is nested work, evaluated immediately
        super::sink::suspended(|| match remainder() {
            Ok(remainder) => build(site, remainder.borrow(), kind, id, mode),
            Err(error) => Err(Decline::new("routing", format!("{error:#}"))),
        })
    };
    let built = match built {
        Ok(Some(built)) => built,
        Ok(None) => {
            attempt.outcome = Outcome::Zero;
            return Ok(Err(attempt));
        }
        Err(decline) => {
            attempt.outcome = Outcome::refused(decline);
            attempt.build_seconds = started.elapsed().as_secs_f64();
            return Ok(Err(attempt));
        }
    };
    let build_seconds = started.elapsed().as_secs_f64();
    attempt.build_seconds = build_seconds;
    attempt.text = Some(built.text.clone());
    attempt.conserved = built.conserved;
    let mut settings = site.settings.clone();
    settings.number_of_terms_in_epsilon_expansion = i64::try_from(depth)?;
    let prefactor = built.record.prefactor.total();
    Ok(Ok(Pending {
        attempt,
        built,
        settings,
        prefactor,
        started,
        depth,
        today: site.today.clone(),
    }))
}

/// A built record waiting for its evaluation ([`attempt_build`] →
/// [`attempt_evaluate`]); it borrows nothing of the site.
pub(super) struct Pending {
    attempt: Attempt,
    built: Built,
    /// The site's settings at the record's depth.
    settings: VakintSettings,
    prefactor: Atom,
    started: Instant,
    depth: usize,
    today: String,
}

impl Pending {
    /// The flavour and index renames of the record, undone on a value (owned:
    /// usable after the pending record is evaluated).
    pub(super) fn renamer(&self) -> impl Fn(&Atom) -> Atom + use<> {
        let flavour = self.built.flavour.clone();
        let index_renames = self.built.index_renames.clone();
        move |value: &Atom| {
            let mut value_back = value.clone();
            for (original, placeholder) in &flavour {
                value_back = value_back.replace(Atom::var(*placeholder)).with(Atom::var(*original));
            }
            for (original, renamed) in &index_renames {
                value_back = value_back.replace(renamed.clone()).with(original.clone());
            }
            value_back
        }
    }
}

/// Our attempt at one remainder of `kind` (integration id `id`). The routed
/// remainder is built by `remainder` (the untruncated `new_with_closure`
/// remainder today's path routes; K3: the one `ir_hard_child` holds) only
/// when a record is built. `Err`: a hard error (unknown masters), which fails
/// the diagram.
pub(super) fn attempt<R: std::borrow::Borrow<RStarIntegrand>>(
    site: &Site<'_>,
    kind: Kind,
    id: usize,
    mode: Mode,
    remainder: impl FnOnce() -> Result<R>,
) -> Result<Attempt> {
    let pending = match attempt_build(site, kind, id, mode, remainder)? {
        Ok(pending) => pending,
        Err(finished) => return Ok(finished),
    };
    // terminal sink, THE capture point (lane-sink cp): a claimed root's
    // record is lowered by vakint's staged factorised entry and captured; it
    // contributes 0 to the immediate value; a refusal fails the diagram
    if kind == Kind::Root && super::sink::record_capture_active() {
        let mut attempt = pending.attempt;
        let counted = vakint::timing::Snapshot::now();
        let evaluate_started = Instant::now();
        super::sink::capture_record(
            site.vakint,
            &pending.settings,
            &pending.built.record,
            &pending.prefactor,
            &pending.built.flavour,
            &pending.built.index_renames,
            id,
            site.term.remainder.loops,
        )?;
        attempt.delta = Some(counted.elapsed());
        attempt.evaluate_seconds = evaluate_started.elapsed().as_secs_f64();
        attempt.outcome = Outcome::Value(Atom::Zero);
        return Ok(attempt);
    }
    let vakint = site.vakint;
    attempt_evaluate(pending, true, |record, settings, prefactor| {
        // the record was validated once, by the writer or the reader
        // (`ValidatedRecord`): the entry does not validate it again
        evaluate_validated_closure(
            vakint,
            settings,
            std::slice::from_ref(record),
            std::slice::from_ref(prefactor),
        )
        .map(|value| value.records.into_iter().next())
    })
}

/// The evaluation half of [`attempt`]: `evaluate(record, settings at the
/// record's depth, prefactor)` (owned by vakint for the census) gives the
/// record's value (`None`: an empty value), then the renames are undone and,
/// with `finish`, the value reassembled (`finish_tensor`; the linear IR form
/// reassembles each structure before its coefficient instead).
/// Terminal sink (lane-sink cp, IR hard parts): the built record of
/// `pending` is CAPTURED by `capture` (the record, the site's settings at its
/// depth, the prefactor, the flavour and index renames, the depth) instead of
/// being evaluated. `capture` returns `false` when nothing was captured (the
/// caller then evaluates `pending` immediately; the IR capture never does
/// since lane-stages/cr). On `true` the attempt's value is 0 (the
/// captured part is the bucket's). A refusal of the capture fails the diagram.
pub(super) fn attempt_capture(
    pending: &Pending,
    capture: impl FnOnce(
        &vakint::p_integral::factorized::FactorizedNumerator,
        &VakintSettings,
        &Atom,
        &[(Symbol, Symbol)],
        &[(Atom, Atom)],
        usize,
    ) -> Result<bool>,
) -> Result<Option<Attempt>> {
    let counted = vakint::timing::Snapshot::now();
    let evaluate_started = Instant::now();
    let captured = capture(
        &pending.built.record,
        &pending.settings,
        &pending.prefactor,
        &pending.built.flavour,
        &pending.built.index_renames,
        pending.depth,
    )?;
    if !captured {
        return Ok(None);
    }
    let mut attempt = pending.attempt.clone();
    attempt.delta = Some(counted.elapsed());
    attempt.evaluate_seconds = evaluate_started.elapsed().as_secs_f64();
    attempt.outcome = Outcome::Value(Atom::Zero);
    Ok(Some(attempt))
}

pub(super) fn attempt_evaluate(
    pending: Pending,
    finish: bool,
    evaluate: impl FnOnce(
        &ValidatedRecord,
        &VakintSettings,
        &Atom,
    ) -> std::result::Result<Option<ClosureRecordValue>, FactorizedError>,
) -> Result<Attempt> {
    let Pending {
        mut attempt,
        built,
        settings,
        prefactor,
        started,
        depth,
        today,
    } = pending;
    let kind = attempt.kind;
    let id = attempt.id;
    let build_seconds = attempt.build_seconds;
    let loops = attempt.loops;
    let counted = vakint::timing::Snapshot::now();
    let evaluate_started = Instant::now();
    let result = idenso::strict::owned_by_vakint(|| evaluate(&built.record, &settings, &prefactor));
    let delta = counted.elapsed();
    let evaluate_seconds = evaluate_started.elapsed().as_secs_f64();
    attempt.evaluate_seconds = evaluate_seconds;
    attempt.delta = Some(delta);
    let value = match result {
        Ok(value) => value,
        Err(error) => {
            let text = error.to_string();
            if is_budget_text(&text) {
                // an exhausted scoped resource budget inside vakint (only
                // under GAMMALOOP_IR_HARD_CHILD_GUARD=1's budget): not a
                // refusal of the record; a plain error carrying the budget
                // phrase, which the guard declines as `budget` (the record
                // then is `declined:ir_hard_guard:budget`) and which fails
                // the diagram anywhere else
                return Err(eyre!(
                    "resource budget exhausted in the uncontracted record kind={} graph={} id={id}: {text}",
                    kind.as_str(),
                    attempt.graph
                ));
            }
            if is_unknown_master_text(&text) {
                tally_unknown_masters(kind);
                eprintln!(
                    "UNCONTRACTED kind={} graph={} id={id} outcome=error:unknown_masters detail=\"{}\"",
                    kind.as_str(),
                    attempt.graph,
                    escape(&text)
                );
                return Err(unknown_masters_failure(kind, &attempt.graph, id, &text));
            }
            attempt.outcome = Outcome::refused(Decline::vakint(&error));
            return Ok(attempt);
        }
    };
    let Some(record) = value else {
        attempt.outcome = Outcome::refused(Decline::new("vakint:Empty", "no record value"));
        return Ok(attempt);
    };
    let finish_started = Instant::now();
    // lane nocontract census: the shape of vakint's value before the
    // reassembly (scalar, open ports, or with backend dummy indices that the
    // reassembly would contract)
    super::strict::route(&format!("record_value:{}", record_value_shape(&record.value)));
    let mut value_back = record.value.clone();
    for (original, placeholder) in &built.flavour {
        value_back = value_back.replace(Atom::var(*placeholder)).with(Atom::var(*original));
    }
    for (original, renamed) in &built.index_renames {
        value_back = value_back.replace(renamed.clone()).with(original.clone());
    }
    let finished = if !finish {
        Ok(value_back)
    } else {
        RStarIntegrand::finish_tensor(value_back, id)
    };
    let finished = match finished {
        Ok(finished) => finished,
        Err(error) => {
            attempt.outcome = Outcome::refused(Decline::new("finish_tensor", format!("{error:#}")));
            return Ok(attempt);
        }
    };
    let finish_seconds = finish_started.elapsed().as_secs_f64();
    attempt.finish_seconds = finish_seconds;
    let wall_seconds = started.elapsed().as_secs_f64();
    attempt.fields = timing_fields(
        depth,
        &today,
        &built,
        &record,
        &delta,
        build_seconds,
        finish_seconds,
        wall_seconds,
    );
    if vakint::timing::record_log_enabled() {
        eprintln!(
            "{}",
            vakint::timing::record_line(
                kind.as_str(),
                &built.record.label,
                loops,
                Some(i64::try_from(depth)?),
                Some(record.patterns),
                &delta,
                evaluate_seconds,
                built.text.len(),
            )
        );
    }
    attempt.outcome = Outcome::Value(finished);
    Ok(attempt)
}

/// The frame shape of a record at `site` ([`Attempt::shape`]): `K3` for an
/// IR hard term, `K1` for a remainder of an evaluation root (no root
/// boundary), `K2` for a remainder of a proper UV child.
fn shape_of(site: &Site<'_>) -> &'static str {
    if site.ir_hard.is_some() {
        "K3"
    } else if site.plan.root_boundary.is_none() {
        "K1"
    } else {
        "K2"
    }
}

/// The closure of the record's label and log line, from the actual closure:
/// a closed child's kind; the root's `metric` when its closure is one metric
/// `g(a, b)`, else `closed`; `none` without a closure.
fn closure_name(site: &Site<'_>, kind: Kind) -> &'static str {
    let metric = |closure: &Atom| {
        matches!(closure.as_view(), AtomView::Fun(f)
            if f.get_nargs() == 2 && f.get_symbol().get_name().ends_with("::g"))
    };
    if matches!(kind, Kind::IrHard | Kind::Quotient) && site.ir_hard.is_some() {
        return match site.ir_hard.and_then(|ir_hard| ir_hard.closure) {
            Some(boundary) => match boundary.kind {
                super::expression::DiracKind::SelfEnergy => "ir_dirac_slash",
                super::expression::DiracKind::Vertex => "ir_dirac_vertex",
            },
            None => "none",
        };
    }
    match (kind, site.closure_data, site.root_closure) {
        (Kind::Child | Kind::Quotient, Some(data), _) => data.kind.as_str(),
        (_, _, Some(closure)) if metric(closure) => "metric",
        (_, _, Some(_)) => "closed",
        _ => "none",
    }
}

#[allow(clippy::too_many_arguments)]
fn timing_fields(
    depth: usize,
    today: &str,
    built: &Built,
    record: &ClosureRecordValue,
    delta: &vakint::timing::Delta,
    build_seconds: f64,
    finish_seconds: f64,
    wall_seconds: f64,
) -> String {
    let rss = vakint::timing::Stage::ALL
        .iter()
        .filter_map(|stage| delta.stage(*stage).peak_rss_bytes)
        .max()
        .map_or_else(
            || "-".to_owned(),
            |bytes| format!("{:.2}", bytes as f64 / (1u64 << 30) as f64),
        );
    format!(
        " depth={} degree={} externals={} insertions={} conserved={} today={} patterns={} blocks={} key_plans={} lowered_entries={} build_s={build_seconds:.3} finish_s={finish_seconds:.3}{}{} wall_s={wall_seconds:.3} rss_gib={rss} record_bytes={}",
        depth,
        built.degree,
        built.externals,
        built.insertions,
        built.conserved,
        today,
        record.patterns,
        record.blocks,
        record.key_plans,
        record.lowered_entries,
        delta.fields(),
        delta.stage_fields(),
        built.text.len()
    )
}

/// A log detail: quotes and line breaks escaped, at most 200 characters.
fn escape(text: &str) -> String {
    let escaped = text
        .replace('\\', "\\\\")
        .replace('"', "\\\"")
        .replace('\n', "\\n")
        .replace('\t', " ");
    match escaped.char_indices().nth(200) {
        Some((cut, _)) => format!("{}...", &escaped[..cut]),
        None => escaped,
    }
}

// ---------------------------------------------------------------------------
// Check mode
// ---------------------------------------------------------------------------

/// The comparison of today's value with ours (check mode).
#[derive(Clone, Debug)]
pub(super) struct Check {
    /// Structurally equal.
    pub identical: bool,
    /// The parts through ε^order agree (expanded difference, `together`,
    /// the tensor canonical form): the criterion, since only those reach a
    /// consumer (the poles for K1 / K2).
    pub equal: bool,
    /// The whole values agree (informational: ε^0 pieces are incomplete).
    pub full: bool,
    /// The lowest Laurent order at which the values differ (U7-PLAN
    /// requirement 15, the built-in depth check): recorded for every
    /// `identical=false` comparison; at or below the compared order it fails
    /// the check.
    pub first_difference: FirstDifference,
    pub contracted: Atom,
    pub contracted_seconds: f64,
    pub uncontracted_seconds: f64,
    /// Why the comparison itself failed, if it did.
    pub error: Option<String>,
}

/// The lowest Laurent order at which today's value and ours differ.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FirstDifference {
    /// The values agree in full (or are identical).
    None,
    /// The lowest order `ε^k` whose parts through it differ.
    At(i64),
    /// They differ only above `ε^k`, the last order scanned.
    Above(i64),
}

impl FirstDifference {
    /// The `first_difference=` value of the check line: `none`, `eps^k` or
    /// `above:eps^k`.
    pub(crate) fn as_text(self) -> String {
        match self {
            Self::None => "none".to_owned(),
            Self::At(order) => format!("eps^{order}"),
            Self::Above(order) => format!("above:eps^{order}"),
        }
    }
}

/// The orders scanned above the compared one for the first difference of two
/// values that agree through it (a record's value carries at most a few more).
const FIRST_DIFFERENCE_SCAN: i64 = 8;

/// The Laurent part through ε^order (the pole part, as `Evaluation::poles`,
/// for `order = -1`).
pub(super) fn through(value: &Atom, epsilon: Symbol, order: i64) -> Result<Atom> {
    Ok(value.series(epsilon, 0, order)?.to_atom().expand())
}

/// The lowest order at which `today` and `ours` (not equal in full) differ:
/// above `order` when they agree through it (`equal`), else from the lowest
/// order of their expanded difference (below which every part agrees term by
/// term), each order by [`through`] and [`agree`].
fn first_difference(
    today: &Atom,
    ours: &Atom,
    epsilon: Symbol,
    order: i64,
    equal: bool,
) -> Result<FirstDifference> {
    let start = if equal {
        order + 1
    } else {
        let difference = (today - ours).expand();
        let series = difference.series(
            epsilon,
            0,
            symbolica::poly::series::SeriesDepth::relative(1),
        )?;
        if series.is_zero() {
            order + 1
        } else {
            let exponent = series.get_trailing_exponent();
            exponent
                .is_integer()
                .then(|| exponent.numerator().to_i64())
                .flatten()
                .map_or(order - FIRST_DIFFERENCE_SCAN, |trailing| {
                    trailing.min(order + 1)
                })
        }
    };
    let end = order + FIRST_DIFFERENCE_SCAN;
    for k in start..=end {
        if !agree(&through(today, epsilon, k)?, &through(ours, epsilon, k)?)? {
            return Ok(FirstDifference::At(k));
        }
    }
    Ok(FirstDifference::Above(end))
}

/// Whether two values agree after expansion, `together` and the tensor
/// canonical form ([`super::insertions::insertion_coefficients_agree`]).
pub(super) fn agree(a: &Atom, b: &Atom) -> Result<bool> {
    if a == b {
        return Ok(true);
    }
    Ok(super::insertions::insertion_coefficients_agree(a, b)?.1)
}

/// Compare today's value `today` with ours `ours` (both after
/// `finish_tensor` under the same id) through ε^order: the poles (`-1`) for
/// K1 / K2, whose consumers take only those; K3 through `ε^(extra - 1)`,
/// the orders its product with the quotient counterterms reaches
/// ([`Attempt::order`]).
pub(super) fn compare(
    today: &Atom,
    ours: &Atom,
    epsilon: Symbol,
    order: i64,
    contracted_seconds: f64,
    uncontracted_seconds: f64,
) -> Check {
    let identical = today == ours;
    let mut error = None;
    let equal = identical
        || match through(today, epsilon, order)
            .and_then(|a| through(ours, epsilon, order).map(|b| (a, b)))
        {
            Ok((a, b)) => agree(&a, &b).unwrap_or_else(|e| {
                error = Some(format!("{e:#}"));
                false
            }),
            Err(e) => {
                error = Some(format!("{e:#}"));
                false
            }
        };
    let full = identical || agree(today, ours).unwrap_or(false);
    // requirement 15: the order of the first difference of every
    // identical=false comparison; at or below `order` the check fails
    let first = if full {
        FirstDifference::None
    } else {
        first_difference(today, ours, epsilon, order, equal).unwrap_or_else(|e| {
            error.get_or_insert_with(|| format!("first difference: {e:#}"));
            FirstDifference::Above(order)
        })
    };
    let equal = equal && !matches!(first, FirstDifference::At(k) if k <= order);
    Check {
        identical,
        equal,
        full,
        first_difference: first,
        contracted: today.clone(),
        contracted_seconds,
        uncontracted_seconds,
        error,
    }
}

/// A failure that fails the diagram by design (a CHECK mismatch, a refusal
/// that is not designed): a typed error, so that, like the IRH-DEPTH alarm
/// ([`super::depth::is_alarm`]), no closed-path guard
/// (`GAMMALOOP_IR_HARD_CHILD_GUARD=1`), vanished-row valuation or
/// counterterm cache turns it into a decline (review IRH-DEPTH, control: a
/// K3 CHECK mismatch in a guarded child attempt was declined). Same text as
/// before.
#[derive(Debug)]
pub(super) struct Failure(String);

impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for Failure {}

pub(super) fn failure(message: String) -> eyre::Report {
    eyre::Report::new(Failure(message))
}

/// The error of a failed check (`equal=false`): it fails the diagram.
pub(super) fn check_failure(attempt: &Attempt, check: &Check, epsilon: Symbol) -> eyre::Report {
    let ours = attempt.value().unwrap_or_default();
    let show = |value: &Atom| {
        through(value, epsilon, attempt.order)
            .map(|p| p.to_canonical_string())
            .unwrap_or_else(|e| format!("error:{e:#}"))
    };
    failure(format!(
        "UNCONTRACTED_CHECK: kind={} graph={} id={}: the uncontracted value differs from the contracted one through eps^{} (depth {}, first difference {}){}\ncontracted: {}\nuncontracted: {}",
        attempt.kind.as_str(),
        attempt.graph,
        attempt.id,
        attempt.order,
        attempt.depth,
        check.first_difference.as_text(),
        check
            .error
            .as_ref()
            .map(|e| format!(" (comparison error: {e})"))
            .unwrap_or_default(),
        show(&check.contracted),
        show(&ours)
    ))
}

/// The error of an attempt whose refusal is not designed
/// ([`Outcome::Error`]): it fails the diagram, in check mode and in mode on
/// (R2-I1).
pub(super) fn error_failure(attempt: &Attempt, mode: Mode) -> eyre::Report {
    let (code, detail) = match &attempt.outcome {
        Outcome::Error(decline) => (decline.code.as_str(), decline.detail.as_str()),
        _ => ("none", ""),
    };
    failure(format!(
        "UNCONTRACTED kind={} graph={} id={} mode={}: outcome=error:{code}: the record is refused for a reason that is not a designed refusal (a bug of the emitter or of vakint's entry): {detail}",
        attempt.kind.as_str(),
        attempt.graph,
        attempt.id,
        mode.as_str()
    ))
}

// ---------------------------------------------------------------------------
// GAMMALOOP_UNCONTRACTED_STRICT (a no-op) and the per-diagram lines
// ---------------------------------------------------------------------------

/// The environment variable of the former strict switch: strict is the only
/// behaviour of on and check (helper VH round 2 R2-I1); `1` is accepted as a
/// no-op and `0` is refused when the switch initialises
/// ([`super::uncontracted_ledger::parse_strict`]).
pub(crate) const STRICT_VARIABLE: &str = "GAMMALOOP_UNCONTRACTED_STRICT";

/// Tests: run `f` "strict" (the only behaviour; `strict = false` no longer
/// exists, R2-I1).
#[cfg(test)]
pub(crate) fn with_strict<T>(strict: bool, f: impl FnOnce() -> T) -> T {
    assert!(
        strict,
        "the non-strict mode is removed (R2-I1): an error outcome always fails the diagram"
    );
    f()
}

/// vakint's unknown-master refusal of an attempt of `kind`, counted in its
/// diagram's lines.
pub(super) fn tally_unknown_masters(kind: Kind) {
    super::uncontracted_ledger::record_unknown_masters(kind);
}

/// Tests: the `UNCONTRACTED_SUMMARY` lines printed on this thread since the
/// last call (one per diagram ledger, [`super::uncontracted_ledger`]).
#[cfg(test)]
pub(crate) fn take_summaries() -> Vec<String> {
    super::uncontracted_ledger::take_summaries()
}

/// The log lines, the dump and the test capture of one attempt (and its
/// check in check mode).
pub(super) fn report(attempt: &Attempt, check: Option<&Check>) {
    // the occurrence key (U7a delta, the timing note) and the record digest
    let key = super::uncontracted_ledger::occurrence_fields(attempt.text.as_deref());
    let head = format!(
        "UNCONTRACTED kind={} graph={} id={} outcome={} closure={} loops={}",
        attempt.kind.as_str(),
        attempt.graph,
        attempt.id,
        attempt.outcome_name(),
        attempt.closure,
        attempt.loops
    );
    match &attempt.outcome {
        Outcome::Value(_) => eprintln!("{head}{}{key}", attempt.fields),
        Outcome::Zero => eprintln!("{head}{key}"),
        Outcome::Declined(decline) | Outcome::Error(decline) => {
            eprintln!(
                "{head} build_s={:.3} evaluate_s={:.3} detail=\"{}\"{key}",
                attempt.build_seconds,
                attempt.evaluate_seconds,
                escape(&decline.detail)
            )
        }
    }
    super::uncontracted_ledger::record(attempt, check, switch().mode);
    if let Some(check) = check {
        eprintln!(
            "UNCONTRACTED_CHECK kind={} graph={} id={} identical={} equal={} full={} contracted_s={:.3} uncontracted_s={:.3} depth={} valid_through=eps^{} first_difference={}{key}",
            attempt.kind.as_str(),
            attempt.graph,
            attempt.id,
            check.identical,
            check.equal,
            check.full,
            check.contracted_seconds,
            check.uncontracted_seconds,
            attempt.depth,
            attempt.order,
            check.first_difference.as_text()
        );
    }
    dump(attempt, check);
    #[cfg(test)]
    capture(attempt, check);
}

// ---------------------------------------------------------------------------
// GAMMALOOP_UNCONTRACTED_DUMP
// ---------------------------------------------------------------------------

fn dump_directory() -> Option<&'static str> {
    static DIRECTORY: LazyLock<Option<String>> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_UNCONTRACTED_DUMP")
            .ok()
            .filter(|value| !value.is_empty())
    });
    DIRECTORY.as_deref()
}

static SEQUENCE: AtomicUsize = AtomicUsize::new(0);

/// The `u7a-value.v0` text of an attempt.
pub(super) fn value_text(attempt: &Attempt, check: Option<&Check>) -> String {
    let mut lines = vec![
        "schema\tu7a-value.v0".to_owned(),
        format!("kind\t{}", attempt.kind.as_str()),
        format!("graph\t{}", attempt.graph),
        format!("id\t{}", attempt.id),
        format!("depth\t{}", attempt.depth),
        format!("outcome\t{}", attempt.outcome_name()),
        format!("valid_through\teps^{}", attempt.order),
    ];
    if let Some(check) = check {
        lines.push(format!("value\t{}", check.contracted.to_canonical_string()));
        lines.push(format!(
            "contracted\t{}",
            check.contracted.to_canonical_string()
        ));
    } else if let Some(value) = attempt.value() {
        lines.push(format!("value\t{}", value.to_canonical_string()));
    }
    if let Some(value) = attempt.value() {
        lines.push(format!("uncontracted\t{}", value.to_canonical_string()));
    }
    if let Some(check) = check {
        lines.push(format!("identical\t{}", check.identical));
        lines.push(format!("equal\t{}", check.equal));
        lines.push(format!(
            "first_difference\t{}",
            check.first_difference.as_text()
        ));
    }
    if let Outcome::Declined(decline) | Outcome::Error(decline) = &attempt.outcome {
        lines.push(format!("detail\t{}", escape(&decline.detail)));
    }
    lines.push("end".to_owned());
    lines.join("\n") + "\n"
}

/// `GAMMALOOP_UNCONTRACTED_DUMP_MAX=<records>` (default 20000): at most that
/// many attempts are dumped per process, and at most 1 GiB of record text in
/// all (a five-loop record is MBs); the first refused dump prints one
/// `UNCONTRACTED_DUMP cap reached` line (U7a review M5).
fn dump_cap() -> usize {
    static CAP: LazyLock<usize> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_UNCONTRACTED_DUMP_MAX")
            .ok()
            .map(|value| {
                value.trim().parse::<usize>().unwrap_or_else(|_| {
                    panic!("GAMMALOOP_UNCONTRACTED_DUMP_MAX must be a count, not `{value}`")
                })
            })
            .unwrap_or(20_000)
    });
    *CAP
}

const DUMP_MAX_BYTES: usize = 1 << 30;

static DUMPED_BYTES: AtomicUsize = AtomicUsize::new(0);

fn dump(attempt: &Attempt, check: Option<&Check>) {
    let Some(directory) = dump_directory() else {
        return;
    };
    let n = SEQUENCE.fetch_add(1, Ordering::Relaxed);
    let bytes = attempt.text.as_ref().map_or(0, String::len);
    if n >= dump_cap() || DUMPED_BYTES.fetch_add(bytes, Ordering::Relaxed) + bytes > DUMP_MAX_BYTES
    {
        static WARNED: std::sync::Once = std::sync::Once::new();
        WARNED.call_once(|| {
            eprintln!(
                "UNCONTRACTED_DUMP cap reached (records={} max={} max_bytes={DUMP_MAX_BYTES}): later attempts are not dumped",
                n,
                dump_cap()
            )
        });
        return;
    }
    let folder = format!("{directory}/{}", attempt.kind.as_str());
    let _ = std::fs::create_dir_all(&folder);
    let name: String = attempt
        .graph
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    let stem = format!(
        "{folder}/{name}-id{}-{}-{n:06}",
        attempt.id,
        std::process::id()
    );
    if let Some(text) = &attempt.text {
        let _ = std::fs::write(format!("{stem}.record.txt"), text);
    }
    let _ = std::fs::write(format!("{stem}.value.txt"), value_text(attempt, check));
}

/// Tests: one reported attempt.
#[cfg(test)]
#[derive(Clone, Debug)]
pub(crate) struct Captured {
    pub kind: Kind,
    pub graph: String,
    pub id: usize,
    pub outcome: String,
    pub text: Option<String>,
    pub value: Option<Atom>,
    pub contracted: Option<Atom>,
    pub identical: Option<bool>,
    pub equal: Option<bool>,
    pub first_difference: Option<FirstDifference>,
    pub conserved: usize,
    /// The remainder loops, the depth and the order through which the value
    /// is complete.
    pub loops: usize,
    pub depth: usize,
    pub order: i64,
    /// A refusal's detail (declined or error; U7c tests name a decline's case).
    pub detail: Option<String>,
}

#[cfg(test)]
thread_local! {
    static CAPTURE: RefCell<Option<Vec<Captured>>> = const { RefCell::new(None) };
}

#[cfg(test)]
fn capture(attempt: &Attempt, check: Option<&Check>) {
    CAPTURE.with(|slot| {
        if let Some(list) = slot.borrow_mut().as_mut() {
            list.push(Captured {
                kind: attempt.kind,
                graph: attempt.graph.clone(),
                id: attempt.id,
                outcome: attempt.outcome_name(),
                text: attempt.text.clone(),
                value: attempt.value(),
                contracted: check.map(|check| check.contracted.clone()),
                identical: check.map(|check| check.identical),
                equal: check.map(|check| check.equal),
                first_difference: check.map(|check| check.first_difference),
                conserved: attempt.conserved,
                loops: attempt.loops,
                depth: attempt.depth,
                order: attempt.order,
                detail: match &attempt.outcome {
                    Outcome::Declined(decline) | Outcome::Error(decline) => {
                        Some(decline.detail.clone())
                    }
                    _ => None,
                },
            });
        }
    });
}

/// Tests: run `f` and return every attempt reported on this thread inside it.
#[cfg(test)]
pub(crate) fn with_capture<T>(f: impl FnOnce() -> T) -> (T, Vec<Captured>) {
    let previous = CAPTURE.with(|slot| slot.replace(Some(Vec::new())));
    let out = f();
    let captured = CAPTURE
        .with(|slot| slot.replace(previous))
        .unwrap_or_default();
    (out, captured)
}

/// Tests: one record written by a writer of ours ([`read_back`]): the record
/// built, its text, the reader change and the record vakint evaluates.
#[cfg(test)]
#[derive(Clone, Debug)]
pub(crate) struct ReadBack {
    pub kind: Kind,
    pub graph: String,
    pub id: usize,
    pub mode: Mode,
    pub change: Option<vakint::p_integral::factorized::ReaderChange>,
    pub built: FactorizedNumerator,
    pub text: String,
    pub evaluated: FactorizedNumerator,
}

#[cfg(test)]
thread_local! {
    static READ_BACKS: RefCell<Option<Vec<ReadBack>>> = const { RefCell::new(None) };
}

#[cfg(test)]
fn capture_read_back(read: ReadBack) {
    READ_BACKS.with(|slot| {
        if let Some(list) = slot.borrow_mut().as_mut() {
            list.push(read);
        }
    });
}

/// Tests: run `f` and return every record [`read_back`] saw on this thread
/// inside it.
#[cfg(test)]
pub(crate) fn with_read_backs<T>(f: impl FnOnce() -> T) -> (T, Vec<ReadBack>) {
    let previous = READ_BACKS.with(|slot| slot.replace(Some(Vec::new())));
    let out = f();
    let reads = READ_BACKS
        .with(|slot| slot.replace(previous))
        .unwrap_or_default();
    (out, reads)
}

/// Tests: the records of an ON run and a CHECK run of the same input. Every
/// record built is written as before, and a fixed point of the reader reads
/// back EQUAL: `from_text(to_text(built)) == built` (`PartialEq`), its text
/// the writer's fixed point; the ON run evaluates exactly the record the
/// CHECK run reads back, record by record (the same key and order: kind,
/// graph, id), from the same built record and text; the ON run's fixed points
/// skip the reader (the record evaluated is the one built), every other
/// record is read back in both runs. Returns the reader changes of the check
/// run by name (`none` for a fixed point).
#[cfg(test)]
pub(crate) fn assert_on_evaluates_what_check_reads(
    what: &str,
    on: &[ReadBack],
    check: &[ReadBack],
) -> Result<BTreeMap<String, usize>> {
    use eyre::ensure;
    for read in on.iter().chain(check) {
        let key = format!(
            "{what}: {} {} id {} ({})",
            read.kind.as_str(),
            read.graph,
            read.id,
            read.mode.as_str()
        );
        ensure!(
            read.built.to_text().map_err(|e| eyre!("{key}: {e}"))? == read.text,
            "{key}: the text is not the built record's"
        );
        let back = FactorizedNumerator::from_text(&read.text).map_err(|e| eyre!("{key}: {e}"))?;
        if read.change.is_none() {
            ensure!(
                back == read.built,
                "{key}: a fixed point reads back to another record\n{:#?}\n{back:#?}",
                read.built
            );
            ensure!(
                back.to_text().map_err(|e| eyre!("{key}: {e}"))? == read.text,
                "{key}: the text of a fixed point is not the writer's fixed point"
            );
        }
        let expected = if read.mode == Mode::On && read.change.is_none() {
            &read.built
        } else {
            &back
        };
        ensure!(
            read.evaluated == *expected,
            "{key}: the record evaluated is not {}",
            if read.mode == Mode::On && read.change.is_none() {
                "the record built"
            } else {
                "the record read back"
            }
        );
    }
    ensure!(
        on.len() == check.len(),
        "{what}: {} records on, {} in check",
        on.len(),
        check.len()
    );
    let mut changes = BTreeMap::<String, usize>::new();
    for (on, check) in on.iter().zip(check) {
        ensure!(
            (on.kind, &on.graph, on.id) == (check.kind, &check.graph, check.id),
            "{what}: the runs build other records: on {} {} id {}, check {} {} id {}",
            on.kind.as_str(),
            on.graph,
            on.id,
            check.kind.as_str(),
            check.graph,
            check.id
        );
        ensure!(
            on.built == check.built && on.text == check.text && on.change == check.change,
            "{what}: {} {} id {}: the record built differs between on and check",
            on.kind.as_str(),
            on.graph,
            on.id
        );
        ensure!(
            on.evaluated == check.evaluated,
            "{what}: {} {} id {}: on evaluates another record than the one check reads back",
            on.kind.as_str(),
            on.graph,
            on.id
        );
        *changes
            .entry(
                check
                    .change
                    .map_or("none", |change| change.as_str())
                    .to_owned(),
            )
            .or_default() += 1;
    }
    Ok(changes)
}

/// Why the K3 hook builds no record for a remainder term of an IR hard part
/// whose kind is enabled (today's path takes it, no line is printed): a
/// zero-loop term (Δ(γ) inserted, no vakint call today, OQ-25) or a
/// correction of order `ω = 0` (K8, out of scope).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum NoRecord {
    ZeroLoops,
    OrderZero,
}

#[cfg(test)]
thread_local! {
    static NO_RECORDS: RefCell<Vec<(String, NoRecord)>> = const { RefCell::new(Vec::new()) };
}

/// The K3 hook gives no record for a term of `graph` (tests: noted on this
/// thread; nothing otherwise).
pub(super) fn no_record(graph: &str, why: NoRecord) {
    #[cfg(test)]
    NO_RECORDS.with(|list| list.borrow_mut().push((graph.to_owned(), why)));
    #[cfg(not(test))]
    let _ = (graph, why);
}

/// Tests: the terms the K3 hook gave no record on this thread since the last
/// call.
#[cfg(test)]
pub(crate) fn take_no_records() -> Vec<(String, NoRecord)> {
    NO_RECORDS.with(|list| std::mem::take(&mut *list.borrow_mut()))
}

/// Tests: a change of one record's emitted edges and of the Δ at one of its
/// `ct:` nodes, applied by [`build`] before the Δ momentum-conservation step
/// (the contracted source and today's path untouched): `(kind, node, Δ,
/// edges)`. E.g. a signed mutation of an emitted loop momentum, or a zero by
/// momentum conservation added to a Δ (Astra U7a finding 2).
#[cfg(test)]
pub(crate) type InsertionHook = std::rc::Rc<dyn Fn(Kind, usize, &mut Atom, &mut [FactorizedEdge])>;

#[cfg(test)]
thread_local! {
    static INSERTION_HOOK: RefCell<Option<InsertionHook>> = const { RefCell::new(None) };
}

/// Tests: run `f` with `hook` applied to every insertion of every record
/// built on this thread (restored on unwinding too).
#[cfg(test)]
pub(crate) fn with_insertion_hook<T>(hook: InsertionHook, f: impl FnOnce() -> T) -> T {
    struct Restore(Option<InsertionHook>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0.take();
            INSERTION_HOOK.with(|slot| *slot.borrow_mut() = previous);
        }
    }
    let _restore = Restore(INSERTION_HOOK.with(|slot| slot.borrow_mut().replace(hook)));
    f()
}

#[cfg(test)]
fn insertion_hook(kind: Kind, node: usize, delta: &mut Atom, edges: &mut [FactorizedEdge]) {
    let hook = INSERTION_HOOK.with(|slot| slot.borrow().clone());
    if let Some(hook) = hook {
        hook(kind, node, delta, edges);
    }
}

// ---------------------------------------------------------------------------
// The record (K1)
// ---------------------------------------------------------------------------

/// A record built and written by vakint's writer (`text`), and the record
/// vakint evaluates: what vakint's frozen reader returns for `text`
/// ([`read_back`]).
pub(super) struct Built {
    pub record: ValidatedRecord,
    pub text: String,
    pub degree: u32,
    pub externals: usize,
    pub insertions: usize,
    /// Insertions rewritten by the momentum-conservation step.
    pub conserved: usize,
    /// Flavour symbols renamed in the record `(original, placeholder)`, renamed
    /// back in the value (skeleton mode).
    pub flavour: Vec<(Symbol, Symbol)>,
    /// Open-port index names renamed in the record `(original, renamed)`,
    /// renamed back in the value.
    pub index_renames: Vec<(Atom, Atom)>,
}

/// One edge of the diagram, for the line kinds and the closed cycles.
struct EdgeInfo {
    line: LineKind,
    particle: String,
    source: Option<usize>,
    target: Option<usize>,
}

fn particle_line(model: &Model, particle: Option<crate::model::ParticleId>) -> (String, LineKind) {
    let Some(particle) = particle else {
        return ("none".into(), LineKind::Scalar);
    };
    let particle = particle.resolve(model);
    let line = if particle.is_ghost() {
        LineKind::Ghost
    } else if particle.spin == 2 {
        LineKind::Fermion
    } else if particle.spin == 3 {
        LineKind::Vector
    } else {
        LineKind::Scalar
    };
    (particle.name.clone(), line)
}

/// Every edge of the graph: line kind, particle and end vertices (`None` on
/// an external side).
fn edge_table(graph: &Graph, model: &Model) -> BTreeMap<usize, EdgeInfo> {
    let mut table = BTreeMap::new();
    for (pair, edge, data) in graph.iter_edges() {
        let (source, target) = match pair {
            HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => (
                Some(usize::from(graph.node_id(source))),
                Some(usize::from(graph.node_id(sink))),
            ),
            HedgePair::Unpaired { hedge, flow } => {
                let node = Some(usize::from(graph.node_id(hedge)));
                match flow {
                    Flow::Sink => (None, node),
                    Flow::Source => (node, None),
                }
            }
        };
        let (particle, line) = particle_line(model, data.data.particle());
        table.insert(
            usize::from(edge),
            EdgeInfo {
                line,
                particle,
                source,
                target,
            },
        );
    }
    table
}

/// The closed `kind` cycles of `edges` (k2-child-ins mkfixture rule): a
/// component of the `kind` edges of `edges` is closed when every vertex has
/// exactly two `kind` half-edges in it and no other `kind` edge of the graph
/// (an external one included) touches it.
fn closed_cycles(
    table: &BTreeMap<usize, EdgeInfo>,
    edges: &BTreeSet<usize>,
    kind: LineKind,
) -> u32 {
    fn find(parent: &mut BTreeMap<usize, usize>, x: usize) -> usize {
        let mut x = x;
        while let Some(&p) = parent.get(&x) {
            if p == x {
                break;
            }
            x = p;
        }
        parent.entry(x).or_insert(x);
        x
    }
    let mut degree = BTreeMap::<usize, u32>::new();
    let mut parent = BTreeMap::<usize, usize>::new();
    for edge in edges {
        let Some(info) = table.get(edge) else {
            continue;
        };
        if info.line != kind {
            continue;
        }
        let (Some(a), Some(b)) = (info.source, info.target) else {
            continue;
        };
        *degree.entry(a).or_default() += 1;
        *degree.entry(b).or_default() += 1;
        let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
        parent.insert(ra, rb);
    }
    let mut outside = BTreeSet::new();
    for (edge, info) in table {
        if info.line == kind && !edges.contains(edge) {
            outside.extend(info.source);
            outside.extend(info.target);
        }
    }
    let mut components = BTreeMap::<usize, Vec<usize>>::new();
    for vertex in degree.keys().copied().collect::<Vec<_>>() {
        let root = find(&mut parent, vertex);
        components.entry(root).or_default().push(vertex);
    }
    components
        .values()
        .filter(|vertices| {
            vertices
                .iter()
                .all(|v| degree[v] == 2 && !outside.contains(v))
        })
        .count() as u32
}

/// The integer coefficients of a sum of bare `Q(e)` (a routed momentum).
fn q_coefficients(atom: &Atom) -> Option<BTreeMap<usize, i64>> {
    let mut out = BTreeMap::<usize, i64>::new();
    if atom.is_zero() {
        return Some(out);
    }
    let mut term = |view: AtomView<'_>| -> Option<()> {
        let (coefficient, momentum) = match view {
            AtomView::Fun(_) => (1, view),
            AtomView::Mul(product) => {
                let factors = product.iter().collect::<Vec<_>>();
                if factors.len() != 2 {
                    return None;
                }
                let (number, momentum) = if matches!(factors[0], AtomView::Num(_)) {
                    (factors[0], factors[1])
                } else {
                    (factors[1], factors[0])
                };
                (i64::try_from(number).ok()?, momentum)
            }
            _ => return None,
        };
        let AtomView::Fun(function) = momentum else {
            return None;
        };
        if function.get_symbol() != GS.emr_mom || function.get_nargs() != 1 {
            return None;
        }
        let edge = usize::try_from(function.iter().next()?).ok()?;
        *out.entry(edge).or_default() += coefficient;
        Some(())
    };
    match atom.as_view() {
        AtomView::Add(sum) => {
            for view in sum.iter() {
                term(view)?;
            }
        }
        view => term(view)?,
    }
    out.retain(|_, coefficient| *coefficient != 0);
    Some(out)
}

/// `mink(dim)`, the representation of a momentum's slot in a dot.
fn minkowski() -> Atom {
    Minkowski {}.new_rep(GS.dim).to_symbolic([])
}

/// The first absent half-edge id of the slots [`localize_projector`] creates
/// (above every graph half-edge and every paired-leg record id).
const ABSENT_HEDGE_BASE: usize = 200_000;

/// Lane nocontract: name the record's indices so that vakint's locality rules
/// hold, renaming index NAMES only (nothing is moved, multiplied out,
/// contracted or simplified; the projector, momenta included, is applied by
/// vakint after the Taylor step). A vertex slot index `vertex(v, k)` (the
/// amputated zero-momentum gluon's) that exactly one record factor (vertex or
/// edge) carries is renamed, in that factor
/// and in the projector when it has it, to a fresh absent half-edge index and
/// becomes a port: closed by the projector, or open (then the value is renamed
/// back with the returned pairs). Indices internal to the projector (the
/// p-slash's dummy) are left alone. Returns the projector, the absent
/// half-edge ids and the `(original, renamed)` index pairs.
fn localize_indices(
    projector: Option<Projector>,
    edges: &mut [FactorizedEdge],
    vertices: &mut [FactorizedVertex],
    insertions: &mut [Insertion],
) -> (Option<Projector>, BTreeSet<usize>, Vec<(Atom, Atom)>) {
    let mink = symbolica::symbol!("spenso::mink");
    let bis = symbolica::symbol!("spenso::bis");
    let collect = |atom: &Atom, out: &mut Vec<Atom>| {
        atom.as_view().visitor(&mut |view| {
            if let AtomView::Fun(f) = view
                && (f.get_symbol() == mink || f.get_symbol() == bis)
                && f.get_nargs() == 2
                && let Some(index) = f.iter().nth(1)
            {
                // only the amputated zero-momentum leg's vertex(v, k) slots
                if matches!(index, AtomView::Fun(i) if i.get_symbol() == GS.vertexaind) {
                    out.push(index.to_owned());
                }
                return false;
            }
            true
        });
    };
    let mut indices = Vec::new();
    vertices.iter().for_each(|v| collect(&v.factor, &mut indices));
    edges.iter().for_each(|e| collect(&e.factor, &mut indices));
    insertions.iter().for_each(|i| collect(&i.factor, &mut indices));
    indices.sort_by_key(|i| i.to_canonical_string());
    indices.dedup();
    let mut tensor = projector.as_ref().map(|p| p.tensor.clone());
    let mut absent = BTreeSet::new();
    let mut renames = Vec::new();
    for index in indices {
        let in_vertices = vertices
            .iter()
            .enumerate()
            .filter(|(_, v)| v.factor.as_view().contains(index.as_view()))
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        let in_edges = edges
            .iter()
            .enumerate()
            .filter(|(_, e)| e.factor.as_view().contains(index.as_view()))
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        let in_insertions = insertions
            .iter()
            .enumerate()
            .filter(|(_, x)| x.factor.as_view().contains(index.as_view()))
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        if in_vertices.len() + in_edges.len() + in_insertions.len() != 1 {
            continue;
        }
        let id = ABSENT_HEDGE_BASE + absent.len();
        absent.insert(id);
        let name = function!(GS.hedgeaind, id, 1);
        if let Some(&i) = in_vertices.first() {
            vertices[i].factor = vertices[i].factor.replace(index.clone()).with(name.clone());
        } else if let Some(&i) = in_edges.first() {
            edges[i].factor = edges[i].factor.replace(index.clone()).with(name.clone());
        } else if let Some(&i) = in_insertions.first() {
            insertions[i].factor = insertions[i].factor.replace(index.clone()).with(name.clone());
        }
        let closed = tensor.as_ref().is_some_and(|t| t.as_view().contains(index.as_view()));
        if let Some(t) = tensor.as_mut() {
            *t = t.replace(index.clone()).with(name.clone());
        }
        if !closed {
            renames.push((index, name));
        }
    }
    (
        projector.zip(tensor).map(|(p, tensor)| Projector {
            tensor,
            p2_power: p.p2_power,
        }),
        absent,
        renames,
    )
}

/// The c-split of the closed-root factor: `c = s · dot(Q(x0),Q(x0))^k`, with
/// `k` the exponent of that dot in `c`, and `s` free of momenta.
pub(super) fn split_root_factor(
    factor: &Atom,
    x0: usize,
) -> std::result::Result<(i64, Atom), Decline> {
    let p2 = function!(
        SPENSO_TAG.dot,
        function!(GS.emr_mom, x0, minkowski()),
        function!(GS.emr_mom, x0, minkowski())
    );
    let factors = match factor.as_view() {
        AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
        view => vec![view],
    };
    let mut k = 0i64;
    for view in factors {
        if view == p2.as_view() {
            k += 1;
        } else if let AtomView::Pow(power) = view {
            let (base, exponent) = power.get_base_exp();
            if base == p2.as_view() {
                k += i64::try_from(exponent).map_err(|_| {
                    Decline::new(
                        "root_normalisation_momentum",
                        format!("a non-integer power of p^2 in {factor}"),
                    )
                })?;
            }
        }
    }
    let scalars = factor * p2.pow(Atom::num(-k));
    if scalars.contains_symbol(GS.emr_mom) {
        return Err(Decline::new(
            "root_normalisation_momentum",
            format!("the closed-root factor {factor} is not a scalar times a power of p^2"),
        ));
    }
    Ok((k, scalars))
}

/// The `mink(.., hedge(h, k))` / `bis(.., hedge(h, k))` slots of `atoms`
/// whose half-edge `h` is in `hedges`, sorted by canonical string.
fn slots_of(atoms: &[&Atom], hedges: &BTreeSet<usize>) -> Vec<Atom> {
    let mink = symbolica::symbol!("spenso::mink");
    let bis = symbolica::symbol!("spenso::bis");
    let mut found = BTreeMap::new();
    for atom in atoms {
        atom.as_view().visitor(&mut |view| {
            if let AtomView::Fun(function) = view
                && (function.get_symbol() == mink || function.get_symbol() == bis)
                && function.get_nargs() == 2
                && let Some(AtomView::Fun(index)) = function.iter().nth(1)
                && index.get_symbol() == GS.hedgeaind
                && let Some(h) = index.iter().next()
                && let Ok(h) = usize::try_from(h)
                && hedges.contains(&h)
            {
                found.insert(view.to_canonical_string(), view.to_owned());
                return false;
            }
            true
        });
    }
    found.into_values().collect()
}

/// Whether `atom` contains `Q(edge, ..)`.
fn mentions_momentum(atom: &Atom, edge: usize) -> bool {
    let mut found = false;
    atom.as_view().visitor(&mut |view| {
        if let AtomView::Fun(function) = view
            && function.get_symbol() == GS.emr_mom
            && let Some(first) = function.iter().next()
            && usize::try_from(first).ok() == Some(edge)
        {
            found = true;
        }
        !found
    });
    found
}

/// The index- and momentum-free factors of one term (the converters'
/// `scalar_part`).
fn scalar_part(term: AtomView<'_>) -> Atom {
    const INDEXED: [&str; 8] = [
        "mink(", "bis(", "::Q(", "::g(", "::gamma(", "coad(", "cof(", "dind(",
    ];
    let factors = match term {
        AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
        view => vec![view],
    };
    let mut scalar = Atom::num(1);
    for factor in factors {
        let text = factor.to_canonical_string();
        if !INDEXED.iter().any(|key| text.contains(key)) {
            scalar *= factor.to_owned();
        }
    }
    scalar
}

/// Whether the canonical text of `atom` is a rational number `-?n(/d)?`.
fn is_rational(atom: &Atom) -> bool {
    let text = atom.to_canonical_string();
    let text = text.strip_prefix('-').unwrap_or(&text);
    let mut parts = text.splitn(2, '/');
    let digits = |part: Option<&str>| {
        part.is_some_and(|p| !p.is_empty() && p.bytes().all(|b| b.is_ascii_digit()))
    };
    let numerator = parts.next();
    match parts.next() {
        None => digits(numerator),
        Some(denominator) => digits(numerator) && digits(Some(denominator)),
    }
}

/// The insertion split `Δ = coefficient × factor` (port of the converters'
/// `split_insertion`): the scalar part of the first expanded term, when every
/// term's scalar part is a rational multiple of it; else `1 × Δ`.
pub(super) fn split_insertion(delta: &Atom) -> (Atom, Atom) {
    let expanded = delta.expand();
    if expanded.is_zero() {
        return (Atom::num(1), delta.clone());
    }
    let terms = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
        view => vec![view],
    };
    let coefficient = scalar_part(terms[0]);
    let mut factor = Atom::Zero;
    for term in &terms {
        let ratio = scalar_part(*term) / &coefficient;
        if !is_rational(&ratio) {
            return (Atom::num(1), delta.clone());
        }
        factor += term.to_owned() / &coefficient;
    }
    (coefficient, factor.expand())
}

/// What the Δ momentum-conservation step did at one `ct:` node
/// ([`conserve`]).
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Conservation {
    /// The Δ with the eliminated momentum rewritten, expanded.
    Rewritten(Atom),
    /// The node's record momenta do not conserve, but only in independent
    /// external components (crown legs a K2 / K3 record keeps independent,
    /// `externals=independent`): no relation holds in the record; the Δ is
    /// unchanged.
    Independent,
    /// No momentum of the node occurs in the Δ: unchanged.
    Absent,
}

/// The Δ momentum-conservation step (U7a-DESIGN section 10): at a `ct:` node
/// whose record momenta conserve, eliminate the largest edge momentum of
/// the node that occurs in `delta` through `Σ σ_e Q(e) = 0` and expand.
///
/// `conserved`: the leading momentum components (loop components first)
/// that the record must conserve at every vertex, as vakint's reader checks
/// them (`validate_closure`: every component of a record with a Taylor step
/// and conserved externals, K1; the loop components of one with independent
/// externals, K2 / K3). A nonzero residual there is a MISROUTED record (the
/// reader would refuse it as `MomentumNotConserved`): `Err`, the routing
/// error `outcome=error:routing` (Astra U7a finding 2), never the designed
/// `insertion_mass_symbol` the caller gives a Δ whose mass symbol stays. A
/// residual in independent external components only is
/// [`Conservation::Independent`].
pub(super) fn conserve(
    delta: &Atom,
    node: usize,
    edges: &[FactorizedEdge],
    conserved: usize,
) -> std::result::Result<Conservation, Decline> {
    let mut net = BTreeMap::<usize, i64>::new();
    for edge in edges {
        let mut sign = 0;
        if edge.target == Endpoint::Vertex(node) {
            sign += 1;
        }
        if edge.source == Endpoint::Vertex(node) {
            sign -= 1;
        }
        if sign != 0 {
            net.insert(edge.id, sign);
        }
    }
    let Some(length) = edges.first().map(|edge| edge.momentum.len()) else {
        return Ok(Conservation::Absent);
    };
    let mut residual = vec![0i64; length];
    for edge in edges {
        if let Some(sign) = net.get(&edge.id) {
            for (slot, c) in residual.iter_mut().zip(&edge.momentum) {
                *slot += sign * c;
            }
        }
    }
    if residual.iter().take(conserved).any(|c| *c != 0) {
        return Err(Decline::new(
            "routing",
            format!(
                "the record momenta at the ct: node {node} do not conserve: residual {residual:?} is nonzero in the first {conserved} components (loop components first), which the record must conserve (vakint's reader: MomentumNotConserved); a misrouted record, not a mass refusal"
            ),
        ));
    }
    if residual.iter().any(|c| *c != 0) {
        return Ok(Conservation::Independent);
    }
    let Some(star) = net
        .keys()
        .rev()
        .find(|edge| mentions_momentum(delta, **edge))
        .copied()
    else {
        return Ok(Conservation::Absent);
    };
    let sign = net[&star];
    let mut image = Atom::Zero;
    for (edge, s) in &net {
        if *edge != star {
            image += Atom::num(-sign * s) * function!(GS.emr_mom, *edge, W_.x___);
        }
    }
    Ok(Conservation::Rewritten(
        delta
            .replace(function!(GS.emr_mom, star, W_.x___))
            .with(image)
            .expand(),
    ))
}

/// The crown relation of a ZERO-LOOP IR hard record (lane sites2, FINDING
/// site 3 option d): `Q(star) = Σ coefficient · Q(edge)`, γ's external
/// momentum conservation at its one `ct:` node, stated in the record by
/// [`conserve_crown`].
#[derive(Clone, Debug, PartialEq)]
pub(super) struct CrownRelation {
    /// The leg whose independent component the record drops.
    pub star: usize,
    /// The other unpaired legs and their coefficients (`±1`).
    pub image: Vec<(usize, i64)>,
    /// The dropped momentum component (`loops + j`).
    pub component: usize,
}

impl CrownRelation {
    /// `delta` with `Q(star, ..)` replaced by the image, expanded: the Δ as
    /// the record routes it (vakint's routing maps `Q(star)` to the same
    /// combination). Applied before the record is written because the record
    /// format refuses a mass symbol or a non-local form in an insertion
    /// before any routing (vakint `mass_symbol_in`; GammaLoop's
    /// `insertion_nonlocal`), and the Δ's `log(M_aux²)/ε`, `log(μ_r²)/ε`
    /// terms are proportional to this conservation zero (FINDING-site3.md
    /// §5): a momentum substitution, no contraction.
    pub fn apply(&self, delta: &Atom) -> Atom {
        if !mentions_momentum(delta, self.star) {
            return delta.clone();
        }
        let mut image = Atom::Zero;
        for (edge, c) in &self.image {
            image += Atom::num(*c) * function!(GS.emr_mom, *edge, W_.x___);
        }
        delta
            .replace(function!(GS.emr_mom, self.star, W_.x___))
            .with(image)
            .expand()
    }
}

/// The TOTAL crown relation of a K2 / K3 record (lane sites2; FINDING site 3
/// option d, extended to loop records by the orchestrator 2026-11-27): the
/// crown legs are the scope's whole boundary, so `Σ_legs σ_e Q(e) = 0` (σ = +1
/// into the record) holds in the graph. Every crown leg is one independent
/// external component `±p(j)` and every one is in `scaled_edges` (scaled by
/// the same λ), so the relation is homogeneous of degree one in λ and imposing
/// it keeps every Taylor grade. The record states it: `p(j*)` (j* the largest
/// component with a nonzero net crown flow, carried by exactly one leg) is
/// replaced in every edge's momentum by the other legs' combination and the
/// component is dropped (`externals=conserved`); paired soft crowns enter and
/// leave with the same component and cancel. `None` (the record unchanged)
/// when a leg is not one unit component, the crown already conserves, or the
/// result would not conserve at every vertex in every component.
pub(super) fn conserve_crown(
    edges: &mut [FactorizedEdge],
    loops: usize,
) -> Option<CrownRelation> {
    let width = edges.first()?.momentum.len();
    let sigma = |edge: &FactorizedEdge| -> i64 {
        if matches!(edge.target, Endpoint::Vertex(_)) {
            1
        } else {
            -1
        }
    };
    let unit = |edge: &FactorizedEdge| -> Option<(usize, i64)> {
        let nonzero = edge
            .momentum
            .iter()
            .enumerate()
            .filter(|(_, c)| **c != 0)
            .collect::<Vec<_>>();
        match nonzero.as_slice() {
            [(j, c)] if c.abs() == 1 && *j >= loops => Some((*j, **c)),
            _ => None,
        }
    };
    let legs = (0..edges.len())
        .filter(|i| edges[*i].is_external())
        .collect::<Vec<_>>();
    let units = legs
        .iter()
        .map(|i| unit(&edges[*i]))
        .collect::<Option<Vec<_>>>()?;
    let mut residual = vec![0i64; width];
    for (i, (j, c)) in legs.iter().zip(&units) {
        residual[*j] += sigma(&edges[*i]) * c;
    }
    let component = (loops..width).rev().find(|j| residual[*j] != 0)?;
    let carriers = (0..legs.len())
        .filter(|k| units[*k].0 == component)
        .collect::<Vec<_>>();
    let [star] = carriers.as_slice() else {
        return None;
    };
    let star = *star;
    let (s_star, c_star) = (sigma(&edges[legs[star]]), units[star].1);
    // p(j*) = c_* Q(*) = -c_* σ_* Σ_{e ≠ *} σ_e c_e p(j_e)
    let mut coefficient = vec![0i64; width];
    for (k, (i, (j, c))) in legs.iter().zip(&units).enumerate() {
        if k != star {
            coefficient[*j] -= c_star * s_star * sigma(&edges[*i]) * c;
        }
    }
    // Q(*) = -σ_* Σ σ_e Q(e) over the unpaired other legs (the zero-loop
    // insertion rewrite, `CrownRelation::apply`)
    let image = legs
        .iter()
        .zip(&units)
        .enumerate()
        .filter(|(k, (_, (j, _)))| *k != star && units.iter().filter(|(l, _)| l == j).count() == 1)
        .map(|(_, (i, _))| (edges[*i].id, -s_star * sigma(&edges[*i])))
        .collect::<Vec<_>>();
    let mut substituted = edges.to_vec();
    for edge in substituted.iter_mut() {
        let x = edge.momentum[component];
        if x != 0 {
            for (v, a) in edge.momentum.iter_mut().zip(&coefficient) {
                *v += x * a;
            }
        }
        edge.momentum.remove(component);
    }
    if routing_conserved(&substituted, width - 1).is_err() {
        return None;
    }
    let star_id = edges[legs[star]].id;
    edges.clone_from_slice(&substituted);
    Some(CrownRelation {
        star: star_id,
        image,
        component,
    })
}

/// `Err` (the routing error) when the record momenta do not conserve at
/// some vertex in their first `conserved` components (loop components
/// first), as vakint's reader checks them ([`conserve`] checks one `ct:`
/// node).
pub(super) fn routing_conserved(
    edges: &[FactorizedEdge],
    conserved: usize,
) -> std::result::Result<(), Decline> {
    let mut residuals = BTreeMap::<usize, Vec<i64>>::new();
    for edge in edges {
        for (end, sign) in [(&edge.target, 1_i64), (&edge.source, -1_i64)] {
            if let Endpoint::Vertex(vertex) = end {
                let residual = residuals
                    .entry(*vertex)
                    .or_insert_with(|| vec![0; edge.momentum.len()]);
                for (slot, c) in residual.iter_mut().zip(&edge.momentum) {
                    *slot += sign * c;
                }
            }
        }
    }
    match residuals
        .iter()
        .find(|(_, residual)| residual.iter().take(conserved).any(|c| *c != 0))
    {
        Some((vertex, residual)) => Err(Decline::new(
            "routing",
            format!(
                "the record momenta at vertex {vertex} do not conserve: residual {residual:?} is nonzero in the first {conserved} components (loop components first), which the record must conserve (vakint's reader: MomentumNotConserved); a misrouted record, not a mass refusal"
            ),
        )),
        None => Ok(()),
    }
}

/// Whether a record's only internal propagator is its closing line
/// `closing`: a one-loop remainder whose loop is the closing line alone
/// (after the Taylor step a massive tadpole, which vakint's closure entry
/// refuses: "every line is massive: not a closure"; U7-PLAN 14(d),
/// B_self_energy_L4_0049 id 8). The emitter declines exactly this shape,
/// `one_loop_tree_cut` (today's route integrates it whole). Every other
/// one-loop remainder (two or more propagators; today's route names every
/// one-loop remainder `one_loop_tree_cut`) is a record: Astra U7a, "keep the
/// rebase test narrow".
pub(super) fn single_propagator(edges: &[FactorizedEdge], closing: usize) -> bool {
    let mut internal = edges.iter().filter(|edge| !edge.is_external());
    matches!((internal.next(), internal.next()), (Some(edge), None) if edge.id == closing)
}

/// The mass symbols of a record whose occurrence in an insertion vakint
/// refuses ("contains a mass symbol"), as vakint's `mass_symbol_in`
/// (factorized.rs): every symbol of an edge's mass, and R*'s reference and
/// auxiliary mass symbols by name (U7a review I5).
fn insertion_masses(edges: &[FactorizedEdge]) -> BTreeSet<String> {
    let mut masses = BTreeSet::new();
    for edge in edges {
        edge.mass_squared.as_view().visitor(&mut |part| {
            if let AtomView::Var(v) = part {
                masses.insert(v.get_symbol().get_name().to_string());
            }
            true
        });
    }
    masses
}

/// Whether `atom` contains a mass symbol of `masses` (or R*'s auxiliary
/// mass symbol by name; the reference mass is admitted: lane sites).
fn mass_names(atom: &Atom, masses: &BTreeSet<String>) -> String {
    let mut names = BTreeSet::new();
    atom.as_view().visitor(&mut |part| {
        if let AtomView::Var(v) = part {
            let symbol = v.get_symbol();
            let name = symbol.get_name();
            if masses.contains(name) || name.ends_with("::rstar_mass_squared") {
                names.insert(name.to_string());
            }
        }
        true
    });
    names.into_iter().collect::<Vec<_>>().join(",")
}

fn mentions_mass(atom: &Atom, masses: &BTreeSet<String>) -> bool {
    let mut found = false;
    atom.as_view().visitor(&mut |part| {
        if let AtomView::Var(v) = part {
            let symbol = v.get_symbol();
            let name = symbol.get_name();
            if masses.contains(name) || name.ends_with("::rstar_mass_squared")
            {
                found = true;
            }
        }
        !found
    });
    found
}

/// The first form of a Δ that must never reach a record's `insertion` line
/// (`None`: none): log(..), exp(..), sqrt(..), μᵣ² or `log_mu_sq`,
/// EulerGamma, or a power whose exponent is not an integer literal
/// (x^(1/2), x^ε, e^x). Helper VH's C7 requires integer-literal exponents
/// in every field of a marked record; a log, μᵣ² or EulerGamma in a Δ means
/// it is not local (an incomplete R̄, a massive quotient's log(m_uv_vacuum),
/// a normalisation other than MSbar), as K5's coefficients assert
/// (insertions.rs).
///
/// m_uv_vacuum (`GS.m_uv_vacuum`, in any power, not only in a log) is one
/// too: it is the massive quotient route's auxiliary mass, not a mass symbol
/// of the record (so never `insertion_mass_symbol`), and it reaches a Δ also
/// under `GAMMALOOP_IR_QUOTIENT=rstar` when the R* route declines a quotient
/// and falls back to the massive Z̃ (`massive_declined`); its pieces cancel
/// only in the complete sum (review of the C7 init refusals, F1).
fn nonlocal_form(delta: &Atom) -> Option<String> {
    let mut found = None;
    delta.as_view().visitor(&mut |part| {
        if found.is_some() {
            return false;
        }
        let form = match part {
            AtomView::Fun(function)
                if [Symbol::LOG, Symbol::EXP, Symbol::SQRT].contains(&function.get_symbol()) =>
            {
                Some("a log, exp or sqrt")
            }
            AtomView::Var(variable) => {
                let symbol = variable.get_symbol();
                let name = symbol.get_name();
                if symbol == GS.mu_r_sq || name.ends_with("log_mu_sq") {
                    Some("the renormalisation scale")
                } else if symbol == GS.m_uv_vacuum {
                    Some("the massive quotient's m_uv_vacuum")
                } else if name.ends_with("EulerGamma") {
                    Some("EulerGamma")
                } else {
                    None
                }
            }
            AtomView::Pow(power) => {
                let (_, exponent) = power.get_base_exp();
                i64::try_from(exponent)
                    .is_err()
                    .then_some("a power whose exponent is not an integer literal")
            }
            _ => None,
        };
        if let Some(form) = form {
            let text = part.to_owned().to_string();
            found = Some(format!(
                "{form}: {}",
                text.chars().take(200).collect::<String>()
            ));
        }
        found.is_none()
    });
    found
}

/// Why a record field OUTSIDE the insertions (an edge factor or mass, a
/// vertex factor, the projector, a prefactor field) is not provably regular
/// at ε = 0 once `d = 4-2ε` (`None`: it is). The gated grammar lets only
/// insertion coefficients carry poles (their order raises the depth; vakint
/// refuses any other with `NotScalar` "a pole in ε outside an insertion",
/// its refusal table row 160), so such a record is the designed decline
/// `factor_eps_pole` BEFORE it is written: today's route, which reads such a
/// factor's order into its own bound, takes the remainder.
///
/// Conservative and exact on what it accepts: the representations
/// (`mink(d, i)`) are dropped first (an index's dimension is not a factor);
/// a tensor (any function) under a negative power is refused (its
/// contraction can vanish at d = 4: Astra's tensor-hidden witness, d hidden
/// in a trace); a field then without `ε` and without `d` is regular (every
/// production field but the projector normalisations, census of 15,129
/// records); the rest must have the pole excess 0 of [`super::depth::excess_poles`] (every
/// product factor of order >= 0 at ε = 0; an ε inside a function argument or
/// a non-integer order is refused as not provable). `1/(d-1)`, `1/d`,
/// `1/(d+2)` pass; `ε^-1`, `1/(d-4)`, `Γ(ε)` do not.
pub(super) fn factor_eps_pole(atom: &Atom) -> Option<String> {
    let representation = &SPENSO_TAG.representation;
    let field = atom.replace_map(|view, _, out| {
        if let AtomView::Fun(function) = view
            && function.get_symbol().has_tag(representation)
        {
            **out = Atom::num(1);
        }
    });
    let mut tensor = None;
    field.as_view().visitor(&mut |part| {
        if tensor.is_some() {
            return false;
        }
        if let AtomView::Pow(power) = part {
            let (base, exponent) = power.get_base_exp();
            let positive = i64::try_from(exponent).is_ok_and(|n| n > 0);
            let mut function = false;
            base.visitor(&mut |inner| {
                function |= matches!(inner, AtomView::Fun(_));
                !function
            });
            if !positive && function {
                tensor = Some(part.to_owned().to_string());
            }
        }
        tensor.is_none()
    });
    if let Some(tensor) = tensor {
        return Some(format!(
            "a tensor under a negative power (not provably regular at ε = 0): {}",
            tensor.chars().take(200).collect::<String>()
        ));
    }
    if !field.contains_symbol(GS.dim_epsilon) && !field.contains_symbol(GS.dim) {
        return None;
    }
    match super::depth::excess_poles(&field) {
        Some(0) => None,
        Some(order) => Some(format!(
            "a pole of order {order} in ε at d = 4-2ε (only insertion coefficients may carry poles)"
        )),
        None => Some(
            "an order in ε that is not provably >= 0 (an ε inside a function argument or a non-integer order)"
                .into(),
        ),
    }
}

/// The first field of `record` outside its insertions that is not provably
/// regular at ε = 0 ([`factor_eps_pole`]), as `<field>: <why>`.
pub(super) fn record_eps_pole(record: &FactorizedNumerator) -> Option<String> {
    let mut fields = Vec::<(String, &Atom)>::new();
    for edge in &record.edges {
        fields.push((format!("edge {} factor", edge.id), &edge.factor));
        fields.push((format!("edge {} mass", edge.id), &edge.mass_squared));
    }
    for vertex in &record.vertices {
        fields.push((format!("vertex {} factor", vertex.id), &vertex.factor));
    }
    if let Some(projector) = &record.projector {
        fields.push(("projector".into(), &projector.tensor));
    }
    fields.push(("prefactor overall".into(), &record.prefactor.overall));
    fields.push(("prefactor scalars".into(), &record.prefactor.scalars));
    fields.push(("prefactor colour".into(), &record.prefactor.colour));
    fields
        .into_iter()
        .find_map(|(field, atom)| factor_eps_pole(atom).map(|why| format!("{field}: {why}")))
}

/// The first field of `record` that carries `gammalooprs::uvind` (GS.uvaind,
/// the UV numerator-index function: as a function head or a variable, at any
/// depth; Symbolica's structural `contains_symbol`, not a text search), as its
/// field name; `None`: no field does. Every field the writer serialises is
/// read: edge factors and masses, vertex factors, every insertion's
/// coefficient and factor, the projector, the prefactor fields and a closure's
/// masses. A record that carries it is the designed decline `uvind_head`
/// before it is written ([`DESIGNED_LOCAL`]).
pub(super) fn record_uvind_head(record: &FactorizedNumerator) -> Option<String> {
    let mut fields = Vec::<(String, &Atom)>::new();
    for edge in &record.edges {
        fields.push((format!("edge {} factor", edge.id), &edge.factor));
        fields.push((format!("edge {} mass", edge.id), &edge.mass_squared));
    }
    for vertex in &record.vertices {
        fields.push((format!("vertex {} factor", vertex.id), &vertex.factor));
    }
    for insertion in &record.insertions {
        fields.push((
            format!("insertion {} coefficient", insertion.vertex),
            &insertion.coefficient,
        ));
        fields.push((
            format!("insertion {} factor", insertion.vertex),
            &insertion.factor,
        ));
    }
    if let Some(projector) = &record.projector {
        fields.push(("projector".into(), &projector.tensor));
    }
    fields.push(("prefactor overall".into(), &record.prefactor.overall));
    fields.push(("prefactor scalars".into(), &record.prefactor.scalars));
    fields.push(("prefactor colour".into(), &record.prefactor.colour));
    if let FactorizedKind::Closure(spec) = &record.kind {
        fields.push(("closure mass".into(), &spec.mass_squared));
        fields.push((
            "closure auxiliary mass".into(),
            &spec.auxiliary_mass_squared,
        ));
    }
    fields
        .into_iter()
        .find(|(_, atom)| atom.contains_symbol(GS.uvaind))
        .map(|(field, _)| field)
}

/// The designed decline `uvind_head` of a record whose field `field` carries
/// `gammalooprs::uvind` ([`record_uvind_head`]).
pub(super) fn uvind_head_decline(field: &str) -> Decline {
    Decline::new(
        "uvind_head",
        format!(
            "{field} carries gammalooprs::uvind (vakint's reader refuses that function head): today's route takes the remainder"
        ),
    )
}

/// How a record states its externals and its closure (U7a-DESIGN 4.1).
enum Frame<'s> {
    /// K1: one external `p(1) = Q(x0)`; σ folds every root leg onto ±p(1);
    /// the root closure is the projector with the c-split.
    Root {
        closure: &'s Atom,
        closed_root: &'s ClosedRootNormalization,
    },
    /// K2: every crown edge `x_j` is its own independent `p(j)` (sorted);
    /// the projector is the closed child's closure (`p2_power=0`, its
    /// normalisation in `prefactor_scalars`), or none for an open child.
    Child {
        externals: Vec<usize>,
        projector: Option<(Atom, Atom)>,
    },
    /// K3: every crown leg of the hard part `x_j` its own independent `p(j)`
    /// (sorted), `role=root` for the scope's root legs (`roots`); the IR
    /// Dirac closure as projector (`p2_power=0`, its `1/Tr[1]` the caller's)
    /// or none; degree `ω`, fixed mass, the site's depth.
    IrHard {
        externals: Vec<usize>,
        roots: BTreeSet<usize>,
        projector: Option<Atom>,
        degree: usize,
    },
}

/// The K3 frame of one remainder term of an IR hard part: its crown legs
/// (the remainder's soft edges, `region.boundary`) and the IR Dirac closure.
fn ir_hard_frame<'s>(
    site: &Site<'s>,
    remainder: &RStarIntegrand,
) -> std::result::Result<Frame<'s>, Decline> {
    let Some(ir_hard) = site.ir_hard else {
        return Err(Decline::new(
            "ir_hard_site_missing",
            "a K3 record outside the IR hard part hook",
        ));
    };
    let soft = remainder
        .soft_edges()
        .iter()
        .map(|edge| usize::from(*edge))
        .collect::<BTreeSet<_>>();
    let boundary = site
        .graph
        .iter_edges_of(&site.term.remainder.boundary)
        .map(|(_, edge, _)| usize::from(edge))
        .collect::<BTreeSet<_>>();
    if soft != boundary {
        return Err(Decline::new(
            "crown",
            format!("the soft edges {soft:?} are not the hard part's crown {boundary:?}"),
        ));
    }
    if soft.is_empty() {
        return Err(Decline::new("crown", "a hard part without crown legs"));
    }
    let projector = match ir_hard.closure {
        None => None,
        Some(boundary) => {
            if boundary.closure.contains_symbol(GS.emr_mom) {
                return Err(Decline::new(
                    "ir_dirac_closure",
                    format!(
                        "the IR Dirac closure {} carries a momentum",
                        boundary.closure
                    ),
                ));
            }
            Some(boundary.closure.clone())
        }
    };
    Ok(Frame::IrHard {
        externals: soft.into_iter().collect(),
        roots: site
            .root_edges
            .iter()
            .map(|edge| usize::from(*edge))
            .collect(),
        projector,
        degree: ir_hard.degree,
    })
}

/// The K2 frame of a child remainder: its crown and its closure.
fn child_frame<'s>(
    site: &Site<'s>,
    remainder: &RStarIntegrand,
) -> std::result::Result<Frame<'s>, Decline> {
    if site.top_mass.is_some_and(|mode| mode != TopMassTerms::Keep) {
        return Err(Decline::new(
            "top_mass_mode",
            format!("top-mass terms {:?}", site.top_mass),
        ));
    }
    let externals = site
        .root_edges
        .iter()
        .map(|edge| usize::from(*edge))
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    let soft = remainder
        .soft_edges()
        .iter()
        .map(|edge| usize::from(*edge))
        .collect::<BTreeSet<_>>();
    if soft != externals.iter().copied().collect::<BTreeSet<_>>() {
        return Err(Decline::new(
            "crown",
            format!(
                "the crown {externals:?} is not the remainder's soft edges {:?}",
                soft
            ),
        ));
    }
    if externals.is_empty() {
        return Err(Decline::new("crown", "a child without crown edges"));
    }
    let projector = match (site.root_closure, site.root_projector, site.closure_data) {
        (None, false, _) => None,
        (Some(closure), true, Some(data)) => {
            if let Some(closed_root) = site.closed_root
                && closed_root.factor != data.normalization
                && !(&closed_root.factor - &data.normalization)
                    .expand()
                    .is_zero()
            {
                return Err(Decline::new(
                    "normalisation_mismatch",
                    format!(
                        "closed child factor {} against the closure normalisation {}",
                        closed_root.factor, data.normalization
                    ),
                ));
            }
            Some((closure.clone(), data.normalization.clone()))
        }
        (closure, projector, _) => {
            return Err(Decline::new(
                "closure_data_missing",
                format!(
                    "a child closure {} with a projector {projector} and no closure data",
                    closure.map_or_else(|| "none".to_owned(), |c| c.to_canonical_string())
                ),
            ));
        }
    };
    Ok(Frame::Child {
        externals,
        projector,
    })
}

/// The record id offset of the INCOMING leg of a crown edge with both ends
/// in the scope (K2 / K3, `HedgePair::Paired`): the outgoing leg keeps the
/// edge's id `id`, the incoming one is `PAIRED_LEG_OFFSET + id` (the
/// VERIFIED wh-fixtures/k2-child states legs 4 and 100004). Unique only
/// while every edge id of the graph stays below the offset
/// ([`paired_leg_id`]; helper VH round 2, R2-M4).
pub(super) const PAIRED_LEG_OFFSET: usize = 100_000;

/// The record id of the incoming leg of the paired crown edge `id` in a
/// graph whose largest edge id is `last_edge`; the `crown` error when an
/// edge id reaches [`PAIRED_LEG_OFFSET`] (the ids could collide).
pub(super) fn paired_leg_id(id: usize, last_edge: usize) -> std::result::Result<usize, Decline> {
    if last_edge >= PAIRED_LEG_OFFSET {
        return Err(Decline::new(
            "crown",
            format!(
                "the graph's edge {last_edge} reaches the paired-leg offset {PAIRED_LEG_OFFSET}: the incoming leg of crown edge {id} could collide with an edge id"
            ),
        ));
    }
    Ok(PAIRED_LEG_OFFSET + id)
}

/// Helper VH's C7 settings exceptions (c7-normalisation.md sections 7-8,
/// U7-PLAN item 33): the vakint settings under which the written statement
/// holds for every field and insertion of a record. Any other setting is
/// refused: an ERROR of every record ([`build`], never a designed decline: a
/// setting-wide decline would make mode on fall back entirely, pre-review
/// of the U7a delta finding 7) and, for a caller that checks its settings at
/// start-up, [`super::validate_uncontracted_settings`].
///
/// * E1 `vakint_normalization`: `uv.vakint.normalization` other than
///   `MSbar` (`pySecDec`, `FMFTandMATAD`, `GScheme`, any other string, a
///   `Custom` factor; settings.rs maps the names). A child Δ carries the
///   per-loop normalisation through its expansion: another one can bring a
///   fractional power of π, log(μᵣ²) (a μ dependence not of the form
///   `exp(log_mu_sq)^(ε L)`), log(π) or EulerGamma into the `insertion`
///   lines. vakint applies the MSbar factor inside every evaluation.
/// * E3 `vakint_evaluation_methods`: a `uv.vakint.evaluation_methods` entry
///   other than `rustred` and `forcer` (the beta's, in either order):
///   FMFT's constants (vakint `hpl::normalize_constants`) write `3^(1/2)` and
///   `log(2)`, MATAD's `direct_numerical_substition` writes floats,
///   `alphaloop` and `pysecdec` are not the production path; any of them can
///   reach a child Δ, hence an `insertion` line.
///
/// `additional_normalization` other than "1" stays the designed decline of
/// [`build`] (a factor per loop that the record cannot state).
pub(super) fn settings_refusal(
    vakint: &crate::uv::settings::VakintSettings,
) -> std::result::Result<(), Decline> {
    if vakint.normalization != "MSbar" {
        return Err(Decline::new(
            "vakint_normalization",
            format!(
                "uv.vakint.normalization `{}` is not MSbar (C7 settings exception E1)",
                vakint.normalization
            ),
        ));
    }
    if let Some(method) = vakint
        .evaluation_methods
        .iter()
        .find(|method| !matches!(method.as_str(), "rustred" | "forcer"))
    {
        return Err(Decline::new(
            "vakint_evaluation_methods",
            format!(
                "uv.vakint.evaluation_methods {:?} contains `{method}`, not rustred or forcer (C7 settings exception E3)",
                vakint.evaluation_methods
            ),
        ));
    }
    Ok(())
}

/// A paired crown edge of a K2 / K3 record: graph edge `edge` with both ends
/// in the scope, emitted as its outgoing leg `edge` (at `source_hedge`) and
/// its incoming leg `incoming` = [`paired_leg_id`] (at `sink_hedge`), both
/// with the edge's momentum.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct PairedCrown {
    pub(super) edge: usize,
    pub(super) source_hedge: usize,
    pub(super) incoming: usize,
    pub(super) sink_hedge: usize,
}

/// The Δ of the `ct:` node `node` with the momentum of every paired crown
/// edge whose INCOMING leg (and not its outgoing one) sits on that node
/// written as that leg's momentum: `Q(e, ..)` -> `Q(PAIRED_LEG_OFFSET + e, ..)`
/// (`ends`: the record's (vertex, half-edge) incidences).
///
/// The Δ cache restores a counterterm in the momenta of its support's
/// boundary edges in the GRAPH, where a crown edge `e` keeps its own id at
/// both ends; the record splits it into two legs, and vakint's insertion
/// entry accepts only the momenta of the legs on the insertion's vertex.
/// Both legs carry `e`'s momentum in `e`'s orientation (into its sink), so
/// the rename is exact. Which boundary momenta a cached Δ uses is the
/// FILLER's choice (a vertex counterterm is linear in any two of its three
/// boundary momenta): a Δ filled by another graph may avoid `Q(e)`, the same
/// Δ filled by this graph may not (L5 101213 / 102671 run alone,
/// `error:vakint:UnsupportedTensor` "Q(7 | 8, ..) (not a boundary momentum of
/// the insertion)" on the insertion at vertex 6; the set compared).
pub(super) fn crown_legs_at_node(
    delta: &Atom,
    node: usize,
    ends: &[(usize, usize)],
    crowns: &[PairedCrown],
) -> Atom {
    let at = |hedge: usize| ends.iter().any(|(v, h)| *v == node && *h == hedge);
    let mut delta = delta.clone();
    for crown in crowns {
        if at(crown.sink_hedge) && !at(crown.source_hedge) {
            delta = delta
                .replace(function!(GS.emr_mom, crown.edge, W_.x___))
                .with(function!(GS.emr_mom, crown.incoming, W_.x___));
        }
    }
    delta
}

/// The ids `x` of every `Q(x, ..)` in `atom` (any arity, `x` a number).
fn momentum_ids(atom: &Atom) -> BTreeSet<usize> {
    let mut ids = BTreeSet::new();
    atom.visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && f.get_symbol() == GS.emr_mom
            && let Some(x) = f
                .iter()
                .next()
                .and_then(|a| i64::try_from(a).ok())
                .and_then(|a| usize::try_from(a).ok())
        {
            ids.insert(x);
        }
        true
    });
    ids
}

/// The emitter's own guard on the momenta a record names (pick 8, helper
/// VH's caution on the `100000 + e` leg), run on every record [`build`]
/// writes, before vakint sees it. Its codes are errors (not designed):
///
/// * `undeclared_momentum`: a `Q(x, ..)` in an edge, vertex or insertion
///   factor or the projector whose `x` has no edge line. vakint reads such a
///   vector as a CONSTANT external vector (reader rule 2); with the `taylor`
///   line every record of ours has, its closure validation refuses it today,
///   but the emitter never means one, so it does not rely on that.
/// * `insertion_momentum`: a `Q(x, ..)` in an insertion factor whose `x` is
///   not an edge owning one of the insertion's boundary half-edges (vakint's
///   "not a boundary momentum of the insertion"; the pre-pick-8 `Q(e)` at the
///   vertex of the incoming leg `100000 + e`).
/// * `paired_leg`: a leg `100000 + e` ([`PAIRED_LEG_OFFSET`]) that does not
///   mirror its partner `e`: both must be external legs, `100000 + e` the
///   incoming one (ext -> vertex) and `e` the outgoing one, with the SAME
///   momentum vector, and `e` must be in `scaled_edges`. vakint scales the
///   momentum `p(j)` a leg carries and checks the loop components only of a
///   record with independent externals, so a leg whose momentum differed
///   from its partner's would NOT be refused by vakint.
/// The record vakint evaluates, after vakint's writer wrote `text` from
/// `built` (every writer of ours: `build`, K5's `build_direct`): the record
/// vakint's reader returns for `text`. Mode on: `built` itself when it is a
/// FIXED POINT of the reader ([`FactorizedNumerator::reader_change`] is
/// none: no compact slash to open, nothing out of the writer's order, no field
/// the text drops), which the reader would return unchanged (the tested
/// property: `reader_fixed_points_read_back_equal` in vakint, and check mode
/// below on every record it builds); any other record is read back,
/// `from_text(text)`, exactly as before. Check: always read back, and a fixed
/// point that does not read back EQUAL (`PartialEq`) is the error
/// `round_trip` (both records printed), never a fallback. The text is written
/// in both modes (the `record=` digest, `record_bytes=`, the dump).
pub(super) fn read_back(
    built: ValidatedRecord,
    text: &str,
    kind: Kind,
    mode: Mode,
    graph: &str,
    id: usize,
) -> std::result::Result<ValidatedRecord, Decline> {
    let change = built.reader_change();
    #[cfg(test)]
    let built_copy = built.record().clone();
    #[cfg(test)]
    let capture = |evaluated: &ValidatedRecord| {
        capture_read_back(ReadBack {
            kind,
            graph: graph.to_owned(),
            id,
            mode,
            change,
            built: built_copy.clone(),
            text: text.to_owned(),
            evaluated: evaluated.record().clone(),
        })
    };
    if readback_log_enabled() {
        eprintln!(
            "UNCONTRACTED_READBACK kind={} graph={graph} id={id} mode={} change={} path={}",
            kind.as_str(),
            mode.as_str(),
            change.map_or("none", |change| change.as_str()),
            if mode == Mode::On && change.is_none() {
                "memory"
            } else {
                "text"
            }
        );
    }
    if mode == Mode::On && change.is_none() {
        #[cfg(test)]
        capture(&built);
        return Ok(built);
    }
    let read = ValidatedRecord::read(text).map_err(|error| Decline::vakint(&error))?;
    #[cfg(test)]
    capture(&read);
    if mode == Mode::Check && change.is_none() && read != built {
        eprintln!(
            "UNCONTRACTED_ROUND_TRIP kind={} graph={graph} id={id}: a fixed point of the reader reads back to another record\n--- built\n{built:#?}\n--- read back\n{read:#?}\n--- text\n{text}--- end",
            kind.as_str()
        );
        return Err(Decline::new(
            "round_trip",
            format!(
                "the record {:?} is a fixed point of vakint's reader but reads back to another record",
                built.label
            ),
        ));
    }
    Ok(read)
}

/// vakint's writer with the token ([`ValidatedRecord::write`]: validate, then
/// write, the error exactly validation's) for every writer of ours: a refusal
/// is routed as `to_text`'s was (validation's error is vakint's frozen list,
/// matched as `from_text`'s is; a writer failure on a record that validates
/// is `text`).
pub(super) fn write_record(
    record: FactorizedNumerator,
) -> std::result::Result<(String, ValidatedRecord), Decline> {
    ValidatedRecord::write(record).map_err(|(error, record)| match record.validate() {
        Err(_) => Decline::vakint(&error),
        Ok(()) => Decline::new("text", error.to_string()),
    })
}

/// `GAMMALOOP_UNCONTRACTED_READBACK=1`: one `UNCONTRACTED_READBACK` line per
/// record written (its reader change and whether it was read back); off by
/// default (no line).
fn readback_log_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        std::env::var("GAMMALOOP_UNCONTRACTED_READBACK").is_ok_and(|value| value == "1")
    })
}

pub(super) fn declared_momenta(record: &FactorizedNumerator) -> std::result::Result<(), Decline> {
    let undeclared = record
        .edges
        .iter()
        .map(|edge| &edge.factor)
        .chain(record.vertices.iter().map(|vertex| &vertex.factor))
        .chain(record.insertions.iter().map(|insertion| &insertion.factor))
        .chain(record.projector.iter().map(|projector| &projector.tensor))
        .flat_map(momentum_ids)
        .filter(|x| record.edge(*x).is_none())
        .collect::<BTreeSet<_>>();
    if !undeclared.is_empty() {
        return Err(Decline::new(
            "undeclared_momentum",
            format!("the record names Q({undeclared:?}, ..) without an edge line"),
        ));
    }
    for insertion in &record.insertions {
        let boundary = record
            .edges
            .iter()
            .filter(|edge| {
                edge.source_hedge
                    .into_iter()
                    .chain(edge.target_hedge)
                    .any(|h| insertion.hedges.contains(&h))
            })
            .map(|edge| edge.id)
            .collect::<BTreeSet<_>>();
        let outside = momentum_ids(&insertion.factor)
            .into_iter()
            .filter(|x| !boundary.contains(x))
            .collect::<Vec<_>>();
        if !outside.is_empty() {
            return Err(Decline::new(
                "insertion_momentum",
                format!(
                    "the insertion at vertex {} names Q({outside:?}, ..), not a boundary momentum {boundary:?}",
                    insertion.vertex
                ),
            ));
        }
    }
    let scaled = match &record.kind {
        FactorizedKind::Closure(ClosureSpec {
            taylor: Some(taylor),
            ..
        }) => Some(taylor.scaled_edges.iter().copied().collect::<BTreeSet<_>>()),
        _ => None,
    };
    for leg in record
        .edges
        .iter()
        .filter(|edge| edge.id >= PAIRED_LEG_OFFSET)
    {
        let e = leg.id - PAIRED_LEG_OFFSET;
        let paired = |what: String| Decline::new("paired_leg", format!("leg {}: {what}", leg.id));
        let Some(partner) = record.edge(e) else {
            return Err(paired(format!("no line of its partner {e}")));
        };
        if !(leg.source == Endpoint::External && matches!(leg.target, Endpoint::Vertex(_))) {
            return Err(paired("not an incoming external leg".into()));
        }
        if !(partner.target == Endpoint::External && matches!(partner.source, Endpoint::Vertex(_)))
        {
            return Err(paired(format!(
                "its partner {e} is not an outgoing external leg"
            )));
        }
        if leg.momentum != partner.momentum {
            return Err(paired(format!(
                "momentum {:?}, its partner {e} {:?}",
                leg.momentum, partner.momentum
            )));
        }
        if let Some(scaled) = &scaled
            && !scaled.contains(&e)
        {
            return Err(paired(format!(
                "its partner {e} is not in scaled_edges {scaled:?}"
            )));
        }
    }
    Ok(())
}

/// The record of one K1 root or K2 child remainder (`Ok(None)`: a zero
/// insertion).
fn build(
    site: &Site<'_>,
    remainder: &RStarIntegrand,
    kind: Kind,
    id: usize,
    mode: Mode,
) -> std::result::Result<Option<Built>, Decline> {
    let graph = site.graph;
    let region = &site.term.remainder;
    settings_refusal(&site.uv_settings.vakint)?;
    if site.uv_settings.vakint.additional_normalization.trim() != "1" {
        return Err(Decline::new(
            "additional_normalization",
            site.uv_settings.vakint.additional_normalization.clone(),
        ));
    }
    let frame = match kind {
        Kind::Root => {
            let (Some(closure), true) = (site.root_closure, site.root_projector) else {
                return Err(Decline::new("open_root", "no root closure or projector"));
            };
            let Some(closed_root) = site.closed_root else {
                return Err(Decline::new(
                    "root_normalisation_opaque",
                    "a root projector without the closed-root normalisation as data",
                ));
            };
            if site.top_mass != Some(TopMassTerms::Keep) {
                return Err(Decline::new(
                    "top_mass_mode",
                    format!("top-mass terms {:?}", site.top_mass),
                ));
            }
            Frame::Root {
                closure,
                closed_root,
            }
        }
        Kind::Child => child_frame(site, remainder)?,
        // The R* of a decorated IR quotient (lane quotient, CAUSE in
        // lane-quotient/PROGRESS.md) has two record shapes. Its ordinary
        // remainders (the support root's and its UV children's) are K2:
        // every crown leg is a root leg of the support, the decorated vertex
        // a vertex whose factor is the outer hard part's moment. From three
        // loops on, the quotient has IR corrections of its own; a remainder
        // term of such a nested IR hard part (the K3 hook, `site.ir_hard`)
        // has the hard part's crown: the quotient's root legs that attach to
        // it (`role=root`) AND its soft lines (`role=soft`), Taylor-expanded
        // to grade ω: the K3 frame, whatever the scope's kind.
        Kind::Quotient if site.ir_hard.is_some() => ir_hard_frame(site, remainder)?,
        Kind::Quotient if site.plan.root_boundary.is_some() => child_frame(site, remainder)?,
        Kind::IrHard => ir_hard_frame(site, remainder)?,
        Kind::Surrogate => k5::frame(site, remainder)?,
        // lane-rows: a term of a two-point row (the bare graph or a forest
        // remainder at the physical external momentum, massless, no Taylor
        // step) in the root's σ frame, closed by the field's projector that
        // the row attaches (ghost 1, quark p-slash, gluon g or p p / p^2)
        Kind::Insertion => {
            let (Some(closure), Some(closed_root)) = (site.root_closure, site.closed_root) else {
                return Err(Decline::new("open_root", "a two-point row term without its projector"));
            };
            Frame::Root {
                closure,
                closed_root,
            }
        }
        other => return Err(Decline::new("kind_not_built", other.as_str())),
    };
    let physical = kind == Kind::Insertion;
    let externals = match &frame {
        Frame::Root { closed_root, .. } => vec![usize::from(closed_root.external)],
        Frame::Child { externals, .. } | Frame::IrHard { externals, .. } => externals.clone(),
    };
    let basis = remainder.basis();
    let loop_edges = basis
        .loop_edges
        .iter()
        .map(|edge| usize::from(*edge))
        .collect::<Vec<_>>();
    if loop_edges.len() != region.loops {
        return Err(Decline::new(
            "routing",
            format!(
                "{} loop edges for {} remainder loops",
                loop_edges.len(),
                region.loops
            ),
        ));
    }
    let loops = loop_edges.len();
    let width = loops + externals.len();
    let loop_index = loop_edges
        .iter()
        .enumerate()
        .map(|(i, edge)| (*edge, i))
        .collect::<BTreeMap<_, _>>();
    let marked = site.plan.marked_edge;
    // The external slot of a crown momentum Q(e): K1 σ (every leg ->
    // ±Q(x0) = ±p(1)); K2 the crown edge's own p(j).
    let slot_of = |edge: usize| -> std::result::Result<(usize, i64), Decline> {
        match &frame {
            Frame::Root { closed_root, .. } => {
                let x0 = function!(GS.emr_mom, usize::from(closed_root.external));
                let image =
                    function!(GS.emr_mom, edge).replace_multiple(&closed_root.external_routing);
                if image == x0 {
                    Ok((loops, 1))
                } else if image == -x0.clone() {
                    Ok((loops, -1))
                } else {
                    Err(Decline::new(
                        "sigma",
                        format!(
                            "sigma maps Q({edge}) to {image}, not ±Q({})",
                            usize::from(closed_root.external)
                        ),
                    ))
                }
            }
            Frame::Child { externals, .. } | Frame::IrHard { externals, .. } => externals
                .iter()
                .position(|x| *x == edge)
                .map(|j| (loops + j, 1))
                .ok_or_else(|| {
                    Decline::new(
                        "routing",
                        format!("Q({edge}) is not a crown momentum {externals:?}"),
                    )
                }),
        }
    };
    let independent = matches!(frame, Frame::Child { .. } | Frame::IrHard { .. });
    // the momentum components every vertex of the record conserves, as
    // vakint's reader checks them (`validate_closure`): all of them with
    // conserved externals (K1), the loop components with independent ones
    let conserved_components = if independent { loops } else { width };
    let vector = |edge: EdgeIndex| -> std::result::Result<Vec<i64>, Decline> {
        let mut out = vec![0i64; width];
        let loop_part = basis.loop_atom::<Atom>(edge, GS.emr_mom, &[], true);
        let ext_part = basis.ext_atom::<Atom>(edge, GS.emr_mom, &[], true);
        let parse = |part: &Atom| {
            q_coefficients(part).ok_or_else(|| {
                Decline::new(
                    "routing",
                    format!("edge {}: momentum {part}", usize::from(edge)),
                )
            })
        };
        for (e, c) in parse(&loop_part)? {
            let Some(i) = loop_index.get(&e) else {
                return Err(Decline::new(
                    "routing",
                    format!("edge {}: Q({e}) is not a loop edge", usize::from(edge)),
                ));
            };
            out[*i] += c;
        }
        for (e, c) in parse(&ext_part)? {
            let (slot, sign) = slot_of(e)?;
            out[slot] += c * sign;
        }
        Ok(out)
    };
    let table = edge_table(graph, site.model);
    let last_edge = table.keys().next_back().copied().unwrap_or(0);
    // contracted supports -> ct: nodes (mkfixture-k1 rule)
    let mut contracted: SuBitGraph = graph.empty_subgraph();
    for slot in &region.insertions {
        contracted.union_with(&slot.support);
    }
    let mut paired = Vec::new();
    for (pair, edge, data) in graph.iter_edges_of(&region.remaining) {
        let HedgePair::Paired { source, sink } = pair else {
            continue;
        };
        paired.push((edge, source, sink, data.data));
    }
    let mut node_index = BTreeMap::new();
    for (_, source, sink, _) in &paired {
        for hedge in [*source, *sink] {
            let node = graph.node_id(hedge);
            node_index.insert(usize::from(node), node);
        }
    }
    let endpoints = node_index.keys().copied().collect::<BTreeSet<_>>();
    let mut merge = BTreeMap::<usize, usize>::new();
    let mut nodes = Vec::new();
    for (index, slot) in region.insertions.iter().enumerate() {
        let vertices = graph
            .iter_nodes_of(&slot.support)
            .map(|(node, _, _)| usize::from(node))
            .collect::<BTreeSet<_>>();
        let Some(node) = vertices
            .iter()
            .find(|v| endpoints.contains(v))
            .or_else(|| vertices.first())
            .copied()
        else {
            return Err(Decline::new("missing_child", "a support without vertices"));
        };
        for vertex in &vertices {
            if merge.insert(*vertex, node).is_some() {
                return Err(Decline::new(
                    "insertions_share_a_vertex",
                    format!("vertex {vertex}"),
                ));
            }
        }
        nodes.push((node, index));
    }
    let image = |vertex: usize| *merge.get(&vertex).unwrap_or(&vertex);
    // legs
    let mut edges = Vec::new();
    let mut ends = Vec::<(usize, usize)>::new();
    let mut legs = BTreeSet::new();
    // the paired crown edges: (edge id, its outgoing leg's crown half-edge,
    // its incoming leg's record id and crown half-edge)
    let mut paired_crowns = Vec::<PairedCrown>::new();
    for (pair, edge, _) in graph.iter_edges_of(&region.boundary) {
        let id = usize::from(edge);
        let info = &table[&id];
        let (slot, sign) = slot_of(id)?;
        let mut momentum = vec![0i64; width];
        momentum[slot] = sign;
        // (record id, the crown half-edge, whether the leg enters the scope)
        let pieces = match pair {
            HedgePair::Unpaired { hedge, flow } => vec![(id, hedge, flow == Flow::Sink)],
            HedgePair::Split {
                source,
                sink,
                split,
            } if independent => match split {
                Flow::Sink => vec![(id, sink, true)],
                Flow::Source => vec![(id, source, false)],
            },
            HedgePair::Paired { source, sink } if independent => {
                let incoming = paired_leg_id(id, last_edge)?;
                paired_crowns.push(PairedCrown {
                    edge: id,
                    source_hedge: usize::from(source),
                    incoming,
                    sink_hedge: usize::from(sink),
                });
                vec![(id, source, false), (incoming, sink, true)]
            }
            _ => {
                return Err(Decline::new(
                    "root_crown_paired",
                    format!("crown edge {id} has both ends in the root"),
                ));
            }
        };
        for (record_id, hedge, inward) in pieces {
            let h = usize::from(hedge);
            let raw_node = graph.node_id(hedge);
            let raw = usize::from(raw_node);
            node_index.insert(raw, raw_node);
            let v = image(raw);
            let (source, target, source_hedge, target_hedge) = if inward {
                (Endpoint::External, Endpoint::Vertex(v), None, Some(h))
            } else {
                (Endpoint::Vertex(v), Endpoint::External, Some(h), None)
            };
            edges.push(FactorizedEdge {
                id: record_id,
                source,
                target,
                source_hedge,
                target_hedge,
                particle: info.particle.clone(),
                line: info.line,
                power: 1,
                mass_squared: Atom::Zero,
                momentum: momentum.clone(),
                factor: Atom::num(1),
            });
            ends.push((v, h));
            legs.insert(h);
        }
    }
    // internal edges
    let reference = Atom::var(site.reference_mass_squared);
    let mut closing = false;
    for (edge, source, sink, data) in &paired {
        let id = usize::from(*edge);
        let (s, t) = (
            usize::from(graph.node_id(*source)),
            usize::from(graph.node_id(*sink)),
        );
        let (a, b) = (image(s), image(t));
        let (hs, ht) = (usize::from(*source), usize::from(*sink));
        let info = &table[&id];
        // a row term is massless: no closing line, no reference mass
        let mass_squared = if *edge == marked && !physical {
            closing = true;
            reference.clone()
        } else {
            Atom::Zero
        };
        edges.push(FactorizedEdge {
            id,
            source: Endpoint::Vertex(a),
            target: Endpoint::Vertex(b),
            source_hedge: Some(hs),
            target_hedge: Some(ht),
            particle: info.particle.clone(),
            line: info.line,
            power: 1,
            mass_squared,
            momentum: vector(*edge)?,
            factor: data.num.value.map_mink_dim(GS.dim),
        });
        ends.push((a, hs));
        ends.push((b, ht));
    }
    // a zero-loop remainder (an IR hard part's Δ(γ) alone) has no line to
    // close: vakint's zero-loop closure record (closure/tree.rs)
    if !closing
        && !physical
        && !(region.loops == 0 && matches!(kind, Kind::IrHard | Kind::Quotient))
    {
        return Err(Decline::new(
            "no_closing_line",
            format!(
                "the marked edge {} is not a remaining propagator",
                usize::from(marked)
            ),
        ));
    }
    edges.sort_by_key(|edge| edge.id);
    // vertices
    let mut vertices = Vec::new();
    for (raw, node) in &node_index {
        if merge.contains_key(raw) {
            continue;
        }
        let vertex = &graph[*node];
        let rule = vertex.vertex_rule.map_or_else(
            || vertex.name.value.clone(),
            |rule| rule.resolve(site.model).name.clone(),
        );
        vertices.push(FactorizedVertex {
            id: *raw,
            rule,
            factor: vertex.get_num().map_mink_dim(GS.dim),
        });
    }
    // lane sites2 (FINDING-site3.md §5 option d; FINDING-B55.md): in a frame
    // with independent crown momenta (K2, K3) the TOTAL crown relation is
    // stated in the record ([`conserve_crown`]: every crown leg is scaled by
    // the same λ, so it keeps the Taylor grades) for a ZERO-LOOP IR hard
    // record (all legs at its one ct: node), and for any record whose child
    // Δ or vertex factor carries R*'s auxiliary mass: the log(M_aux²/μ_r²)
    // terms there are conservation zeros, removed below by the conservation
    // step at the node (a substitution of the relation, no contraction)
    // before vakint's rules (which refuse the symbol before routing) read them
    let scaled_edges = externals.clone();
    let zero_loop_ir_hard = region.loops == 0 && matches!(frame, Frame::IrHard { .. });
    let auxiliary = BTreeSet::new();
    let carries_auxiliary = region.insertions.iter().any(|slot| {
        site.children
            .get(&slot.support)
            .is_some_and(|delta| mentions_mass(delta, &auxiliary))
    }) || vertices.iter().any(|v| mentions_mass(&v.factor, &auxiliary));
    let crown_relation = if independent && (zero_loop_ir_hard || carries_auxiliary) {
        conserve_crown(&mut edges, loops)
    } else {
        None
    };
    let (externals, independent, conserved_components) = match &crown_relation {
        Some(relation) => {
            let mut externals = externals;
            externals.remove(relation.component - loops);
            let width = loops + externals.len();
            (externals, false, width)
        }
        None => (externals, independent, conserved_components),
    };
    // insertions
    // lane sites: the reference mass in a Δ is substituted by vakint with the
    // rest of the record (its `mass_symbol_in` admits the closure's reference
    // mass): only another mass symbol is the designed `insertion_mass_symbol`
    let mut masses = insertion_masses(&edges);
    masses.remove(site.reference_mass_squared.get_name());
    let mut insertions = Vec::new();
    let mut conserved = 0;
    for (node, index) in &nodes {
        let slot = &region.insertions[*index];
        let Some(delta) = site.children.get(&slot.support) else {
            return Err(Decline::new(
                "missing_child",
                super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(graph, &slot.support)),
            ));
        };
        if delta.is_zero() {
            return Ok(None);
        }
        let mut delta = delta.clone();
        // a row term is the physical (massless) remainder: the child Δ at
        // reference mass zero, as `physical_remainder` inserts it
        if physical {
            delta = delta.replace(Atom::var(site.reference_mass_squared)).with(Atom::Zero);
            if delta.is_zero() {
                return Ok(None);
            }
        }
        #[cfg(test)]
        insertion_hook(kind, *node, &mut delta, &mut edges);
        delta = crown_legs_at_node(&delta, *node, &ends, &paired_crowns);
        if let (Some(relation), true) = (&crown_relation, zero_loop_ir_hard) {
            let rewritten = relation.apply(&delta);
            if rewritten != delta {
                if rewritten.is_zero() {
                    return Ok(None);
                }
                delta = rewritten;
                conserved += 1;
            }
        }
        if mentions_mass(&delta, &masses) {
            // a misrouted node is an error (`?`), never the mass refusal
            match conserve(&delta, *node, &edges, conserved_components)? {
                Conservation::Rewritten(rewritten) if !mentions_mass(&rewritten, &masses) => {
                    if rewritten.is_zero() {
                        return Ok(None);
                    }
                    delta = rewritten;
                    conserved += 1;
                }
                _ => {
                    // a designed decline only for a record whose momenta
                    // conserve at EVERY vertex: a misrouted edge elsewhere is
                    // the routing error vakint's reader would raise (review
                    // of the U7a delta, refusal-integrity finding 3)
                    routing_conserved(&edges, conserved_components)?;
                    return Err(Decline::new(
                        "insertion_mass_symbol",
                        format!(
                            "the counterterm of {} contains a mass symbol ({})",
                            super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(
                                graph,
                                &slot.support
                            )),
                            mass_names(&delta, &masses)
                        ),
                    ));
                }
            }
        }
        // helper VH's C7 (an integer-literal exponent in every field) and
        // locality: a Δ about to be written with a log, μᵣ², EulerGamma or
        // a non-literal power is the ERROR `insertion_nonlocal` (it fails the
        // diagram; never a designed decline), unless it is a zero by momentum
        // conservation at the node, which the conservation step removes as
        // for a mass symbol. A mass symbol (log(M²) included) is the designed
        // `insertion_mass_symbol` above, decided first.
        if let Some(form) = nonlocal_form(&delta) {
            let rewritten = match conserve(&delta, *node, &edges, conserved_components)? {
                Conservation::Rewritten(rewritten) if nonlocal_form(&rewritten).is_none() => {
                    Some(rewritten)
                }
                _ => None,
            };
            let Some(rewritten) = rewritten else {
                return Err(Decline::new(
                    "insertion_nonlocal",
                    format!(
                        "the counterterm of {} contains {form}",
                        super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(
                            graph,
                            &slot.support
                        ))
                    ),
                ));
            };
            if rewritten.is_zero() {
                return Ok(None);
            }
            delta = rewritten;
            conserved += 1;
        }
        let support_edges = super::plan::uv_child_edge_ids(graph, &slot.support);
        let support_set = support_edges.iter().copied().collect::<BTreeSet<_>>();
        let mut hedges = ends
            .iter()
            .filter(|(v, _)| v == node)
            .map(|(_, h)| *h)
            .collect::<Vec<_>>();
        hedges.sort_unstable();
        let (coefficient, factor) = split_insertion(&delta);
        insertions.push(Insertion {
            vertex: *node,
            hedges,
            cycles: (
                closed_cycles(&table, &support_set, LineKind::Fermion),
                closed_cycles(&table, &support_set, LineKind::Ghost),
            ),
            coefficient,
            factor,
        });
        vertices.push(FactorizedVertex {
            id: *node,
            rule: format!(
                "ct:edges-{}",
                support_edges
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join("-")
            ),
            factor: Atom::num(1),
        });
    }
    vertices.sort_by_key(|vertex| vertex.id);
    insertions.sort_by_key(|insertion| insertion.vertex);
    // PRODUCT (check mode): the record's factors are the site's numerator
    if mode == Mode::Check {
        let product = edges
            .iter()
            .map(|edge| &edge.factor)
            .chain(vertices.iter().map(|vertex| &vertex.factor))
            .fold(Atom::num(1), |product, factor| product * factor);
        let source = graph
            .numerator(&region.remaining, &contracted)
            .to_d_dim(GS.dim)
            .get_single_atom()
            .map_err(|error| Decline::new("product_mismatch", format!("{error}")))?;
        if product != source && !(&product - &source).expand().is_zero() {
            return Err(Decline::new(
                "product_mismatch",
                "the record's factors are not the site's numerator",
            ));
        }
    }
    // K5 (U7c): coefficient vertices -> `ins:`, bubble lines, cycles
    // a tagged vertex's line weight x^m = (-q^2/mu^2)^(-m eps) becomes vakint's
    // marker ep(Q(e, mink(D)), m) (lane-stages/ep; a pattern rewrite only).
    // Unconditional (lane-onegraph): such a power comes only from a tagged
    // vertex, and a child Δ filled through the counterterm cache runs outside
    // the skeleton scope.
    {
        edges.iter_mut().for_each(|e| e.factor = line_weight_markers(&e.factor));
        vertices.iter_mut().for_each(|v| v.factor = line_weight_markers(&v.factor));
        insertions.iter_mut().for_each(|i| {
            i.factor = line_weight_markers(&i.factor);
            i.coefficient = line_weight_markers(&i.coefficient);
        });
    }
    // lane-rows: a row term's markers carry the power tag T^m (the term
    // scales as X^(−(k+m)ε); the row splits its value by the power of T,
    // lane-onegraph DESIGN §9, the split now made on the record)
    if physical {
        edges.iter_mut().for_each(|e| e.factor = tag_line_markers(&e.factor));
        vertices.iter_mut().for_each(|v| v.factor = tag_line_markers(&v.factor));
        insertions.iter_mut().for_each(|i| {
            i.factor = tag_line_markers(&i.factor);
            i.coefficient = tag_line_markers(&i.coefficient);
        });
    }
    // a skeleton necklace term's coefficient vertices take the K5 chain form
    // in every record kind (lane nocontract)
    let k5_cycles = if kind == Kind::Surrogate
        || (super::expression::skeleton_scope() && k5::has_context())
    {
        Some(k5::finish(
            graph,
            &table,
            region,
            &merge,
            &nodes,
            &mut edges,
            &mut vertices,
            &mut insertions,
        )?)
    } else {
        None
    };
    // skeleton mode: a hole row's n_f (and a child Delta's) is a scalar
    // parameter of the record; vakint's reader reserves the name `nf` for its
    // own n_f bookkeeping, so it is renamed to an opaque symbol in the record
    // and back in the value (`Built::flavour`; a symbol substitution only)
    let flavour = if super::expression::skeleton_scope() {
        rename_flavour(&mut edges, &mut vertices, &mut insertions)
    } else {
        Vec::new()
    };
    // lane sites2 (B L4 55): R*'s auxiliary mass in a VERTEX factor (the
    // decorated vertex of a decorated quotient: the outer hard part's moment
    // at the fixed auxiliary mass) is a conservation zero at that vertex:
    // removed by the conservation step there (the record conserves at every
    // vertex once the crown relation is stated). Refused by vakint's closure
    // rules otherwise: the designed `vertex_mass_symbol` before writing
    for vertex in vertices.iter_mut() {
        if !mentions_mass(&vertex.factor, &BTreeSet::new()) {
            continue;
        }
        let rewritten = match conserve(&vertex.factor, vertex.id, &edges, conserved_components)? {
            Conservation::Rewritten(rewritten) if !mentions_mass(&rewritten, &BTreeSet::new()) => rewritten,
            _ => {
                return Err(Decline::new(
                    "vertex_mass_symbol",
                    format!(
                        "vertex {} (rule {}) carries R*'s auxiliary mass in its factor",
                        vertex.id,
                        vertex.rule.chars().take(80).collect::<String>()
                    ),
                ));
            }
        };
        if rewritten.is_zero() {
            return Ok(None);
        }
        vertex.factor = rewritten;
        conserved += 1;
    }
    // ports, projector, prefactor
    let factor_atoms = edges
        .iter()
        .map(|edge| &edge.factor)
        .chain(vertices.iter().map(|vertex| &vertex.factor))
        .chain(insertions.iter().map(|insertion| &insertion.factor))
        .collect::<Vec<_>>();
    // K5: a surrogate record's spectator slots (a chain end's half-edge
    // outside the record) are ports too
    let mut port_hedges = legs.clone();
    if let Some(k5) = &k5_cycles {
        port_hedges.extend(k5.spectators.iter().copied());
    }
    let ports = slots_of(&factor_atoms, &port_hedges);
    let (projector, scalars) = match &frame {
        Frame::Root {
            closure,
            closed_root,
        } => {
            let (p2_power, scalars) =
                split_root_factor(&closed_root.factor, usize::from(closed_root.external))?;
            (
                Some(Projector {
                    tensor: (*closure).clone(),
                    p2_power,
                }),
                scalars,
            )
        }
        Frame::Child {
            projector: Some((tensor, normalization)),
            ..
        } => (
            Some(Projector {
                tensor: tensor.clone(),
                p2_power: 0,
            }),
            normalization.clone(),
        ),
        Frame::Child {
            projector: None, ..
        } => (None, Atom::num(1)),
        // the IR Dirac closure's 1/Tr[1] is the caller's (ir_dirac::reassemble)
        Frame::IrHard { projector, .. } => (
            projector.as_ref().map(|tensor| Projector {
                tensor: tensor.clone(),
                p2_power: 0,
            }),
            Atom::num(1),
        ),
    };
    // lane nocontract: the projector (momenta included: p-slash, p^mu,
    // p^mu p^nu) goes to vakint as it is and acts after the Taylor step, so
    // the degree stays the kind's own; only index names are localised.
    let (projector, absent, index_renames) = localize_indices(projector, &mut edges, &mut vertices, &mut insertions);
    let ports = if absent.is_empty() {
        ports
    } else {
        let factor_atoms = edges
            .iter()
            .map(|edge| &edge.factor)
            .chain(vertices.iter().map(|vertex| &vertex.factor))
            .chain(insertions.iter().map(|insertion| &insertion.factor))
            .collect::<Vec<_>>();
        let mut hedges = port_hedges.clone();
        hedges.extend(absent);
        slots_of(&factor_atoms, &hedges)
    };
    let internal = table
        .iter()
        .filter(|(_, info)| info.source.is_some() && info.target.is_some())
        .map(|(edge, _)| *edge)
        .collect::<BTreeSet<_>>();
    let original_cycles = (
        closed_cycles(&table, &internal, LineKind::Fermion),
        closed_cycles(&table, &internal, LineKind::Ghost),
    );
    let original_cycles = k5_cycles.map_or(original_cycles, |k5| k5.original_cycles);
    let degree = match &frame {
        Frame::IrHard { degree, .. } => u32::try_from(*degree)
            .map_err(|_| Decline::new("taylor", format!("hard Taylor order {degree}")))?,
        // K1 / K2: the kind's own superficial degree; the projector (with its
        // momenta) acts after the step inside vakint
        _ => u32::try_from(site.plan.taylor_order).map_err(|_| {
            Decline::new("taylor", format!("Taylor order {}", site.plan.taylor_order))
        })?,
    };
    let contracted_label = if nodes.is_empty() {
        "none".to_owned()
    } else {
        nodes
            .iter()
            .map(|(_, index)| {
                super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(
                    graph,
                    &region.insertions[*index].support,
                ))
            })
            .collect::<Vec<_>>()
            .join(";")
    };
    let scope = match site.plan.root_boundary {
        Some(_) => "child",
        None => "root",
    };
    // the evaluation path: a child record names the forest of its parents
    // (helper VH round 2 R2-M3)
    let path = super::uncontracted_ledger::current_path();
    let label = match site.ir_hard {
        Some(ir_hard) if matches!(kind, Kind::IrHard | Kind::Quotient) => format!(
            "u7b kind={} graph={} scope={scope}:{} corr={} term={} attempt={} hard={} remaining={} contracted={contracted_label} marked_edge={} omega={} depth={} closure={} path={path} id={id}",
            kind.as_str(),
            graph.name,
            super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(graph, &site.plan.support)),
            ir_hard.correction,
            ir_hard.term,
            ir_hard.attempt,
            ir_hard.hard,
            super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(graph, &region.remaining)),
            usize::from(marked),
            ir_hard.degree,
            ir_hard.depth,
            closure_name(site, kind)
        ),
        _ => format!(
            "u7a kind={} graph={} scope={}:{} term={} remaining={} contracted={contracted_label} marked_edge={} closure={} path={path} id={id}",
            kind.as_str(),
            graph.name,
            kind.as_str(),
            super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(graph, &region.support)),
            if region.insertions.is_empty() {
                "bare".to_owned()
            } else {
                format!("remainder_loops={}", region.loops)
            },
            super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(graph, &region.remaining)),
            usize::from(marked),
            closure_name(site, kind)
        ),
    };
    // K2: every crown leg is a root leg of the child; K3: a root leg of the
    // scope (`role=root`) or a soft line of it (`role=soft`)
    let softs = match &frame {
        Frame::Root { .. } => Vec::new(),
        Frame::Child { .. } => externals
            .iter()
            .enumerate()
            .map(|(j, edge)| SoftLeg {
                external: j + 1,
                edge: *edge,
                root: true,
            })
            .collect(),
        Frame::IrHard { roots, .. } => externals
            .iter()
            .enumerate()
            .map(|(j, edge)| SoftLeg {
                external: j + 1,
                edge: *edge,
                root: roots.contains(edge),
            })
            .collect(),
    };
    // K1 / K2: the reference mass compensated (ChildMass::Reference); K3: an
    // IR hard part is integrated at the fixed reference mass, every order
    // kept, the root's compensation applied by the caller afterwards
    let compensate_mass = !matches!(frame, Frame::IrHard { .. });
    let n_insertions = insertions.len();
    let n_externals = externals.len();
    let mut record = FactorizedNumerator {
        label: label.replace(['\t', '\n', '\r'], " "),
        kind: FactorizedKind::Closure(ClosureSpec {
            edge: usize::from(marked),
            mass_squared: reference.clone(),
            auxiliary_mass_squared: site.auxiliary_mass_squared.clone(),
            power: 1,
            independent_externals: independent,
            taylor: Some(TaylorSpec {
                degree,
                scaled_edges,
                compensate_mass,
                orders: TaylorOrders::All,
            }),
            softs,
            original_cycles: Some(original_cycles),
            depth: Some(site.depth()),
            weights: Vec::new(),
        }),
        dimension: GS.dim,
        loop_edges: loop_edges.iter().map(|edge| Some(*edge)).collect(),
        external_edges: externals.iter().map(|edge| Some(*edge)).collect(),
        edges,
        vertices,
        ports,
        projector,
        prefactor: Prefactor {
            overall: Atom::num(1),
            loop_sign: 1,
            nf_power: 0,
            scalars,
            colour: Atom::num(1),
        },
        colour_branch: None,
        insertions,
        record: None,
    };
    // lane-rows: a row term is vakint's DIRECT kind (the whole remainder at
    // the physical momentum: no closing line, no Taylor step), the
    // projector attached; the weights are the caller's (v3 provenance)
    if physical {
        record.kind = FactorizedKind::Direct;
        record.record = Some(vakint::p_integral::factorized::DirectRecord {
            original_cycles: Some(original_cycles),
            depth: None,
            weights: Vec::new(),
        });
    }
    // lane sites: the single-propagator shape (only the closing line, the
    // former designed `one_loop_tree_cut`) is vakint's one-loop massive
    // tadpole closure (closure/tadpole.rs), a record like any other
    // a pole in ε (or a field not provably regular at ε = 0) outside the
    // insertions is outside the gated grammar: declined before the record is
    // written, so vakint's NotScalar ("a pole in ε outside an insertion")
    // never sees one of our records (the synthetic IRH `hidden` input: ε^-1
    // in a quotient vertex; no production record has one)
    if let Some(detail) = record_eps_pole(&record) {
        return Err(Decline::new("factor_eps_pole", detail));
    }
    // U8 condition (i): a record carrying gammalooprs::uvind (a function head
    // vakint's reader refuses) is the designed decline `uvind_head` before it
    // is written, never error:vakint:<variant>, on EVERY kind built here
    // (root, child, ir-hard and a surrogate's remainders; U8 G-2 dropped the
    // surrogate-only guard)
    if let Some(field) = record_uvind_head(&record) {
        return Err(uvind_head_decline(&field));
    }
    // the writer validates first and returns exactly validation's error: a
    // refusal of vakint's frozen list, matched as from_text's is; `text` is
    // kept for a writer failure on a record that validates; ONE validation
    // for the writer and the token (`ValidatedRecord::write`)
    let (text, record) = write_record(record)?;
    // what vakint's reader returns for `text` (on: the record itself for a
    // fixed point of the reader; check: read back and compared)
    let record = read_back(record, &text, kind, mode, &graph.name, id)?;
    declared_momenta(&record)?;
    Ok(Some(Built {
        record,
        text,
        degree,
        externals: n_externals,
        insertions: n_insertions,
        conserved,
        flavour,
        index_renames,
    }))
}

/// Lane nocontract (lane-onegraph DESIGN §8, marker form of lane-stages/ep):
/// every `(-dot(Q(e,·),Q(e,·))/mu_r^2)^(-m eps)` (m a positive integer) of
/// `atom` becomes `gammalooprs::ep(Q(e, mink(D)), m)`. Nothing else is touched.
pub(super) fn line_weight_markers(atom: &Atom) -> Atom {
    let marker = symbolica::symbol!("gammalooprs::ep");
    let dot = SPENSO_TAG.dot;
    let index_free = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
    atom.replace_map(|view, _, out| {
        let AtomView::Pow(power) = view else { return };
        let (base, exponent) = power.get_base_exp();
        let m = (exponent.to_owned() / -Atom::var(GS.dim_epsilon)).expand();
        let Ok(m) = i64::try_from(m.as_view()) else { return };
        if m < 1 {
            return;
        }
        let mut edge = None;
        base.visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == dot
                && f.get_nargs() == 2
                && let (Some(AtomView::Fun(a)), Some(AtomView::Fun(b))) = (f.iter().next(), f.iter().nth(1))
                && a.get_symbol() == GS.emr_mom
                && b.get_symbol() == GS.emr_mom
                && let (Some(ea), Some(eb)) = (a.iter().next(), b.iter().next())
                && ea == eb
            {
                edge = i64::try_from(ea).ok();
                return false;
            }
            true
        });
        let Some(e) = edge else { return };
        let q = function!(GS.emr_mom, e, &index_free);
        let expected = -function!(dot, &q, &q) / Atom::var(GS.mu_r_sq);
        if !(base.to_owned() / expected).expand().is_one() {
            return;
        }
        **out = function!(marker, q, m);
    })
}

/// lane-rows: the one-loop massless scalar bubble `B` at the external
/// momentum `Q(0)` (the normalisation of a two-point row and of the tagged
/// vertex factor `y = B x − K(B)`), through `terms` Laurent terms, as ONE
/// vakint DIRECT record (two scalar lines, unit factors; nothing is
/// contracted on the GammaLoop side). Memoised per (terms, settings).
pub(super) fn unit_bubble_record(
    vakint: &Vakint,
    settings: &VakintSettings,
    terms: usize,
) -> Result<Atom> {
    // the value and the census of its fill (replayed on every hit, as the
    // counterterm cache does: a served bubble counts what its fill counted, so
    // the plain and the capture leg of one process count the same)
    type Memo = BTreeMap<(usize, String), (Atom, super::strict::OwnedCensus)>;
    static MEMO: std::sync::OnceLock<Mutex<Memo>> = std::sync::OnceLock::new();
    let key = (terms, format!("{:?}|{}|{}", settings.integral_normalization_factor, settings.epsilon_symbol, settings.mu_r_sq_symbol));
    let memo = MEMO.get_or_init(|| Mutex::new(BTreeMap::new()));
    if let Some((value, census)) = memo.lock().unwrap().get(&key) {
        super::strict::replay_owned(census);
        return Ok(value.clone());
    }
    let edge = |id: usize, source: Endpoint, target: Endpoint, hedges: (Option<usize>, Option<usize>), momentum: Vec<i64>| FactorizedEdge {
        id,
        source,
        target,
        source_hedge: hedges.0,
        target_hedge: hedges.1,
        particle: "scalar".to_owned(),
        line: LineKind::Scalar,
        power: 1,
        mass_squared: Atom::Zero,
        momentum,
        factor: Atom::num(1),
    };
    let record = FactorizedNumerator {
        label: "lane-rows unit scalar bubble".to_owned(),
        kind: FactorizedKind::Direct,
        dimension: GS.dim,
        loop_edges: vec![Some(2)],
        external_edges: vec![Some(0)],
        edges: vec![
            edge(0, Endpoint::External, Endpoint::Vertex(1), (None, Some(0)), vec![0, 1]),
            edge(1, Endpoint::Vertex(0), Endpoint::External, (Some(1), None), vec![0, 1]),
            edge(2, Endpoint::Vertex(0), Endpoint::Vertex(1), (Some(2), Some(3)), vec![1, 0]),
            edge(3, Endpoint::Vertex(0), Endpoint::Vertex(1), (Some(4), Some(5)), vec![-1, -1]),
        ],
        vertices: (0..2)
            .map(|id| FactorizedVertex {
                id,
                rule: "bubble".to_owned(),
                factor: Atom::num(1),
            })
            .collect(),
        ports: Vec::new(),
        projector: None,
        prefactor: Prefactor::default(),
        colour_branch: None,
        insertions: Vec::new(),
        record: Some(vakint::p_integral::factorized::DirectRecord {
            original_cycles: Some((0, 0)),
            depth: None,
            weights: Vec::new(),
        }),
    };
    let mut settings = settings.clone();
    settings.number_of_terms_in_epsilon_expansion = i64::try_from(terms)?;
    // census owner `insertion`, as when B was a counterterm-cache fill of the
    // insertion route
    let outer = super::strict::take_owned();
    let value = super::strict::with_owner(super::strict::Owner::Insertion, || {
        idenso::strict::owned_by_vakint(|| {
            vakint::p_integral::factorized::evaluate_factorized_ports(vakint, &settings, &record, &Atom::num(1))
        })
    })
    .map_err(|error| eyre!("the unit scalar bubble record: {error}"));
    let fill = super::strict::take_owned();
    super::strict::replay_owned(&outer);
    super::strict::replay_owned(&fill);
    let value = value?.value;
    memo.lock().unwrap().insert(key, (value.clone(), fill));
    Ok(value)
}

/// lane-rows: the power tag `T` of a row term's analytic line weights.
pub(super) fn row_power() -> Symbol {
    symbolica::symbol!("gammalooprs::row_line_power")
}

/// Every marker `ep(Q(e, mink(D)), m)` of `atom` multiplied by `T^m`
/// ([`row_power`]). Nothing else is touched.
fn tag_line_markers(atom: &Atom) -> Atom {
    let marker = symbolica::symbol!("gammalooprs::ep");
    atom.replace_map(|view, _, out| {
        let AtomView::Fun(f) = view else { return };
        if f.get_symbol() != marker || f.get_nargs() != 2 {
            return;
        }
        let Some(m) = f.iter().nth(1).and_then(|m| i64::try_from(m).ok()) else {
            return;
        };
        **out = view.to_owned() * Atom::var(row_power()).pow(Atom::num(m));
    })
}

/// lane-rows: one term of a two-point row — the bare graph or a forest
/// remainder of `site.term`, at the physical external momentum (massless, no
/// Taylor step), closed by the projector `site.root_closure` (normalisation
/// `site.closed_root`) — as ONE vakint DIRECT record, evaluated by vakint
/// through `terms` Laurent terms. Nothing is contracted on the GammaLoop side.
/// The value is a scalar polynomial in [`row_power`] (the total power of the
/// tagged line weights). A decline or a refusal is an error (no fallback).
pub(super) fn row_record(
    site: &Site<'_>,
    remainder: &RStarIntegrand,
    id: usize,
    terms: usize,
) -> Result<Atom> {
    let started = Instant::now();
    let built = match build(site, remainder, Kind::Insertion, id, Mode::On) {
        Ok(Some(built)) => built,
        Ok(None) => return Ok(Atom::Zero),
        Err(decline) => {
            return Err(eyre!(
                "two-point row term of {} (remainder {}): record declined {}: {}",
                site.graph.name,
                super::plan::join_edge_ids(&super::plan::uv_child_edge_ids(
                    site.graph,
                    &site.term.remainder.remaining
                )),
                decline.code,
                decline.detail
            ));
        }
    };
    let build_seconds = started.elapsed().as_secs_f64();
    let mut settings = site.settings.clone();
    settings.number_of_terms_in_epsilon_expansion = i64::try_from(terms)?;
    let prefactor = built.record.prefactor.total();
    let counted = vakint::timing::Snapshot::now();
    let evaluated = idenso::strict::owned_by_vakint(|| {
        vakint::p_integral::factorized::evaluate_factorized_ports(
            site.vakint,
            &settings,
            built.record.record(),
            &prefactor,
        )
    })
    .map_err(|error| {
        eyre!(
            "two-point row term of {}: vakint refused the record: {error}\n{}",
            site.graph.name,
            built.text
        )
    })?;
    let shape = record_value_shape(&evaluated.value);
    super::strict::route(&format!("record_value:{shape}"));
    if shape != "scalar" {
        return Err(eyre!(
            "two-point row term of {}: vakint's value is {shape}, not a scalar (the projector must close every port)",
            site.graph.name
        ));
    }
    let mut value = evaluated.value;
    for (original, placeholder) in &built.flavour {
        value = value.replace(Atom::var(*placeholder)).with(Atom::var(*original));
    }
    for (original, renamed) in &built.index_renames {
        value = value.replace(renamed.clone()).with(original.clone());
    }
    let delta = counted.elapsed();
    if vakint::timing::record_log_enabled() {
        eprintln!(
            "{}",
            vakint::timing::record_line(
                Kind::Insertion.as_str(),
                &built.record.label,
                site.term.remainder.loops,
                Some(i64::try_from(terms)?),
                None,
                &delta,
                evaluated.evaluate_seconds,
                built.text.len(),
            )
        );
    }
    eprintln!(
        "ROW_RECORD graph={} id={id} loops={} terms={terms} insertions={} build_s={build_seconds:.3} wall_s={:.3}{}",
        site.graph.name,
        site.term.remainder.loops,
        built.insertions,
        started.elapsed().as_secs_f64(),
        delta.fields()
    );
    Ok(value)
}

/// The shape of a record value (census): `dummy` when it holds vakint's
/// backend dummy index or a slot index twice (a contraction left for the
/// reassembly), `open` when it has free slots, `scalar` otherwise. A slot
/// inside the base of a power counts as repeated (review 12 finding 7: the
/// canonical form of two equal indexed momenta `Q(e, mink(D, a))²` is a
/// power, which the visitor sees once; it needs a contraction).
pub(super) fn record_value_shape(value: &Atom) -> &'static str {
    let dummy_symbol = vakint::symbols::S.dot_dummy_ind(Atom::num(0));
    let dummy_head = match dummy_symbol.as_view() {
        AtomView::Fun(f) => Some(f.get_symbol()),
        _ => None,
    };
    let mink = symbolica::symbol!("spenso::mink");
    let bis = symbolica::symbol!("spenso::bis");
    let mut counts = BTreeMap::<String, usize>::new();
    let mut dummy = false;
    // per summand: a repeated slot inside one term is a contraction
    let terms = match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ => vec![value.clone()],
    };
    let mut open = false;
    for term in &terms {
        counts.clear();
        term.as_view().visitor(&mut |view| {
            if let AtomView::Pow(power) = view {
                let (base, _) = power.get_base_exp();
                let mut slot_in_base = false;
                base.visitor(&mut |inner| {
                    if let AtomView::Fun(f) = inner
                        && (f.get_symbol() == mink || f.get_symbol() == bis)
                        && f.get_nargs() == 2
                    {
                        slot_in_base = true;
                    }
                    !slot_in_base
                });
                if slot_in_base {
                    dummy = true;
                }
            }
            if let AtomView::Fun(f) = view {
                if Some(f.get_symbol()) == dummy_head {
                    dummy = true;
                }
                if (f.get_symbol() == mink || f.get_symbol() == bis) && f.get_nargs() == 2 {
                    *counts.entry(view.to_canonical_string()).or_default() += 1;
                    return false;
                }
            }
            true
        });
        if counts.values().any(|n| *n > 1) {
            dummy = true;
        }
        if !counts.is_empty() {
            open = true;
        }
    }
    if dummy {
        "dummy"
    } else if open {
        "open"
    } else {
        "scalar"
    }
}

#[cfg(test)]
mod record_value_shape_tests {
    use super::record_value_shape;
    use symbolica::{
        atom::{Atom, AtomCore},
        function, symbol,
    };

    fn slotted(momentum: i64, index: &str) -> Atom {
        let slot = function!(symbol!("spenso::mink"), Atom::var(symbol!("D")), Atom::var(symbol!(index)));
        function!(symbol!("test_shape::Q"), Atom::num(momentum), slot)
    }

    /// Review 12 finding 7: a power of an indexed momentum is a contraction
    /// (`dummy`), as the same index written twice is; free slots are `open`.
    #[test]
    fn a_power_of_an_indexed_slot_is_a_contraction() {
        let square = slotted(1, "a").pow(Atom::num(2));
        assert_eq!(record_value_shape(&square), "dummy");
        assert_eq!(record_value_shape(&(&square * Atom::var(symbol!("x")) + Atom::num(3))), "dummy");
        assert_eq!(record_value_shape(&(slotted(1, "a") * slotted(2, "a"))), "dummy");
        assert_eq!(record_value_shape(&(slotted(1, "a") * slotted(2, "b"))), "open");
        assert_eq!(record_value_shape(&slotted(1, "a")), "open");
        let scalar = Atom::var(symbol!("x")).pow(Atom::num(2)) + Atom::num(1);
        assert_eq!(record_value_shape(&scalar), "scalar");
    }
}

/// The opaque record name of a flavour symbol (see [`rename_flavour`]).
fn flavour_placeholder(index: usize) -> Symbol {
    symbolica::symbol!(&format!("gammalooprs::skeleton_flavour_{index}"))
}

/// Rename every flavour symbol (`nf`, `<ns>::nf`) of the record's factors and
/// insertions to [`flavour_placeholder`]s; the pairs `(original, placeholder)`.
fn rename_flavour(
    edges: &mut [FactorizedEdge],
    vertices: &mut [FactorizedVertex],
    insertions: &mut [Insertion],
) -> Vec<(Symbol, Symbol)> {
    let mut found = BTreeSet::<String>::new();
    let mut symbols = Vec::<Symbol>::new();
    {
        let mut visit = |atom: &Atom| {
            atom.as_view().visitor(&mut |part| {
                if let AtomView::Var(v) = part {
                    let symbol = v.get_symbol();
                    let name = symbol.get_name().to_owned();
                    if (name == "nf" || name.ends_with("::nf")) && found.insert(name) {
                        symbols.push(v.get_symbol());
                    }
                }
                true
            });
        };
        edges.iter().for_each(|e| visit(&e.factor));
        vertices.iter().for_each(|v| visit(&v.factor));
        insertions.iter().for_each(|i| {
            visit(&i.factor);
            visit(&i.coefficient);
        });
    }
    let pairs = symbols
        .into_iter()
        .enumerate()
        .map(|(i, s)| (s, flavour_placeholder(i)))
        .collect::<Vec<_>>();
    let rename = |atom: &Atom| {
        let mut out = atom.clone();
        for (from, to) in &pairs {
            out = out.replace(Atom::var(*from)).with(Atom::var(*to));
        }
        out
    };
    if !pairs.is_empty() {
        edges.iter_mut().for_each(|e| e.factor = rename(&e.factor));
        vertices.iter_mut().for_each(|v| v.factor = rename(&v.factor));
        insertions.iter_mut().for_each(|i| {
            i.factor = rename(&i.factor);
            i.coefficient = rename(&i.coefficient);
        });
    }
    pairs
}
