//! The frozen M1 API of the vakint stage split (A1 of the stage design),
//! checked from outside the crate: every M1 item is named through
//! `vakint::stages`, every non-generic M1 function is pinned by coercion to
//! an explicit `fn` pointer type, and the generic ones are type-checked in a
//! closure that never runs. A signature change fails to compile here; a
//! change needs a dated entry in the design's "M1 API changes".
//!
//! One small staged chain also runs end to end through the public API and
//! the capture files, against the inline entry point.

#![allow(clippy::type_complexity)]

use std::collections::BTreeMap;
use std::path::Path;

use symbolica::atom::{Atom, AtomCore, Symbol};
use symbolica::domains::rational::Rational;
use vakint::p_integral::{
    BoundaryOptions, BoundaryStats, DirectClosureInput, LoweredClosure, MassiveClosure,
    RemainderBoundary,
};
use vakint::stages::{
    self, Accounting, BucketOutput, BucketStats, CaptureSize, Coefficient, Disposition,
    EpsilonTarget, FinalizeOptions, FinalizeStats, Finalizer, InputPath, IntegralKey, LowerOptions,
    LowerStats, LoweredCapture, LoweredRow, MergeReport, Outcome, PresentationId, ReduceOptions,
    ReduceStats, ReducedCapture, ReducedChannel, ReducedEntry, ReducedTerm, ReducedTerminal,
    Remnant, RemnantPolicy, RemnantReason, ResourceRecord, RustRedChannelInputs,
    RustRedRequestStats, STAGE_SEMANTICS, SeriesCapture, SpectatorPart, StageError, StageHeader,
    StageInput, TerminalContext, ZeroReason,
};
use vakint::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, Vakint, VakintError, VakintSettings,
};

type Lowered = Result<(LoweredCapture, LowerStats), StageError>;

#[test]
fn m1_signatures_are_frozen() {
    // Stage functions.
    let _: fn(&Vakint, &VakintSettings, StageInput<'_>, &LowerOptions) -> Lowered = stages::lower;
    let _: fn(
        &Vakint,
        &VakintSettings,
        &LoweredCapture,
        &ReduceOptions,
    ) -> Result<(ReducedCapture, ReduceStats), StageError> = stages::reduce;
    let _: fn(
        &Vakint,
        &VakintSettings,
        &ReducedCapture,
        &FinalizeOptions,
    ) -> Result<(SeriesCapture, FinalizeStats), StageError> = stages::finalize;
    let _: fn(&Vakint, &VakintSettings, &LoweredCapture) -> Result<Atom, StageError> =
        stages::evaluate;
    let _: fn(
        &Vakint,
        &VakintSettings,
        &Path,
        &Path,
        &str,
        &ReduceOptions,
        &FinalizeOptions,
    ) -> Result<BucketStats, StageError> = stages::run_bucket_directory;
    // Addition after M1 (sink lane S1): the staged entries' preconditions,
    // for a start-up check.
    let _: fn(&VakintSettings) -> Result<(), StageError> = stages::check_preconditions;
    // Twins next to the controls.
    let _: fn(
        &RemainderBoundary,
        &Vakint,
        &VakintSettings,
        BoundaryOptions,
        &LowerOptions,
    ) -> Lowered = RemainderBoundary::lower_staged;
    let _: fn(
        &Vakint,
        &VakintSettings,
        &[(MassiveClosure, DirectClosureInput)],
        &LowerOptions,
    ) -> Lowered = MassiveClosure::lower_direct_staged;
    let _: fn(&Vakint, &VakintSettings, &[(MassiveClosure, Atom)], &LowerOptions) -> Lowered =
        MassiveClosure::lower_batch_staged;
    let _: fn(LoweredClosure, &Vakint, &VakintSettings) -> Result<LoweredCapture, StageError> =
        LoweredClosure::into_capture;
    // Policy and options.
    let _: fn() -> RemnantPolicy = RemnantPolicy::evaluate_all;
    let _: fn() -> RemnantPolicy = RemnantPolicy::capture_only;
    let _: fn(RemnantPolicy, RemnantReason) -> RemnantPolicy = RemnantPolicy::allowing;
    let _: fn(&RemnantPolicy, RemnantReason) -> bool = RemnantPolicy::allows;
    let _: fn(i64) -> FinalizeOptions = FinalizeOptions::new;
    // Header.
    let _: fn(&Vakint, &VakintSettings) -> Result<StageHeader, StageError> = StageHeader::of;
    let _: fn(&StageHeader, &StageHeader) -> Result<(), StageError> = StageHeader::check_compatible;
    let _: fn(&StageHeader) -> &str = StageHeader::library;
    let _: fn(&StageHeader) -> &BTreeMap<String, String> = StageHeader::provenance;
    let _: fn(&StageHeader, &VakintSettings) -> Result<VakintSettings, StageError> =
        StageHeader::bucket_settings;
    // Capture 1.
    let _: fn(&LoweredCapture) -> &StageHeader = LoweredCapture::header;
    let _: fn(&LoweredCapture) -> &Remnant = LoweredCapture::remnant;
    let _: fn(&LoweredCapture) -> CaptureSize = LoweredCapture::size;
    let _: fn(&LoweredCapture) -> bool = LoweredCapture::is_empty;
    let _: fn(&LoweredCapture) -> String = LoweredCapture::fingerprint;
    let _: fn(&LoweredCapture) -> Option<i64> = LoweredCapture::exact_through_bound;
    let _: fn(&LoweredCapture, &Vakint) -> Result<Vec<RustRedChannelInputs>, StageError> =
        LoweredCapture::rustred_inputs;
    // Added after the freeze (design "M1 API changes", 2026-11-26).
    let _: fn(
        &LoweredCapture,
        &Vakint,
        &VakintSettings,
    ) -> Result<Vec<RustRedChannelInputs>, StageError> = LoweredCapture::rustred_inputs_with;
    let _: fn(&SeriesCapture) -> bool = SeriesCapture::is_laurent;
    let _: fn(&StageHeader) -> &str = StageHeader::remnant_mode;
    let _: fn(&LoweredCapture) -> String = LoweredCapture::write_text;
    let _: fn(&Vakint, &str) -> Result<LoweredCapture, StageError> = LoweredCapture::read_text;
    let _: fn(&mut LoweredCapture, LoweredCapture) -> Result<MergeReport, StageError> =
        LoweredCapture::absorb;
    let _: fn(&mut LoweredCapture, &Rational) -> Result<(), StageError> = LoweredCapture::scale;
    let _: fn(&mut LoweredCapture, &Atom, &Atom) -> Result<(), StageError> =
        LoweredCapture::rename_head;
    let _: fn(LoweredCapture, &[Symbol]) -> Result<Vec<SpectatorPart>, StageError> =
        LoweredCapture::partition_spectators;
    // Capture 2.
    let _: fn(&ReducedCapture) -> &StageHeader = ReducedCapture::header;
    let _: fn(&ReducedCapture) -> &[ReducedEntry] = ReducedCapture::entries;
    let _: fn(&ReducedCapture) -> &Remnant = ReducedCapture::remnant;
    let _: fn(&ReducedCapture) -> String = ReducedCapture::fingerprint;
    let _: fn(&mut ReducedCapture, ReducedCapture) -> Result<(), StageError> =
        ReducedCapture::absorb;
    // Capture 3.
    let _: fn(&SeriesCapture) -> &StageHeader = SeriesCapture::header;
    let _: fn(&SeriesCapture) -> Atom = SeriesCapture::to_atom;
    let _: fn(&SeriesCapture) -> String = SeriesCapture::digest;
    let _: fn(StageHeader, &Atom, Symbol, i64) -> Result<SeriesCapture, StageError> =
        SeriesCapture::from_atom;
    let _: fn(&mut SeriesCapture, &SeriesCapture) -> Result<(), StageError> = SeriesCapture::add;
    let _: fn(&SeriesCapture, i64) -> SeriesCapture = SeriesCapture::truncated;
    let _: fn(&SeriesCapture) -> String = SeriesCapture::write_text;
    let _: fn(&str) -> Result<SeriesCapture, StageError> = SeriesCapture::read_text;
    // Errors convert both ways.
    let _: fn(StageError) -> VakintError = VakintError::from;
    let _: fn(VakintError) -> StageError = StageError::from;
    assert_eq!(STAGE_SEMANTICS, "vakint.p-stages.semantics.1");

    // The generic functions and the row iterator, type-checked only.
    let _generic = |vakint: &Vakint,
                    settings: &VakintSettings,
                    capture: LoweredCapture,
                    reduced: ReducedCapture|
     -> Result<(), StageError> {
        let rows: Vec<LoweredRow<'_>> = capture.rows().collect();
        drop(rows);
        let mut bytes: Vec<u8> = Vec::new();
        capture.write(&mut bytes)?;
        let _: LoweredCapture = LoweredCapture::read(vakint, &mut bytes.as_slice())?;
        reduced.write(&mut bytes)?;
        let _: ReducedCapture = ReducedCapture::read(vakint, &mut bytes.as_slice())?;
        let _: (LoweredCapture, MergeReport) = LoweredCapture::merge_all(vec![capture.clone()])?;
        let _: BucketOutput = stages::reduce_and_finalize_bucket(
            vakint,
            settings,
            vec![Ok(capture)],
            &ReduceOptions::default(),
            &FinalizeOptions::new(-1),
        )?;
        Ok(())
    };
}

/// The public fields of the M1 types, with their types.
#[allow(dead_code, clippy::too_many_arguments)]
fn m1_fields(
    error: StageError,
    disposition: Disposition,
    accounting: Accounting,
    lower: LowerOptions,
    finalize: FinalizeOptions,
    resources: ResourceRecord,
    lower_stats: LowerStats,
    request: RustRedRequestStats,
    reduce_stats: ReduceStats,
    finalize_stats: FinalizeStats,
    bucket: BucketStats,
    context: TerminalContext,
    remnant: Remnant,
    size: CaptureSize,
    inputs: RustRedChannelInputs,
    part: SpectatorPart,
    merge: MergeReport,
    term: ReducedTerm,
    channel: ReducedChannel,
    entry: ReducedEntry,
    series: SeriesCapture,
    output: BucketOutput,
    row: LoweredRow<'_>,
) {
    match error {
        StageError::Incompatible { field, left, right } => {
            let _: (&'static str, String, String) = (field, left, right);
        }
        StageError::DepthBelowRequired {
            required,
            exact_through,
        } => {
            let _: (i64, i64) = (required, exact_through);
        }
        StageError::NotCapturable { disposition } => {
            let _: Disposition = disposition;
        }
        StageError::Precondition(text) | StageError::Invalid(text) => {
            let _: String = text;
        }
        StageError::Damaged { location, detail } => {
            let _: (String, String) = (location, detail);
        }
        StageError::Vakint(error) => {
            let _: VakintError = error;
        }
        _ => {}
    }
    let Disposition {
        origin,
        path,
        outcome,
        via_ordinary,
        detail,
    } = disposition;
    let _: (String, InputPath, Outcome, Option<String>, String) =
        (origin, path, outcome, via_ordinary, detail);
    let InputPath {
        input,
        part: leaf,
        term: index,
    } = path;
    let _: (u32, Option<u32>, Option<u32>) = (input, leaf, index);
    match outcome {
        Outcome::Rows => {}
        Outcome::Remnant(reason) => {
            let _: RemnantReason = reason;
            let _ = matches!(
                reason,
                RemnantReason::Local | RemnantReason::Forcer | RemnantReason::Analytic
            );
        }
        Outcome::Zero(reason) => {
            let _ = matches!(
                reason,
                ZeroReason::ZeroInput | ZeroReason::Scaleless | ZeroReason::EmptyForcerInput
            );
        }
        _ => {}
    }
    let _: [usize; 6] = [
        accounting.inputs,
        accounting.leaves,
        accounting.rows,
        accounting.remnant,
        accounting.zero,
        accounting.via_ordinary,
    ];
    let _: (RemnantPolicy, String, BTreeMap<String, String>) =
        (lower.remnant, lower.origin, lower.provenance);
    let _: (i64, EpsilonTarget) = (finalize.required_order, finalize.target);
    let _ = matches!(
        finalize.target,
        EpsilonTarget::AsCaptured | EpsilonTarget::AbsoluteOrder(_)
    );
    let _: (
        f64,
        Option<f64>,
        Option<f64>,
        Option<u64>,
        Option<u64>,
        Option<u64>,
    ) = (
        resources.wall_seconds,
        resources.thread_cpu_seconds,
        resources.process_cpu_seconds,
        resources.peak_rss_before_bytes,
        resources.peak_rss_after_bytes,
        resources.rss_after_bytes,
    );
    let _: (
        ResourceRecord,
        [usize; 5],
        Accounting,
        BTreeMap<RemnantReason, usize>,
        f64,
        Vec<Disposition>,
        Option<BoundaryStats>,
    ) = (
        lower_stats.resources,
        [
            lower_stats.contexts,
            lower_stats.channels,
            lower_stats.bases,
            lower_stats.rows,
            lower_stats.propagator_requests,
        ],
        lower_stats.accounting,
        lower_stats.remnant_counts,
        lower_stats.remnant_seconds,
        lower_stats.dispositions,
        lower_stats.boundary,
    );
    let _: (usize, usize, i64, [usize; 3], f64, String) = (
        request.context,
        request.loops,
        request.scale_power,
        [
            request.input_pairs,
            request.output_terms,
            request.nonzero_conditions,
        ],
        request.seconds,
        request.digest,
    );
    let _: [usize; 11] = [
        request.cache_hits,
        request.rule_applications,
        request.coalescing_additions,
        request.cached_integrals,
        request.cached_coefficient_terms,
        request.cached_coefficient_bytes,
        request.completed_phases,
        request.total_phases,
        request.input_keys,
        request.peak_frontier_keys,
        request.terminal_keys,
    ];
    let _: (usize, [u64; 4]) = (
        request.outside_certified,
        [
            request.relation_shipped_hits,
            request.relation_cache_hits,
            request.relation_misses,
            request.relation_inserts,
        ],
    );
    let _: (
        ResourceRecord,
        [usize; 7],
        f64,
        f64,
        Vec<RustRedRequestStats>,
    ) = (
        reduce_stats.resources,
        [
            reduce_stats.contexts,
            reduce_stats.channels,
            reduce_stats.empty_channels,
            reduce_stats.requests,
            reduce_stats.input_pairs,
            reduce_stats.output_terms,
            reduce_stats.remnant_dispositions,
        ],
        reduce_stats.prepare_seconds,
        reduce_stats.library_seconds,
        reduce_stats.per_request,
    );
    let _: (ResourceRecord, [usize; 5], i64, i64, f64) = (
        finalize_stats.resources,
        [
            finalize_stats.contexts,
            finalize_stats.entries,
            finalize_stats.finalize_calls,
            finalize_stats.output_terms,
            finalize_stats.remnant_dispositions,
        ],
        finalize_stats.exact_through,
        finalize_stats.required_order,
        finalize_stats.render_seconds,
    );
    let _: (
        String,
        usize,
        MergeReport,
        ResourceRecord,
        CaptureSize,
        ReduceStats,
        FinalizeStats,
        ResourceRecord,
        String,
        String,
    ) = (
        bucket.schema,
        bucket.captures,
        bucket.merge,
        bucket.merge_resources,
        bucket.lowered,
        bucket.reduce,
        bucket.finalize,
        bucket.resources,
        bucket.reduced_fingerprint,
        bucket.series_digest,
    );
    match context.finalizer {
        Finalizer::Closure {
            momentum,
            mass_squared,
            power,
        } => {
            let _: (Atom, Atom, i64) = (momentum, mass_squared, power);
        }
        Finalizer::Plain => {}
        _ => {}
    }
    let _: (Atom, Option<u32>, u32, i64) = (
        context.head,
        context.cut_loops,
        context.eps_power,
        context.radial_shift,
    );
    let _: (
        Atom,
        Option<i64>,
        BTreeMap<RemnantReason, usize>,
        Vec<Disposition>,
    ) = (
        remnant.value,
        remnant.exact_through,
        remnant.counts,
        remnant.dispositions,
    );
    let _: [usize; 5] = [
        size.contexts,
        size.channels,
        size.bases,
        size.rows,
        size.dispositions,
    ];
    let _: (
        TerminalContext,
        usize,
        Atom,
        i64,
        Atom,
        Vec<(PresentationId, IntegralKey, Coefficient)>,
    ) = (
        inputs.context,
        inputs.loops,
        inputs.head,
        inputs.scale_power,
        inputs.spectator,
        inputs.inputs,
    );
    let _: (Vec<i32>, Atom, LoweredCapture) = (part.exponents, part.monomial, part.capture);
    let _: [usize; 6] = [
        merge.rows_in,
        merge.rows_out,
        merge.cancelled,
        merge.depth_lowered,
        merge.contexts_only_left,
        merge.contexts_only_right,
    ];
    match &term.terminal {
        ReducedTerminal::Unit => {}
        ReducedTerminal::Master(name) => {
            let _: &String = name;
        }
        ReducedTerminal::Residual {
            node,
            powers,
            boxed,
            retained,
        } => {
            let _: (&String, &Vec<i64>, &bool, &Option<String>) = (node, powers, boxed, retained);
        }
        _ => {}
    }
    let _: (Vec<(i8, i16)>, Coefficient) = (term.tag, term.coefficient);
    let _: (
        Vec<ReducedTerm>,
        Vec<Coefficient>,
        std::collections::BTreeSet<String>,
        String,
    ) = (
        channel.terms,
        channel.nonzero_conditions,
        channel.integrals,
        channel.digest,
    );
    let _: (TerminalContext, usize, Atom, i64, Atom, ReducedChannel) = (
        entry.context,
        entry.loops,
        entry.head,
        entry.scale_power,
        entry.spectator,
        entry.channel,
    );
    let _: (Symbol, i64, Vec<Atom>, i64) = (
        series.epsilon,
        series.valuation,
        series.coefficients,
        series.exact_through,
    );
    let _: (ReducedCapture, SeriesCapture, BucketStats) =
        (output.reduced, output.series, output.stats);
    let _: (
        &TerminalContext,
        i64,
        usize,
        i64,
        &Atom,
        &Atom,
        u32,
        &'static str,
        &[i64],
        &Rational,
    ) = (
        row.context,
        row.epsilon_terms,
        row.loops,
        row.scale_power,
        row.spectator,
        row.basis,
        row.presentation,
        row.family,
        row.powers,
        row.value,
    );
    match StageInput::Closures(&[]) {
        StageInput::Boundary(boundary, options) => {
            let _: (&RemainderBoundary, BoundaryOptions) = (boundary, options);
        }
        StageInput::Direct(inputs) => {
            let _: &[(MassiveClosure, DirectClosureInput)] = inputs;
        }
        StageInput::Closures(inputs) => {
            let _: &[(MassiveClosure, Atom)] = inputs;
        }
        _ => {}
    }
}

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vakint::vakint_parse!(text).unwrap()
}

/// A small staged chain through the public API and the capture files, EQ
/// the inline entry point.
#[test]
fn m1_chain_runs_from_outside_the_crate() {
    let vakint = Vakint::new().unwrap();
    let settings = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD,
        number_of_terms_in_epsilon_expansion: 4,
        use_dot_product_notation: true,
        n_cores: 1,
        ..VakintSettings::default()
    };
    let closure = MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("mass_squared"),
        power: 2,
    };
    let input = DirectClosureInput {
        topology: parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))"),
        routing: vec![
            (parse("k(1)"), parse("k(1)")),
            (parse("p(1)"), parse("p(1)")),
        ],
        numerator: parse("dot(k(1),p(1))^2"),
    };
    let inputs = vec![(closure, input)];
    let control = MassiveClosure::evaluate_direct_batch(&vakint, &settings, &inputs)
        .unwrap()
        .into_iter()
        .fold(Atom::Zero, |total, value| total + value)
        .expand();
    let mut options = LowerOptions::default();
    options.origin = "m1 api".into();
    options.remnant = RemnantPolicy::capture_only();
    let (capture, stats) =
        stages::lower(&vakint, &settings, StageInput::Direct(&inputs), &options).unwrap();
    assert_eq!(stats.accounting.rows, 1);
    let mut bytes = Vec::new();
    capture.write(&mut bytes).unwrap();
    let capture = LoweredCapture::read(&vakint, &mut bytes.as_slice()).unwrap();
    let bound = capture.exact_through_bound().unwrap();
    let output = stages::reduce_and_finalize_bucket(
        &vakint,
        &settings,
        [Ok(capture)],
        &ReduceOptions::default(),
        &FinalizeOptions::new(bound),
    )
    .unwrap();
    let mut reduced = Vec::new();
    output.reduced.write(&mut reduced).unwrap();
    let reduced = ReducedCapture::read(&vakint, &mut reduced.as_slice()).unwrap();
    assert_eq!(reduced.fingerprint(), output.stats.reduced_fingerprint);
    let series = SeriesCapture::read_text(&output.series.write_text()).unwrap();
    let difference = (&control - &series.to_atom()).expand();
    assert!(
        difference.is_zero(),
        "control {control} staged {}",
        series.to_atom()
    );
    assert_eq!(
        control.to_canonical_string(),
        series.to_atom().expand().to_canonical_string()
    );
    let json = serde_json::to_string(&output.stats).unwrap();
    let back: BucketStats = serde_json::from_str(&json).unwrap();
    assert_eq!(back.series_digest, series.digest());
}
