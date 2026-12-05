//! BOUND (the in-process memory bound of the p requests) with isolation, run
//! for real: outside vakint's unit tests, in a test binary of ONE test (one
//! thread at work, `p_request_concurrency` at its default), a bounded stage
//! d) with `RustRedPMemoryBound::with_isolation(true)` and one key per chunk
//! runs its chunks in forked child processes (their page faults appear in
//! `RUSAGE_CHILDREN` only when children ran and were reaped), and its
//! reduced capture has the terms of the unbounded one, each entry's nonzero
//! conditions a superset of the unbounded entry's.

use symbolica::atom::Atom;
use vakint::p_integral::{DirectClosureInput, MassiveClosure};
use vakint::stages::{self, LowerOptions, ReduceOptions, RemnantPolicy, StageInput};
use vakint::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, RustRedPMemoryBound, Vakint, VakintSettings,
};

const BUBBLE: &str = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";
const KITE: &str = "topo(prop(1,edge(2,4),k(1),0,1)*prop(2,edge(3,4),k(2),0,1)*prop(3,edge(4,1),k(1)+k(2),0,1)*prop(4,edge(3,2),k(1)+p(1),0,1)*prop(5,edge(1,3),k(1)+k(2)+p(1),0,1))";

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vakint::vakint_parse!(text).unwrap()
}

fn input(
    topology: &str,
    numerator: &str,
    loops: usize,
    power: i64,
    mass: &str,
) -> (MassiveClosure, DirectClosureInput) {
    let mut routing = (1..=loops)
        .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
        .collect::<Vec<_>>();
    routing.push((parse("p(1)"), parse("p(1)")));
    (
        MassiveClosure {
            momentum: parse("p(1)"),
            mass_squared: parse(mass),
            power,
        },
        DirectClosureInput {
            topology: parse(topology),
            routing,
            numerator: parse(numerator),
        },
    )
}

/// Minor page faults of this process's reaped children.
fn children_minor_faults() -> i64 {
    let mut usage: libc::rusage = unsafe { std::mem::zeroed() };
    assert_eq!(
        unsafe { libc::getrusage(libc::RUSAGE_CHILDREN, &mut usage) },
        0
    );
    usage.ru_minflt as i64
}

#[test]
fn a_bound_with_isolation_runs_its_chunks_in_forked_children() {
    let vakint = Vakint::new().unwrap();
    let settings = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: 5,
        use_dot_product_notation: true,
        n_cores: 1,
        ..VakintSettings::default()
    };
    assert_eq!(settings.p_request_concurrency.max_in_flight, 1);
    let inputs = vec![
        input(BUBBLE, "dot(k(1),p(1))^2", 1, 2, "vkforka"),
        input(BUBBLE, "dot(k(1),k(1))*dot(k(1),p(1))", 1, 3, "vkforka"),
        input(KITE, "dot(k(1),p(1))*dot(k(2),k(2))", 2, 1, "vkforkb"),
    ];
    let mut options = LowerOptions::default();
    options.origin = "bound fork test".into();
    options.remnant = RemnantPolicy::capture_only();
    let (capture, _) =
        stages::lower(&vakint, &settings, StageInput::Direct(&inputs), &options).unwrap();
    let (plain, _) =
        stages::reduce(&vakint, &settings, &capture, &ReduceOptions::default()).unwrap();
    let mut bounded = settings.clone();
    bounded.rustred_p_sweep.memory_bound = Some(
        RustRedPMemoryBound::from_gib(4096.0)
            .with_max_keys(1)
            .with_isolation(true),
    );
    let before = children_minor_faults();
    let (forked, _) =
        stages::reduce(&vakint, &bounded, &capture, &ReduceOptions::default()).unwrap();
    let after = children_minor_faults();
    assert!(
        after > before,
        "no forked child ran a chunk (minor faults of reaped children {before} -> {after})"
    );
    let (ours, theirs) = (forked.entries(), plain.entries());
    assert_eq!(ours.len(), theirs.len());
    for (a, b) in ours.iter().zip(theirs) {
        assert_eq!(a.channel.terms, b.channel.terms);
        assert!(
            b.channel
                .nonzero_conditions
                .iter()
                .all(|guard| a.channel.nonzero_conditions.contains(guard)),
            "the conditions of a split result are a superset"
        );
    }
}
