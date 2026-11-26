//! Reciprocal line squares in p-integral numerators (`p_integral::reciprocal`)
//! against explicitly raised requests, on reduced and finalized RustRed values
//! (the built-in one- to three-loop p library, exact arithmetic of the
//! reduction, symbolic masters): the propagator-power convention, the
//! reporters' focused P3L_BE case, mixed shift vectors, sums of momenta,
//! zero-power lines, cancelling numerator factors, squares, refusals, ε- and
//! symbol-dependent spectators and the invariance under clearing a
//! denominator. Every comparison is an exact zero of the expanded difference.

use std::collections::BTreeMap;

use symbolica::atom::{Atom, AtomCore};
use symbolica::function;

use super::RustRedMasterMode;
use super::p_integral::{finalize_reduced, fold_requests, reduce_requests};
use crate::p_integral::reciprocal::{absorb, has_reciprocal_loop_factor};
use crate::p_integral::{P_FAMILIES, PFamilyData, PropagatorRequest, parts};
use crate::symbols::S;
use crate::utils::vakint_macros::vk_parse;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions, Vakint,
    VakintSettings,
};

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

fn family(name: &str) -> &'static PFamilyData {
    P_FAMILIES.iter().find(|f| f.name == name).unwrap()
}

/// The built-in p library (one to three loops), or the scope 1-4 package
/// named by `VAKINT_TEST_P_LIBRARY_1_4`.
fn engine() -> Vakint {
    let mut engine = Vakint::new().unwrap();
    if let Some(directory) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4") {
        let library = rustred_app::propagator::load_p_library(
            rustred_app::propagator::PLibrarySource::Directory(directory.into()),
            &rustred_app::propagator::PLibraryOptions {
                verify_descent: false,
            },
        )
        .unwrap();
        engine.inject_p_library(library).unwrap();
    }
    engine
}

const MODE: RustRedMasterMode = RustRedMasterMode::Symbolic;

fn settings() -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { master_mode: MODE },
        )]),
        form_exe_path: "/rustred-p-integrals-must-not-call-form".into(),
        integral_normalization_factor: LoopNormalizationFactor::GScheme,
        number_of_terms_in_epsilon_expansion: 5,
        run_time_decimal_precision: 40,
        use_dot_product_notation: true,
        n_cores: 1,
        ..VakintSettings::default()
    }
}

/// A request owning its powers and numerator.
#[derive(Clone)]
struct Owned {
    family: &'static PFamilyData,
    powers: Vec<i64>,
    numerator: Atom,
    external: Atom,
}

impl Owned {
    fn new(family_name: &str, powers: &[i64], numerator: &str, external: &str) -> Self {
        Self {
            family: family(family_name),
            powers: powers.to_vec(),
            numerator: parse(numerator),
            external: parse(external),
        }
    }

    fn request(&self) -> PropagatorRequest<'_> {
        PropagatorRequest {
            family: self.family,
            powers: &self.powers,
            canonical_numerator: self.numerator.as_view(),
            external: self.external.clone(),
        }
    }
}

/// The reduced values by (loops, head), each `reduced·spectator` times the
/// `(Q^2)^w = (-dot(head,head))^w` of its scale power `w` (the factor the
/// finalizer applies: a loop-free `dot(head,head)` of the numerator moves a
/// term between scale powers), and the finalized value of a batch.
fn values(
    engine: &Vakint,
    settings: &VakintSettings,
    requests: &[Owned],
) -> (BTreeMap<String, Atom>, Atom) {
    let requests = requests.iter().map(Owned::request).collect::<Vec<_>>();
    let reduced = reduce_requests(engine, settings, &requests, None).unwrap();
    let mut by_scale = BTreeMap::<String, Atom>::new();
    for ((loops, head), list) in &reduced {
        let q2 = -function!(S.dot, head, head);
        for value in list {
            *by_scale.entry(format!("{loops} {head}")).or_default() +=
                value.value().into_owned() * q2.pow(Atom::num(value.scale_power));
        }
    }
    let finalized = finalize_reduced(engine, settings, reduced, &BTreeMap::new(), MODE).unwrap();
    (by_scale, finalized)
}

fn is_exact_zero(difference: Atom) -> bool {
    let difference = difference.expand();
    difference.is_zero() || difference.together().expand().is_zero()
}

/// The reduced values (per scale power) and the finalized values of two
/// batches are equal exactly; the finalized value is nonzero.
fn assert_same(
    engine: &Vakint,
    settings: &VakintSettings,
    left: &[Owned],
    right: &[Owned],
    what: &str,
) {
    let (left_reduced, left_value) = values(engine, settings, left);
    let (right_reduced, right_value) = values(engine, settings, right);
    let keys = left_reduced
        .keys()
        .chain(right_reduced.keys())
        .cloned()
        .collect::<std::collections::BTreeSet<_>>();
    for key in keys {
        let l = left_reduced.get(&key).cloned().unwrap_or_default();
        let r = right_reduced.get(&key).cloned().unwrap_or_default();
        assert!(
            is_exact_zero(&l - &r),
            "{what}: reduced values at {key} differ:\n{l}\n{r}"
        );
    }
    assert!(
        is_exact_zero(&left_value - &right_value),
        "{what}: finalized values differ:\n{left_value}\n{right_value}"
    );
    assert!(
        !left_value.expand().is_zero(),
        "{what}: a zero value proves nothing"
    );
}

const BE: [i64; 8] = [3, 0, 1, 1, 1, 1, 1, 1];

fn raised(powers: &[i64], shifts: &[(usize, i64)]) -> Vec<i64> {
    let mut powers = powers.to_vec();
    for (line, shift) in shifts {
        powers[*line] += shift;
    }
    powers
}

/// The convention, from the reduction alone (no absorption involved): with
/// vakint's Minkowski propagators `1/dot(q,q)^a`, a numerator factor
/// `dot(q,q)` of line `q` at power `a+1` is the request at power `a`, with no
/// sign and no factor, whatever the sign of the head (`-p(1)` and `p(1)`),
/// on a line of momentum `k(1)` and on one of momentum `k(1)+p(1)`.
#[test]
fn a_line_square_in_the_numerator_lowers_the_line_by_one() {
    let engine = engine();
    let settings = settings();
    for external in ["-p(1)", "p(1)"] {
        let head_sign = if external.starts_with('-') { -1 } else { 1 };
        // line 1: k(1); line 4: k(1) + canonical p(1) = k(1) + σ·p(1).
        let q4 = if head_sign < 0 {
            "k(1)-p(1)"
        } else {
            "k(1)+p(1)"
        };
        for (line, square) in [
            (0, "dot(k(1),k(1))".to_string()),
            (3, format!("dot({q4},{q4})")),
        ] {
            let dotted = Owned::new("P3L_BE", &raised(&BE, &[(line, 1)]), &square, external);
            let plain = Owned::new("P3L_BE", &BE, "1", external);
            assert_same(
                &engine,
                &settings,
                &[dotted],
                &[plain],
                &format!("{external} line {}", line + 1),
            );
        }
    }
}

/// The reporters' focused regression (five-loop representative 43753, split
/// input of family P3L_BE, powers [3,0,1,1,1,1,1,1], external -p(1)): the
/// term `1/dot(k(1),k(1))` is the explicitly raised request with line-1
/// power 4, both in the folded inputs handed to RustRed (keys and
/// coefficients) and in the reduced and finalized values; before this
/// change the ordinary split refused it.
#[test]
fn the_43753_reciprocal_is_line_one_at_power_four() {
    let engine = engine();
    let settings = settings();
    let reciprocal = Owned::new("P3L_BE", &BE, "1/dot(k(1),k(1))", "-p(1)");
    let explicit = Owned::new("P3L_BE", &[4, 0, 1, 1, 1, 1, 1, 1], "1", "-p(1)");
    // The split itself still refuses a reciprocal: the absorption happens
    // before it.
    let refused = parts::split(
        reciprocal.family,
        &reciprocal.powers,
        reciprocal.numerator.as_view(),
        &reciprocal.external,
    )
    .unwrap_err();
    assert!(
        refused.to_string().contains(
            "the numerator must be polynomial in the loop momenta, found 1/dot(k(1),k(1))"
        ),
        "{refused}"
    );
    let handle = engine.p_library().unwrap();
    assert_eq!(
        fold_requests(&handle, &settings, &[reciprocal.request()]).unwrap(),
        fold_requests(&handle, &settings, &[explicit.request()]).unwrap()
    );
    assert_same(
        &engine,
        &settings,
        &[reciprocal],
        &[explicit],
        "43753 focused",
    );
}

/// One numerator whose terms need different shifts (unexpanded products of
/// sums, a square, a product of two lines, lines of summed momenta), with
/// ε-dependent and symbolic spectators, against the explicit requests of
/// its terms written out by hand; and the invariance check: the whole
/// numerator times `dot(k(1),k(1))^2` with line 1 raised by 2 has the same
/// value. Both fold modes the batch functions take (folded and unfolded).
#[test]
fn mixed_shift_vectors_equal_the_explicit_requests() {
    let engine = engine();
    let settings = settings();
    let external = "-p(1)";
    // Lines in the user head: 1 k(1), 2 k(2), 4 k(1)-p(1), 5 k(1)-k(3).
    let numerator = "(dot(k(2),k(3))*nf + dot(k(1),p(1))*(1-ε)/(3-2*ε)/dot(k(1),k(1)))\
         *(1 + x/(dot(k(1),k(1))-2*dot(k(1),p(1))+dot(p(1),p(1)))) \
         + 7/dot(k(1),k(1))^2 + y*ε^2/(dot(k(1),k(1))*dot(k(1)-k(3),k(1)-k(3))) \
         + z*dot(k(2),k(2))/dot(k(2),k(2))^2";
    let mixed = Owned::new("P3L_BE", &BE, numerator, external);
    let explicit = [
        (vec![], "dot(k(2),k(3))*nf"),
        (vec![(3, 1)], "dot(k(2),k(3))*nf*x"),
        (vec![(0, 1)], "dot(k(1),p(1))*(1-ε)/(3-2*ε)"),
        (vec![(0, 1), (3, 1)], "dot(k(1),p(1))*(1-ε)/(3-2*ε)*x"),
        (vec![(0, 2)], "7"),
        (vec![(0, 1), (4, 1)], "y*ε^2"),
        (vec![(1, 1)], "z"),
    ]
    .map(|(shifts, numerator)| Owned::new("P3L_BE", &raised(&BE, &shifts), numerator, external));
    assert_same(
        &engine,
        &settings,
        &[mixed.clone()],
        &explicit,
        "mixed vs explicit",
    );

    // Invariance under clearing a denominator by hand.
    let mut cleared = mixed.clone();
    cleared.numerator = &mixed.numerator * &parse("dot(k(1),k(1))^2");
    cleared.powers = raised(&BE, &[(0, 2)]);
    assert_same(
        &engine,
        &settings,
        &[cleared],
        &[mixed.clone()],
        "dot(k(1),k(1))^2 cleared",
    );

    // The unfolded reduction absorbs the same way.
    let requests = [mixed.request()];
    let folded = reduce_requests(&engine, &settings, &requests, None).unwrap();
    let unfolded =
        super::p_integral::reduce_requests_unfolded(&engine, &settings, &requests, None, false)
            .unwrap();
    let total =
        |values: BTreeMap<(usize, Atom), Vec<crate::p_integral::ReducedPropagatorValue>>| {
            finalize_reduced(&engine, &settings, values, &BTreeMap::new(), MODE).unwrap()
        };
    assert!(
        is_exact_zero(total(folded) - total(unfolded)),
        "folded vs unfolded"
    );
}

/// Every written form of the square of the summed line 4 (`k(1)-p(1)` in
/// the head `-p(1)`): expanded, as the dot of the sum, with the opposite
/// momentum, with a rational factor and as the campaign's unexpanded sums
/// (one of them the square of `dot(k(1),k(1))`, a reciprocal squared).
#[test]
fn every_form_of_a_summed_line_square_reduces_alike() {
    let engine = engine();
    let settings = settings();
    let external = "-p(1)";
    let cases = [
        (
            "u/(dot(k(1),k(1))-2*dot(k(1),p(1))+dot(p(1),p(1)))",
            vec![(3, 1)],
            "u",
        ),
        ("u/dot(k(1)-p(1),k(1)-p(1))", vec![(3, 1)], "u"),
        ("u/dot(p(1)-k(1),p(1)-k(1))", vec![(3, 1)], "u"),
        ("u/(3*dot(p(1)-k(1),p(1)-k(1)))^2", vec![(3, 2)], "u/9"),
        (
            "u*((-1*dot(p(1),p(1))+dot(k(1),p(1)))*-2+(-2*dot(k(1),p(1))+dot(k(1),k(1))+dot(p(1),p(1)))*-1+-1*dot(p(1),p(1)))^(-1)",
            vec![(0, 1)],
            "-u",
        ),
        (
            "u*((-1*dot(p(1),p(1))+dot(k(1),p(1)))*(-2*dot(k(1),p(1))+dot(k(1),k(1))+dot(p(1),p(1)))*4+(-1*dot(p(1),p(1))+dot(k(1),p(1)))*4*dot(p(1),p(1))+(-1*dot(p(1),p(1))+dot(k(1),p(1)))^2*4+(-2*dot(k(1),p(1))+dot(k(1),k(1))+dot(p(1),p(1)))*2*dot(p(1),p(1))+(-2*dot(k(1),p(1))+dot(k(1),k(1))+dot(p(1),p(1)))^2+(dot(p(1),p(1)))^2)^(-1)",
            vec![(0, 2)],
            "u",
        ),
    ];
    for (numerator, shifts, explicit) in cases {
        let reciprocal = Owned::new("P3L_BE", &BE, numerator, external);
        let explicit = Owned::new("P3L_BE", &raised(&BE, &shifts), explicit, external);
        assert_same(&engine, &settings, &[reciprocal], &[explicit], numerator);
    }
}

/// A reciprocal of a line at power zero raises it out of the pinched sector;
/// a line at power -1 (a numerator factor) with a reciprocal square ends at
/// power 1; numerator factors of the same square cancel against the raised
/// power within their own term.
#[test]
fn zero_and_negative_power_lines() {
    let engine = engine();
    let settings = settings();
    let external = "-p(1)";
    // line 2 (k(2)) at power 0
    assert_same(
        &engine,
        &settings,
        &[Owned::new("P3L_BE", &BE, "1/dot(k(2),k(2))", external)],
        &[Owned::new(
            "P3L_BE",
            &[3, 1, 1, 1, 1, 1, 1, 1],
            "1",
            external,
        )],
        "power 0 -> 1",
    );
    // line 2 at power -1 and 1/dot(k(2),k(2))^2: net power 1
    assert_same(
        &engine,
        &settings,
        &[Owned::new(
            "P3L_BE",
            &[3, -1, 1, 1, 1, 1, 1, 1],
            "nf/dot(k(2),k(2))^2",
            external,
        )],
        &[Owned::new(
            "P3L_BE",
            &[3, 1, 1, 1, 1, 1, 1, 1],
            "nf",
            external,
        )],
        "power -1 -> 1",
    );
    // dot(k(2),k(2))^2·(x + y/dot(k(2),k(2))) on power 0 is the polynomial
    // x·dot(k(2),k(2))^2 + y·dot(k(2),k(2)) on power 0.
    assert_same(
        &engine,
        &settings,
        &[Owned::new(
            "P3L_BE",
            &BE,
            "dot(k(2),k(2))^2*(x+y/dot(k(2),k(2)))",
            external,
        )],
        &[Owned::new(
            "P3L_BE",
            &BE,
            "x*dot(k(2),k(2))^2+y*dot(k(2),k(2))",
            external,
        )],
        "cancelling numerator factor",
    );
}

/// A reciprocal that is no line of the family is refused through the
/// reduction with an error that names it, on both batch functions.
#[test]
fn an_unmatched_reciprocal_is_refused_through_the_reduction() {
    let engine = engine();
    let settings = settings();
    // k(2)+p(1) is the ISP of P3L_BE in the head -p(1).
    let request = Owned::new(
        "P3L_BE",
        &BE,
        "dot(k(1),p(1)) + x/dot(k(2)+p(1),k(2)+p(1))",
        "-p(1)",
    );
    let requests = [request.request()];
    let folded = reduce_requests(&engine, &settings, &requests, None)
        .unwrap_err()
        .to_string();
    let unfolded =
        super::p_integral::reduce_requests_unfolded(&engine, &settings, &requests, None, false)
            .unwrap_err()
            .to_string();
    for error in [folded, unfolded] {
        assert!(error.contains("reciprocal numerator factor"), "{error}");
        assert!(error.contains("dot(k(2),k(2))"), "{error}");
        assert!(error.contains("P3L_BE"), "{error}");
    }
}

/// A one-loop case: the massless bubble `P1L` with its second line pinched
/// is scaleless; a reciprocal of that line makes it the bubble. The direct
/// reader no longer takes the scaleless shortcut for such a numerator (it
/// declines), and the reduction gives the bubble's value.
#[test]
fn a_reciprocal_lifts_a_scaleless_sector() {
    let engine = engine();
    let settings = settings();
    let scaleless = Owned::new("P1L", &[1, 0], "1/dot(k(1)-p(1),k(1)-p(1))", "p(1)");
    let handle = engine.p_library().unwrap();
    let mut stats = super::p_lowering::DirectStats::default();
    let declined =
        super::p_lowering::lower_request(&settings, &handle, &scaleless.request(), &mut stats)
            .unwrap()
            .unwrap_err();
    assert_eq!(
        declined.0,
        "a scaleless cut with a numerator that is not a certified polynomial"
    );
    assert_same(
        &engine,
        &settings,
        &[scaleless],
        &[Owned::new("P1L", &[1, 1], "1", "p(1)")],
        "P1L scaleless lifted",
    );
}

/// The same lift through the public API: `PGraph::normalize` decides
/// scalelessness from the line powers before any request exists, so the
/// numerator's reciprocal line squares must be seen there
/// (`reciprocal::lift_graph`). Terms that stay scaleless vanish, terms
/// with different shifts are kept exactly, a reciprocal that cannot lift the
/// graph leaves it zero, and an unmatched reciprocal is refused by name.
#[test]
fn the_public_api_lifts_a_scaleless_graph() {
    let engine = engine();
    let settings = settings();
    let evaluate = |text: &str| engine.evaluate(&settings, parse(text).as_view());
    let bubble = |a: i64, b: i64| evaluate(&format!("topo(P1L(p(1),{a},{b}))")).unwrap();
    let lifted = evaluate("topo(P1L(p(1),1,0))/dot(k(1)-p(1),k(1)-p(1))").unwrap();
    assert!(!lifted.expand().is_zero(), "the lifted bubble is not zero");
    assert!(
        is_exact_zero(&lifted - &bubble(1, 1)),
        "lifted:\n{lifted}\n{}",
        bubble(1, 1)
    );
    // Flipped momentum, a λ, two shifts and a scaleless term.
    let mixed = evaluate(
        "topo(P1L(p(1),1,0))*(x + y/(2*dot(p(1)-k(1),p(1)-k(1))) \
         + z/(dot(k(1),k(1))-2*dot(k(1),p(1))+dot(p(1),p(1)))^2)",
    )
    .unwrap();
    let expected = parse("y/2") * bubble(1, 1) + parse("z") * bubble(1, 2);
    assert!(
        is_exact_zero(&mixed - &expected),
        "mixed:\n{mixed}\n{expected}"
    );
    // Raising the only massless line of a tadpole leaves it scaleless.
    assert!(
        evaluate("topo(P1L(p(1),0,0))*x/dot(k(1),k(1))")
            .unwrap()
            .is_zero()
    );
    // A negative power: 1/dot^2 on power -1 is power 1.
    let negative = evaluate("topo(P1L(p(1),1,-1))/dot(k(1)-p(1),k(1)-p(1))^2").unwrap();
    assert!(is_exact_zero(&negative - &bubble(1, 1)), "{negative}");
    let error = evaluate("topo(P1L(p(1),1,0))/dot(k(1)+2*p(1),k(1)+2*p(1))")
        .unwrap_err()
        .to_string();
    assert!(error.contains("reciprocal numerator factor"), "{error}");
    // The base is named (as parsed, expanded) with the graph and its lines.
    assert!(error.contains("4*dot(p(1),k(1))"), "{error}");
    assert!(
        error.contains("is not the reciprocal of a power of a line square of the graph"),
        "{error}"
    );
}

/// The direct reader's cut match (`p_lowering::match_cut`, used for massive
/// closures and boundary blocks) sees only the topology: a graph scaleless by
/// its powers has no cut, and `p_lowering::scaleless_cut` decides with the
/// numerator: a certified polynomial is zero, a reciprocal that lifts the
/// graph is declined to the ordinary path (which lifts it), an unmatched
/// one is refused as on the ordinary path.
#[test]
fn a_pinched_scaleless_cut_is_declined_only_with_a_reciprocal() {
    let engine = engine();
    let settings = settings();
    let head = parse("p(1)");
    let routing = [
        (parse("k(1)"), parse("k(1)")),
        (parse("p(1)"), parse("p(1)")),
    ];
    for topology in ["topo(P1L(p(1),1,0))", "topo(P1L(p(1),0,0))"] {
        let topology = parse(topology);
        assert!(
            super::p_lowering::match_cut(&engine, &settings, &topology, &head)
                .unwrap()
                .unwrap()
                .is_none()
        );
        let decide = |numerator: &str| {
            let numerator = parse(numerator);
            super::p_lowering::scaleless_cut(
                &settings,
                &topology,
                &routing,
                super::p_lowering::NumeratorSource::Single(numerator.as_view()),
            )
        };
        assert!(decide("x*dot(k(1),p(1))").unwrap().is_ok());
        let lifted = decide("x/dot(k(1)-p(1),k(1)-p(1))");
        if topology.to_string().contains("1,0") {
            assert!(
                lifted
                    .unwrap()
                    .unwrap_err()
                    .0
                    .contains("lifts a scaleless cut")
            );
        } else {
            // Both lines pinched: one reciprocal leaves a tadpole, zero.
            assert!(lifted.unwrap().is_ok());
        }
        let refused = decide("x/dot(k(1)+2*p(1),k(1)+2*p(1))").unwrap_err();
        assert!(refused.to_string().contains("reciprocal numerator factor"));
    }
}

/// Replay of a dumped split input with reciprocal line squares
/// (`VAKINT_DUMP_SPLIT_INPUTS` record: `family`, `powers`, `external`,
/// `numerator` lines), skipped unless `VAKINT_TEST_P_RECIPROCAL_FILE` names
/// it: the shift vectors and derived requests, the ordinary split's
/// rejection of the original, then (unless `VAKINT_TEST_P_RECIPROCAL_REDUCE`
/// is `0`) the per-term reduction against the denominator-cleared request
/// `Σ_v Π_l dot(q_l,q_l)^(M_l-v_l)·N_v` on powers `+M` (one polynomial
/// request), exactly, with timings. Settings as in production for the
/// beta team's ε (MSbar, five ε terms).
#[test]
fn p_reciprocal_file_replay() {
    let Some(file) = std::env::var_os("VAKINT_TEST_P_RECIPROCAL_FILE") else {
        eprintln!("p_reciprocal_file_replay: VAKINT_TEST_P_RECIPROCAL_FILE unset, skipped");
        return;
    };
    let clock = std::time::Instant::now();
    let text = std::fs::read_to_string(&file).unwrap();
    let field = |key: &str| {
        text.lines()
            .find_map(|line| line.strip_prefix(key)?.strip_prefix(' '))
            .unwrap_or_else(|| panic!("a record without {key}"))
    };
    let family = family(field("family"));
    let powers = field("powers")
        .split(',')
        .map(|p| p.parse().unwrap())
        .collect::<Vec<i64>>();
    let external = parse(field("external"));
    let numerator = parse(field("numerator"));
    eprintln!(
        "RECIP parse {:.3} s: {} {:?} external {} numerator {} bytes",
        clock.elapsed().as_secs_f64(),
        family.name,
        powers,
        external,
        numerator.as_view().get_byte_size()
    );
    let mut settings = settings();
    if text.contains("gammalooprs::{}::ε") {
        settings.epsilon_symbol = "gammalooprs::ε".into();
        settings.integral_normalization_factor = LoopNormalizationFactor::MSbar;
        settings.number_of_terms_in_epsilon_expansion = 5;
    }
    drop(text);

    let started = std::time::Instant::now();
    let scan = has_reciprocal_loop_factor(numerator.as_view());
    eprintln!(
        "RECIP scan {:.3} s: reciprocal {scan}",
        started.elapsed().as_secs_f64()
    );
    let started = std::time::Instant::now();
    let derived = absorb(family, &powers, numerator.as_view(), &external)
        .unwrap()
        .expect("a numerator with reciprocal line squares");
    eprintln!(
        "RECIP absorb {:.3} s: {} derived requests",
        started.elapsed().as_secs_f64(),
        derived.len()
    );
    let lines = parts::canonical_lines(family).unwrap();
    let mut most = vec![0; lines.len()];
    for request in &derived {
        // A full scan (nothing found): the cost a polynomial numerator pays.
        let scanning = std::time::Instant::now();
        assert!(!has_reciprocal_loop_factor(request.numerator.as_view()));
        eprintln!(
            "RECIP shift {:?} powers {:?} numerator {} bytes (full scan {:.3} s)",
            request.shift,
            request.powers,
            request.numerator.as_view().get_byte_size(),
            scanning.elapsed().as_secs_f64()
        );
        for (m, v) in most.iter_mut().zip(&request.shift) {
            *m = (*m).max(*v);
        }
    }
    let started = std::time::Instant::now();
    let rejection = parts::split(family, &powers, numerator.as_view(), &external).unwrap_err();
    eprintln!(
        "RECIP original split {:.3} s: {rejection}",
        started.elapsed().as_secs_f64()
    );
    if std::env::var("VAKINT_TEST_P_RECIPROCAL_REDUCE").as_deref() == Ok("0") {
        return;
    }

    // The denominator-cleared request: one polynomial numerator on the
    // powers raised by the largest shift of each line.
    let cleared_numerator = Atom::add_many(derived.iter().map(|request| {
        let mut term = request.numerator.clone();
        for ((line, m), v) in lines.iter().zip(&most).zip(&request.shift) {
            if m - v > 0 {
                let q = line.momentum(&external);
                term = term * function!(S.dot, &q, &q).pow(Atom::num(m - v));
            }
        }
        term
    }));
    assert!(!has_reciprocal_loop_factor(cleared_numerator.as_view()));
    let cleared = Owned {
        family,
        powers: powers.iter().zip(&most).map(|(a, m)| a + m).collect(),
        numerator: cleared_numerator,
        external: external.clone(),
    };
    eprintln!("RECIP cleared powers {:?}", cleared.powers);
    // The cleared request as a split-input record (a large polynomial
    // request for before/after timings of the default path).
    if let Some(path) = std::env::var_os("VAKINT_TEST_P_RECIPROCAL_DUMP_CLEARED") {
        std::fs::write(
            path,
            format!(
                "family {}\npowers {}\nexternal {}\nnumerator {}\n",
                family.name,
                cleared
                    .powers
                    .iter()
                    .map(i64::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
                cleared.external.to_canonical_string(),
                cleared.numerator.to_canonical_string()
            ),
        )
        .unwrap();
    }
    let original = Owned {
        family,
        powers: powers.clone(),
        numerator,
        external,
    };
    drop(derived);
    // Invariance: the whole original numerator times Π_l dot(q_l,q_l)^(M_l)
    // (an unexpanded product: its terms are absorbed again) on powers `+M`.
    let mut factor = Atom::num(1);
    for (line, m) in lines.iter().zip(&most) {
        if *m > 0 {
            let q = line.momentum(&original.external);
            factor = factor * function!(S.dot, &q, &q).pow(Atom::num(*m));
        }
    }
    let literal = Owned {
        family,
        powers: cleared.powers.clone(),
        numerator: &original.numerator * &factor,
        external: original.external.clone(),
    };
    let engine = engine();
    let mut results = Vec::new();
    for (name, request) in [
        ("per-term", &original),
        ("cleared", &cleared),
        ("literal", &literal),
    ] {
        let started = std::time::Instant::now();
        let (reduced, value) = values(&engine, &settings, std::slice::from_ref(request));
        let stats = super::p_integral::last_stats();
        eprintln!(
            "RECIP {name}: reduce+finalize {:.3} s (split {:.3}, lower {:.3}, library {:.3}, channels {}, \
             reductions {}, pairs {}); {} reduced values",
            started.elapsed().as_secs_f64(),
            stats.split_seconds,
            stats.lower_seconds,
            stats.library_seconds,
            stats.channels,
            stats.reductions,
            stats.pairs,
            reduced.len()
        );
        results.push((reduced, value));
    }
    let (per_term_reduced, per_term_value) = results.remove(0);
    assert!(
        !per_term_value.expand().is_zero(),
        "a zero value proves nothing"
    );
    for (name, (other_reduced, other_value)) in ["cleared", "literal"].into_iter().zip(results) {
        for key in per_term_reduced.keys().chain(other_reduced.keys()) {
            let l = per_term_reduced.get(key).cloned().unwrap_or_default();
            let r = other_reduced.get(key).cloned().unwrap_or_default();
            assert!(
                is_exact_zero(&l - &r),
                "{name}: reduced values at {key} differ"
            );
        }
        let difference = (&per_term_value - &other_value).expand();
        eprintln!(
            "RECIP finalized difference per-term - {name} is zero: {} (value {} bytes)",
            difference.is_zero(),
            per_term_value.as_view().get_byte_size()
        );
        assert!(is_exact_zero(difference), "{name}");
    }
    eprintln!("RECIP finalized value: {per_term_value}");
    eprintln!("RECIP total {:.3} s", clock.elapsed().as_secs_f64());
}
