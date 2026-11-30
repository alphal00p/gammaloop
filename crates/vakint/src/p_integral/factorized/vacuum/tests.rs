//! The vacuum input mode against vakint's existing vacuum evaluation of the
//! HAND-CONTRACTED input, exactly, at one, two and three loops (unit-mass
//! single-scale families), with open indices, an external vector and a Dirac
//! trace; and its CLOSURE back end (one massive line among massless ones)
//! against vakint's massive closure of the HAND-REDUCED, HAND-CUT input, at one,
//! two and three loops, and against the family back end where both apply.
//! Every test runs with RustRed as the only backend and FORM pointed at a path
//! that does not exist (no FORM anywhere).

use super::super::{FactorizedEdge, FactorizedVertex, LineKind, Prefactor, Projector};
use super::*;
use crate::utils::vakint_macros::vk_parse;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode,
};

const MINK: &str = "spenso::{spenso::representation,spenso::self_dual}::mink";
const BIS: &str = "spenso::{spenso::representation,spenso::self_dual}::bis";
const METRIC: &str = "spenso::{symmetric,linear,real,spenso::tensor}::g";
const GAMMA: &str = "spenso::{linear,spenso::tensor}::gamma";
const MOMENTUM: &str = "gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:q}::Q";
const HEDGE: &str = "gammalooprs::{spenso::index}::hedge";
const EDGE: &str = "gammalooprs::{spenso::index,spenso::index-label:e}::edge";
const DIM: &str = "gammalooprs::{}::dim";

fn atom(text: &str) -> Atom {
    crate::Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap_or_else(|e| panic!("{e}: {text}"))
}

fn hedge(h: usize) -> String {
    format!("{MINK}({DIM},{HEDGE}({h},1))")
}

fn index(e: usize, k: usize) -> String {
    format!("{MINK}({DIM},{EDGE}({e},{k}))")
}

fn q(e: usize, index: &str) -> String {
    format!("{MOMENTUM}({e},{index})")
}

fn gamma(out: usize, into: usize, mu: &str) -> String {
    format!("{GAMMA}({BIS}(4,{HEDGE}({out},1)),{BIS}(4,{HEDGE}({into},1)),{mu})")
}

#[allow(clippy::too_many_arguments)]
fn edge(
    id: usize,
    s: usize,
    t: usize,
    hedges: (usize, usize),
    momentum: &[i64],
    line: LineKind,
    power: i64,
    factor: Atom,
) -> FactorizedEdge {
    FactorizedEdge {
        id,
        source: Endpoint::Vertex(s),
        target: Endpoint::Vertex(t),
        source_hedge: Some(hedges.0),
        target_hedge: Some(hedges.1),
        particle: "x".into(),
        line,
        power,
        mass_squared: atom("muvsq"),
        momentum: momentum.to_vec(),
        factor,
    }
}

/// An external leg `id` into vertex `v` carrying `p(j)` (one-based) of `n`
/// external momenta, after `loops` loop entries.
fn leg(id: usize, v: usize, loops: usize, j: usize, n: usize) -> FactorizedEdge {
    let mut momentum = vec![0; loops + n];
    momentum[loops + j - 1] = 1;
    FactorizedEdge {
        id,
        source: Endpoint::External,
        target: Endpoint::Vertex(v),
        source_hedge: None,
        target_hedge: Some(100 + id),
        particle: "x".into(),
        line: LineKind::Vector,
        power: 1,
        mass_squared: Atom::Zero,
        momentum,
        factor: Atom::num(1),
    }
}

fn vertex(id: usize, factor: Atom) -> FactorizedVertex {
    FactorizedVertex {
        id,
        rule: "test".into(),
        factor,
    }
}

fn value(
    loop_edges: Vec<Option<usize>>,
    external_edges: Vec<Option<usize>>,
    edges: Vec<FactorizedEdge>,
    vertices: Vec<FactorizedVertex>,
    ports: Vec<Atom>,
) -> FactorizedNumerator {
    FactorizedNumerator {
        label: "vacuum test".into(),
        kind: FactorizedKind::Direct,
        dimension: FactorizedNumerator::default_dimension(),
        loop_edges,
        external_edges,
        edges,
        vertices,
        ports,
        projector: None,
        prefactor: Prefactor::default(),
        colour_branch: None,
        insertions: Vec::new(),
        record: None,
    }
}

/// RustRed only, FORM at a path that does not exist.
fn no_form_settings() -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        form_exe_path: "/nonexistent/helper-vh/form".into(),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: 3,
        use_dot_product_notation: true,
        n_cores: 1,
        ..Default::default()
    }
}

/// T0: the options entry with [`VacuumOptions::default`] returns the
/// identical atoms (value, vakint value, integrand) as the entry without options.
fn assert_defaults_identical(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    got: &VacuumValue,
) {
    let with = evaluate_factorized_vacuum_with(
        vakint,
        settings,
        value,
        &Atom::num(1),
        &VacuumOptions::default(),
    )
    .unwrap_or_else(|e| panic!("{}: with defaults: {e}", value.label));
    assert_eq!(with.value, got.value, "{}: value", value.label);
    assert_eq!(
        with.vakint_value, got.vakint_value,
        "{}: vakint value",
        value.label
    );
    assert_eq!(with.input, got.input, "{}: integrand", value.label);
}

/// The vacuum mode equals vakint's evaluation of `hand` (vakint notation:
/// ports as raw indices PORT + i, external vectors p(j)) times the topology.
fn check(value: &FactorizedNumerator, hand: &str) -> VacuumValue {
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    let got = evaluate_factorized_vacuum(&vakint, &settings, value, &Atom::num(1))
        .unwrap_or_else(|e| panic!("{}: {e}", value.label));
    assert_defaults_identical(&vakint, &settings, value, &got);
    assert_eq!(got.backend, VacuumBackend::Family, "{}", value.label);
    let topology = got.input.as_view().to_owned();
    let mut topologies = Vec::new();
    topology.as_view().visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && f.get_symbol() == S.topo
        {
            topologies.push(part.to_owned());
            return false;
        }
        true
    });
    let reference_input = atom(hand) * &topologies[0];
    let reference = vakint
        .evaluate(&settings, reference_input.as_view())
        .unwrap_or_else(|e| panic!("{}: reference: {e}", value.label));
    assert!(
        (&got.vakint_value - &reference).expand().is_zero(),
        "{}:\nvacuum mode {}\nhand        {}",
        value.label,
        got.vakint_value,
        reference
    );
    assert!(!reference.is_zero(), "{}: zero reference", value.label);
    eprintln!(
        "VACUUM_MODE label=\"{}\" contract_s={:.4} evaluate_s={:.4} value={}",
        value.label, got.contract_seconds, got.evaluate_seconds, got.value
    );
    got
}

/// One loop: `k^mu k^nu (k.p)^2` on one massive line of power 3, two open
/// ports and one external vector.
#[test]
fn one_loop_open_indices_and_an_external_vector() {
    let factor = format!(
        "{}*{}*{}*{}*{}*{}",
        q(1, &hedge(10)),
        q(1, &hedge(11)),
        q(1, &index(1, 8)),
        q(20, &index(1, 8)),
        q(1, &index(1, 9)),
        q(20, &index(1, 9))
    );
    let mut v = value(
        vec![Some(1)],
        vec![Some(20)],
        vec![
            edge(1, 0, 0, (1, 2), &[1, 0], LineKind::Scalar, 3, Atom::num(1)),
            leg(20, 0, 1, 1, 1),
        ],
        vec![vertex(0, atom(&factor))],
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    v.label = "1L k^mu k^nu (k.p)^2".into();
    let got = check(&v, "k(1,9001)*k(1,9002)*dot(k(1),p(1))^2");
    // back in the caller's notation: the ports and the leg's momentum
    assert!(got.value.to_canonical_string().contains("hedge(10,1)"));
    assert!(!got.value.contains_symbol(S.p));
}

/// One loop with a Dirac trace: a massive fermion loop of two lines with the
/// two open ports on its vertices: Tr[gamma^mu k gamma^nu k] = 4 (2 k^mu k^nu
/// - k^2 g^{mu nu}) (D dimensions, Tr 1 = 4).
#[test]
fn one_loop_dirac_trace_with_open_ports() {
    let slash = |e: usize, hs: usize, ht: usize| {
        let mu = index(e, 1);
        atom(&format!("{}*{}", q(e, &mu), gamma(ht, hs, &mu)))
    };
    let mut v = value(
        vec![Some(1)],
        Vec::new(),
        vec![
            edge(1, 0, 1, (1, 2), &[1], LineKind::Fermion, 1, slash(1, 1, 2)),
            edge(2, 1, 0, (3, 4), &[1], LineKind::Fermion, 1, slash(2, 3, 4)),
        ],
        vec![
            vertex(0, atom(&gamma(1, 4, &hedge(10)))),
            vertex(1, atom(&gamma(3, 2, &hedge(11)))),
        ],
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    v.label = "1L fermion loop trace".into();
    check(&v, "4*(2*k(1,9001)*k(1,9002)-g(9001,9002)*dot(k(1),k(1)))");
    // closed by the caller's projector g(mu, nu): a scalar
    v.projector = Some(Projector {
        tensor: atom(&format!("{METRIC}({},{})", hedge(10), hedge(11))),
        p2_power: 0,
    });
    v.label = "1L fermion loop trace, metric projector".into();
    check(&v, "4*(2-(4-2*ε))*dot(k(1),k(1))");
}

/// Two loops, the unit-mass sunrise: `k1^mu (k2.p)^2 (k1+k2)^nu` (even rank).
#[test]
fn two_loop_sunrise_open_indices() {
    let v0 = format!(
        "{}*{}*{}*{}*{}",
        q(1, &hedge(10)),
        q(2, &index(2, 8)),
        q(20, &index(2, 8)),
        q(2, &index(2, 9)),
        q(20, &index(2, 9))
    );
    let mut v = value(
        vec![Some(1), Some(2)],
        vec![Some(20)],
        vec![
            edge(
                1,
                1,
                2,
                (1, 2),
                &[1, 0, 0],
                LineKind::Scalar,
                1,
                Atom::num(1),
            ),
            edge(
                2,
                1,
                2,
                (3, 4),
                &[0, 1, 0],
                LineKind::Scalar,
                1,
                Atom::num(1),
            ),
            edge(
                3,
                2,
                1,
                (5, 6),
                &[1, 1, 0],
                LineKind::Scalar,
                1,
                atom(&q(3, &hedge(11))),
            ),
            leg(20, 1, 2, 1, 1),
        ],
        vec![vertex(1, atom(&v0))],
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    v.label = "2L sunrise k1^mu (k2.p)^2 (k1+k2)^nu".into();
    check(&v, "k(1,9001)*dot(k(2),p(1))^2*(k(1,9002)+k(2,9002))");
}

/// Three loops, the unit-mass six-line parent: `k1^mu k2^nu k1.k1`.
#[test]
fn three_loop_parent_open_indices() {
    let routes: [(usize, usize, usize, [i64; 3]); 6] = [
        (1, 1, 2, [1, 0, 0]),
        (2, 2, 3, [0, 1, 0]),
        (3, 3, 1, [0, 0, 1]),
        (4, 1, 4, [-1, 0, 1]),
        (5, 2, 4, [1, -1, 0]),
        (6, 3, 4, [0, 1, -1]),
    ];
    let edges = routes
        .iter()
        .map(|(id, s, t, m)| {
            let factor = match id {
                1 => atom(&format!(
                    "{}*{}*{}*{METRIC}({},{})",
                    q(1, &hedge(10)),
                    q(1, &index(1, 8)),
                    q(1, &index(1, 9)),
                    index(1, 8),
                    index(1, 9)
                )),
                2 => atom(&q(2, &hedge(11))),
                _ => Atom::num(1),
            };
            edge(
                *id,
                *s,
                *t,
                (2 * id, 2 * id + 1),
                m,
                LineKind::Scalar,
                1,
                factor,
            )
        })
        .collect();
    let mut v = value(
        vec![Some(1), Some(2), Some(3)],
        Vec::new(),
        edges,
        Vec::new(),
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    v.label = "3L parent k1^mu k2^nu k1.k1".into();
    check(&v, "k(1,9001)*k(2,9002)*dot(k(1),k(1))");
}

/// The FLAG-FREE form of the reader rules (the beta's hard part as a vacuum
/// graph of its own lines): the boundary appears only in the factors, as slots
/// of half-edges the graph does not have (rule 1: open ports) and as `Q(x)` of
/// an edge that is not in the graph (rule 2: a constant external vector). The
/// leg form of `one_loop_open_indices_and_an_external_vector` and this form
/// give the same value, in vakint's and in the caller's notation; the
/// flag-free value validates with its ports and does not without them.
#[test]
fn the_flag_free_form_equals_the_leg_form() {
    let factor = format!(
        "{}*{}*{}*{}*{}*{}",
        q(1, &hedge(10)),
        q(1, &hedge(11)),
        q(1, &index(1, 8)),
        q(20, &index(1, 8)),
        q(1, &index(1, 9)),
        q(20, &index(1, 9))
    );
    let ports = vec![atom(&hedge(10)), atom(&hedge(11))];
    let leg_form = value(
        vec![Some(1)],
        vec![Some(20)],
        vec![
            edge(1, 0, 0, (1, 2), &[1, 0], LineKind::Scalar, 3, Atom::num(1)),
            leg(20, 0, 1, 1, 1),
        ],
        vec![vertex(0, atom(&factor))],
        ports.clone(),
    );
    let mut flag_free = value(
        vec![Some(1)],
        Vec::new(),
        vec![edge(
            1,
            0,
            0,
            (1, 2),
            &[1],
            LineKind::Scalar,
            3,
            Atom::num(1),
        )],
        vec![vertex(0, atom(&factor))],
        ports,
    );
    flag_free.label = "1L flag-free k^mu k^nu (k.Q20)^2".into();
    assert_eq!(flag_free.constant_vectors(), vec![20]);
    assert!(leg_form.constant_vectors().is_empty());
    flag_free
        .validate()
        .unwrap_or_else(|e| panic!("the flag-free form validates: {e}"));
    let mut undeclared = flag_free.clone();
    undeclared.ports.clear();
    assert!(undeclared.validate().is_err());
    // the FeynKit ingress derives exactly these ports (rule 1)
    #[cfg(feature = "feynkit-ingress")]
    assert_eq!(undeclared.open_lorentz_ports(), flag_free.ports);
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    let leg = evaluate_factorized_vacuum(&vakint, &settings, &leg_form, &Atom::num(1)).unwrap();
    let free = evaluate_factorized_vacuum(&vakint, &settings, &flag_free, &Atom::num(1)).unwrap();
    assert!(!leg.vakint_value.is_zero());
    assert!((&leg.vakint_value - &free.vakint_value).expand().is_zero());
    assert!(
        (&leg.value - &free.value).expand().is_zero(),
        "caller notation: leg form {}\nflag-free {}",
        leg.value,
        free.value
    );
    assert!(!free.value.contains_symbol(S.p));
}

/// The size predictor (H2, D5-HARD-KIND 8.2): the exact number of expanded
/// Lorentz monomials when none merge, an upper bound when they do; a sum free
/// of Minkowski slots is a coefficient (counted once). The resource guard
/// refuses, naming D, when the contract-first bound exceeds the caller's
/// process memory budget, and records D otherwise.
#[test]
fn the_size_predictor_and_the_resource_guard() {
    let terms = |a: &Atom| match a.as_view() {
        AtomView::Add(sum) => sum.iter().count(),
        _ => 1,
    };
    let product = atom(&format!(
        "({}+{}+{})*({}+{})*{METRIC}({},{})",
        q(1, &hedge(10)),
        q(2, &hedge(10)),
        q(3, &hedge(10)),
        q(1, &hedge(11)),
        q(4, &hedge(11)),
        hedge(12),
        hedge(13)
    ));
    assert_eq!(distributed_lorentz_monomials(product.as_view()), 6.0);
    assert_eq!(terms(&product.expand()), 6);
    let scalar = atom(&format!("(x+y+z)*{}", q(1, &hedge(10))));
    assert_eq!(distributed_lorentz_monomials(scalar.as_view()), 1.0);
    let square = atom(&format!("({}+{})^2", q(1, &hedge(10)), q(2, &hedge(10))));
    assert_eq!(distributed_lorentz_monomials(square.as_view()), 4.0);
    assert!(terms(&square.expand()) <= 4);
    let v = value(
        vec![Some(1)],
        vec![Some(20)],
        vec![
            edge(1, 0, 0, (1, 2), &[1, 0], LineKind::Scalar, 3, Atom::num(1)),
            leg(20, 0, 1, 1, 1),
        ],
        vec![vertex(
            0,
            atom(&format!(
                "({}+{})*{}",
                q(1, &hedge(10)),
                q(20, &hedge(10)),
                q(1, &hedge(11))
            )),
        )],
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    let vakint = Vakint::new().unwrap();
    let mut settings = no_form_settings();
    let got = evaluate_factorized_vacuum(&vakint, &settings, &v, &Atom::num(1)).unwrap();
    assert_eq!(got.predicted_monomials, 2.0);
    settings.rustred_resources = crate::ResourceLimits {
        max_process_rss_bytes: Some(1_000_000),
        ..Default::default()
    };
    let refused = evaluate_factorized_vacuum(&vakint, &settings, &v, &Atom::num(1))
        .unwrap_err()
        .to_string();
    assert!(
        refused.contains("D = 2.000e0 Lorentz monomials"),
        "{refused}"
    );
}

/// THE STREAMING RULE (D5-HARD-KIND 9.4): one piece up to 1e5 predicted
/// Lorentz monomials, else the smallest power of two not below D / 1e5, at
/// most 32; nf0 #32's hard terms at D = 3.4e4 / 5.3e5 / 3.2e7 / 1.4e8 get
/// 1 / 8 / 32 / 32 pieces.
#[test]
fn the_streaming_rule() {
    assert_eq!(stream_pieces_for(0.0), 1);
    assert_eq!(stream_pieces_for(3.4e4), 1);
    assert_eq!(stream_pieces_for(1.0e5), 1);
    assert_eq!(stream_pieces_for(1.5e5), 2);
    assert_eq!(stream_pieces_for(5.3e5), 8);
    assert_eq!(stream_pieces_for(3.2e7), 32);
    assert_eq!(stream_pieces_for(1.4e8), 32);
    assert_eq!(stream_pieces_for(f64::MAX), 32);
}

/// A sunrise with sums in its numerator (two open ports, one contracted pair,
/// an external vector): `closing` (s, t, momentum) is the massive line in
/// the closure case, every line massive in the family case.
fn streamed_sunrise(closure: bool) -> FactorizedNumerator {
    let factor = format!(
        "({}+{}+{})*({}-{})*({}+{}+2*{})*({}-{})",
        q(1, &hedge(10)),
        q(2, &hedge(10)),
        q(20, &hedge(10)),
        q(1, &hedge(11)),
        q(2, &hedge(11)),
        q(1, &index(1, 8)),
        q(2, &index(1, 8)),
        q(20, &index(1, 8)),
        q(1, &index(1, 8)),
        q(20, &index(1, 8))
    );
    let line = |id: usize, s: usize, t: usize, hedges: (usize, usize), m: &[i64], massive: bool| {
        let e = edge(id, s, t, hedges, m, LineKind::Scalar, 1, Atom::num(1));
        if massive { e } else { massless(e) }
    };
    let mut v = value(
        vec![Some(1), Some(2)],
        vec![Some(20)],
        vec![
            line(1, 1, 2, (1, 2), &[1, 0, 0], !closure),
            line(2, 1, 2, (3, 4), &[0, 1, 0], !closure),
            line(3, 2, 1, (5, 6), &[1, 1, 0], true),
            leg(20, 1, 2, 1, 1),
        ],
        vec![vertex(1, atom(&factor))],
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    v.label = format!("2L sunrise with sums, closure={closure}");
    v
}

/// The STREAMED contraction is exact and independent of the piece count: on
/// both back ends (family, closure) the values with 1, 8 and 32 pieces are
/// byte-identical, and equal to the unstreamed path; the pieces are really
/// contracted apart; Auto keeps the unstreamed path below the rule's threshold.
#[test]
fn streaming_is_exact_and_independent_of_the_piece_count() {
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    for closure in [false, true] {
        let v = streamed_sunrise(closure);
        let run = |streaming: Streaming| {
            evaluate_factorized_vacuum_streamed(&vakint, &settings, &v, &Atom::num(1), streaming)
                .unwrap_or_else(|e| panic!("{}: {streaming:?}: {e}", v.label))
        };
        let off = run(Streaming::Off);
        assert_eq!(off.pieces, 0);
        assert!(!off.vakint_value.is_zero(), "{}", v.label);
        let one = run(Streaming::Pieces(1));
        let eight = run(Streaming::Pieces(8));
        let many = run(Streaming::Pieces(32));
        assert_eq!((one.pieces, eight.pieces), (1, 8), "{}", v.label);
        assert!(many.pieces > 8, "{}: {} pieces", v.label, many.pieces);
        let text = one.vakint_value.to_canonical_string();
        assert_eq!(
            eight.vakint_value.to_canonical_string(),
            text,
            "{}",
            v.label
        );
        assert_eq!(many.vakint_value.to_canonical_string(), text, "{}", v.label);
        assert!(
            (&off.vakint_value - &one.vakint_value).expand().is_zero(),
            "{}: unstreamed {}\nstreamed {}",
            v.label,
            off.vakint_value,
            one.vakint_value
        );
        let auto = run(Streaming::Auto);
        assert_eq!(auto.pieces, 0, "{}: small input, unstreamed", v.label);
        assert_eq!(
            auto.vakint_value.to_canonical_string(),
            off.vakint_value.to_canonical_string()
        );
        eprintln!(
            "STREAMING label=\"{}\" pieces=1/8/{} contract_s={:.4}/{:.4}/{:.4} off_s={:.4}",
            v.label,
            many.pieces,
            one.contract_seconds,
            eight.contract_seconds,
            many.contract_seconds,
            off.contract_seconds
        );
    }
}

/// The caller's budget stops a streamed contraction cleanly (an error, not a
/// kill): here an elapsed budget of zero.
#[test]
fn the_streamed_contraction_fails_cleanly_under_the_budget() {
    let vakint = Vakint::new().unwrap();
    let mut settings = no_form_settings();
    settings.rustred_resources = crate::ResourceLimits {
        max_elapsed: Some(std::time::Duration::ZERO),
        ..Default::default()
    };
    let v = streamed_sunrise(true);
    let error = evaluate_factorized_vacuum_streamed(
        &vakint,
        &settings,
        &v,
        &Atom::num(1),
        Streaming::Pieces(8),
    )
    .unwrap_err()
    .to_string();
    assert!(error.contains("streamed contraction"), "{error}");
}

/// A massless line (the closure tests).
fn massless(mut edge: FactorizedEdge) -> FactorizedEdge {
    edge.mass_squared = Atom::Zero;
    edge
}

/// vakint's massive closure `{p(1), muvsq, power}` of a hand-cut, hand-reduced
/// input (vakint notation: the cut graph in `k(1..L-1)` and `p(1)`, the
/// numerator in epsilon).
fn closure_of(input: &str, power: i64) -> Atom {
    let vakint = Vakint::new().unwrap();
    MassiveClosure {
        momentum: S.p.call(1),
        mass_squared: atom("muvsq"),
        power,
    }
    .evaluate(&vakint, &no_form_settings(), atom(input).as_view())
    .unwrap_or_else(|e| panic!("hand closure {input}: {e}"))
}

/// The closure back end equals `tensor` times the hand closure of `hand`.
fn check_closure(value: &FactorizedNumerator, tensor: &str, hand: &str, power: i64) -> VacuumValue {
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    let got = evaluate_factorized_vacuum(&vakint, &settings, value, &Atom::num(1))
        .unwrap_or_else(|e| panic!("{}: {e}", value.label));
    assert_defaults_identical(&vakint, &settings, value, &got);
    assert!(
        matches!(got.backend, VacuumBackend::Closure(_)),
        "{}: {:?}",
        value.label,
        got.backend
    );
    // the closure back end reduces the integrand as ONE term read off its
    // product (`vacuum_term`): the same term as vakint's `split_integrals` and
    // the same reduced value as `Vakint::tensor_reduce` of the integrand
    let term = vacuum_term(&got.input)
        .unwrap()
        .unwrap_or_else(|| panic!("{}: the integrand is not one term", value.label));
    let split = VakintExpression::try_from(got.input.clone()).unwrap();
    assert_eq!(split.0.len(), 1, "{}", value.label);
    assert_eq!(split.0[0].integral, term.integral, "{}", value.label);
    assert!(
        (&split.0[0].numerator - &term.numerator).expand().is_zero(),
        "{}",
        value.label
    );
    let mut reducing = settings.clone();
    reducing.use_dot_product_notation = true;
    let by_vakint = vakint
        .tensor_reduce(&reducing, got.input.as_view())
        .unwrap();
    let direct = reduce_vacuum(&vakint, &settings, &got.input).unwrap();
    assert!(
        (&by_vakint - &direct).expand().is_zero(),
        "{}:\nVakint::tensor_reduce {by_vakint}\none term             {direct}",
        value.label
    );
    let reference = atom(tensor) * closure_of(hand, power);
    assert!(
        (&got.vakint_value - &reference).expand().is_zero(),
        "{}:\nclosure back end {}\nhand             {}",
        value.label,
        got.vakint_value,
        reference
    );
    assert!(!reference.is_zero(), "{}: zero reference", value.label);
    eprintln!(
        "VACUUM_CLOSURE label=\"{}\" contract_s={:.4} evaluate_s={:.4} value={}",
        value.label, got.contract_seconds, got.evaluate_seconds, got.value
    );
    got
}

/// One loop, a massive and a massless line (the closure back end): `k^mu k^nu`
/// with two open ports is, by hand, `g^{mu nu}/D` times the closure of the
/// tree cut `1/p^2`. With `k.k` more in the numerator the massless line
/// cancels and the integral is vakint's FAMILY tadpole of `k^mu k^nu`: both back
/// ends give the same value (one normalisation, one truncation).
#[test]
fn one_loop_closure_massive_and_massless_lines_with_open_ports() {
    let mut v = value(
        vec![Some(1)],
        Vec::new(),
        vec![
            edge(1, 0, 1, (1, 2), &[1], LineKind::Scalar, 1, Atom::num(1)),
            massless(edge(
                2,
                1,
                0,
                (3, 4),
                &[1],
                LineKind::Scalar,
                1,
                Atom::num(1),
            )),
        ],
        vec![vertex(
            0,
            atom(&format!("{}*{}", q(1, &hedge(10)), q(1, &hedge(11)))),
        )],
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    v.label = "1L closure k^mu k^nu".into();
    let got = check_closure(
        &v,
        "g(9001,9002)",
        "dot(p(1),p(1))/(4-2*ε)*dot(p(1),p(1))^(-1)",
        1,
    );
    let VacuumBackend::Closure(cut) = &got.backend else {
        unreachable!()
    };
    assert_eq!(cut.routing, vec![(atom("k(1)"), atom("p(1)"))]);
    assert_eq!(cut.topology, atom("dot(p(1),p(1))^(-1)"));
    // the massless line cancelled: the family tadpole of k^mu k^nu
    v.vertices[0].factor = atom(&format!(
        "{}*{}*{}*{}*{METRIC}({},{})",
        q(1, &hedge(10)),
        q(1, &hedge(11)),
        q(1, &index(1, 8)),
        q(1, &index(1, 9)),
        index(1, 8),
        index(1, 9)
    ));
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    let closure = evaluate_factorized_vacuum(&vakint, &settings, &v, &Atom::num(1)).unwrap();
    // the family finaliser writes log(1/m^2) where the closure writes -log(m^2)
    let family = vakint
        .evaluate(
            &settings,
            atom("k(1,9001)*k(1,9002)*topo(prop(1,edge(1,1),k(1),muvsq,1))").as_view(),
        )
        .unwrap()
        .replace(atom("log(1/muvsq)"))
        .with(atom("-log(muvsq)"));
    assert!(
        (&closure.vakint_value - &family).expand().is_zero(),
        "closure back end {}\nfamily back end  {}",
        closure.vakint_value,
        family
    );
}

/// Two loops, the sunrise with ONE massive line (k1 + k2) and two massless
/// ones: cut by hand, k(2) -> p(1) - k(1); `k1^mu (k2.p)` (one port, one
/// external vector) reduces to `p^mu k1.k2 / D`, `k1^mu k2^nu` to
/// `g^{mu nu} k1.k2 / D`; and the value does not depend on the closing line's
/// orientation (another routing of the same integral).
#[test]
fn two_loop_closure_one_massive_line() {
    let lines = |closing: (usize, usize, [i64; 3]), factor: String, ports: Vec<Atom>| {
        value(
            vec![Some(1), Some(2)],
            vec![Some(20)],
            vec![
                massless(edge(
                    1,
                    1,
                    2,
                    (1, 2),
                    &[1, 0, 0],
                    LineKind::Scalar,
                    1,
                    Atom::num(1),
                )),
                massless(edge(
                    2,
                    1,
                    2,
                    (3, 4),
                    &[0, 1, 0],
                    LineKind::Scalar,
                    1,
                    Atom::num(1),
                )),
                edge(
                    3,
                    closing.0,
                    closing.1,
                    (5, 6),
                    &closing.2,
                    LineKind::Scalar,
                    1,
                    Atom::num(1),
                ),
                leg(20, 1, 2, 1, 1),
            ],
            vec![vertex(1, atom(&factor))],
            ports,
        )
    };
    let cut = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),-k(1)+p(1),0,1))";
    let reduced = format!("(dot(k(1),p(1))-dot(k(1),k(1)))/(4-2*ε)*{cut}");
    let one_port = format!(
        "{}*{}*{}",
        q(1, &hedge(10)),
        q(2, &index(2, 8)),
        q(20, &index(2, 8))
    );
    let mut v = lines((2, 1, [1, 1, 0]), one_port.clone(), vec![atom(&hedge(10))]);
    v.label = "2L closure k1^mu (k2.p)".into();
    let got = check_closure(&v, "p(1,9001)", &reduced, 1);
    let VacuumBackend::Closure(derived) = &got.backend else {
        unreachable!()
    };
    assert_eq!(derived.topology, atom(cut));
    // the closing line reversed: another routing, the same value
    let mut reversed = lines((1, 2, [-1, -1, 0]), one_port, vec![atom(&hedge(10))]);
    reversed.label = "2L closure k1^mu (k2.p), closing line reversed".into();
    let again = check_closure(&reversed, "p(1,9001)", &reduced, 1);
    assert!((&got.vakint_value - &again.vakint_value).expand().is_zero());
    let two_ports = format!("{}*{}", q(1, &hedge(10)), q(2, &hedge(11)));
    let mut v = lines(
        (2, 1, [1, 1, 0]),
        two_ports,
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    v.label = "2L closure k1^mu k2^nu".into();
    check_closure(&v, "g(9001,9002)", &reduced, 1);
}

/// Three loops, the six-line parent with ONE massive line (6: k2 - k3) among
/// five massless ones: cut by hand, k(3) -> k(2) - p(1), a two-loop massless
/// p-integral; `k1^mu k2^nu k1.k1` reduces to `g^{mu nu} k1.k2 k1.k1 / D`.
#[test]
fn three_loop_closure_one_massive_line() {
    let routes: [(usize, usize, usize, [i64; 3]); 6] = [
        (1, 1, 2, [1, 0, 0]),
        (2, 2, 3, [0, 1, 0]),
        (3, 3, 1, [0, 0, 1]),
        (4, 1, 4, [-1, 0, 1]),
        (5, 2, 4, [1, -1, 0]),
        (6, 3, 4, [0, 1, -1]),
    ];
    let edges = routes
        .iter()
        .map(|(id, s, t, m)| {
            let factor = match id {
                1 => atom(&format!(
                    "{}*{}*{}*{METRIC}({},{})",
                    q(1, &hedge(10)),
                    q(1, &index(1, 8)),
                    q(1, &index(1, 9)),
                    index(1, 8),
                    index(1, 9)
                )),
                2 => atom(&q(2, &hedge(11))),
                _ => Atom::num(1),
            };
            let line = edge(
                *id,
                *s,
                *t,
                (2 * id, 2 * id + 1),
                m,
                LineKind::Scalar,
                1,
                factor,
            );
            if *id == 6 { line } else { massless(line) }
        })
        .collect();
    let mut v = value(
        vec![Some(1), Some(2), Some(3)],
        Vec::new(),
        edges,
        Vec::new(),
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    v.label = "3L closure k1^mu k2^nu k1.k1".into();
    let got = check_closure(
        &v,
        "g(9001,9002)",
        "dot(k(1),k(2))*dot(k(1),k(1))/(4-2*ε)*topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,3),k(2),0,1)*prop(3,edge(3,1),k(2)-p(1),0,1)*prop(4,edge(1,4),-k(1)+k(2)-p(1),0,1)*prop(5,edge(2,4),k(1)-k(2),0,1))",
        1,
    );
    let VacuumBackend::Closure(cut) = &got.backend else {
        unreachable!()
    };
    assert_eq!(
        cut.routing,
        vec![
            (atom("k(1)"), atom("k(1)")),
            (atom("k(2)"), atom("k(2)")),
            (atom("k(3)"), atom("k(2)-p(1)")),
        ]
    );
}

/// Three loops, two massless bubbles IN SERIES with the massive line (the
/// bare remainder of the beta's L3 diagram 185 at lambda^0, scalar numerator):
/// the cut keeps the lines that carry p alone (5, and 8 merged from two lines
/// in series) inside the two-point graph; by hand the cut as gammalooprs's
/// VacuumCut writes it (the two p-lines as one of power 3, other labels).
#[test]
fn three_loop_closure_two_bubbles_in_series() {
    let lines: [(usize, usize, usize, [i64; 3], i64); 8] = [
        (2, 1, 0, [1, 0, 0], 1),
        (3, 0, 1, [1, -1, 0], 1),
        (4, 0, 5, [0, 1, 0], 1),
        (5, 1, 3, [0, -1, 0], 1),
        (6, 3, 2, [0, 0, 1], 1),
        (7, 2, 3, [0, 1, 1], 1),
        (8, 2, 4, [0, -1, 0], 1),
        (9, 4, 5, [0, -1, 0], 1),
    ];
    let edges = lines
        .iter()
        .map(|(id, s, t, m, power)| {
            let line = edge(
                *id,
                *s,
                *t,
                (2 * id, 2 * id + 1),
                m,
                LineKind::Scalar,
                *power,
                Atom::num(1),
            );
            if *id == 4 { line } else { massless(line) }
        })
        .collect();
    let mut v = value(
        vec![Some(2), Some(4), Some(6)],
        Vec::new(),
        edges,
        Vec::new(),
        Vec::new(),
    );
    v.label = "3L closure, two bubbles in series".into();
    let got = check_closure(
        &v,
        "1",
        "topo(prop(1,edge(0,1),k(1),0,1)*prop(2,edge(2,0),p(1),0,3)*prop(3,edge(2,3),k(2),0,1)*prop(4,edge(1,0),-p(1)+k(1),0,1)*prop(6,edge(3,2),k(2)+p(1),0,1))",
        1,
    );
    let VacuumBackend::Closure(cut) = &got.backend else {
        unreachable!()
    };
    assert_eq!(
        cut.topology,
        atom(
            "topo(prop(2,edge(1,0),k(1),0,1)*prop(3,edge(0,1),k(1)-p(1),0,1)*prop(5,edge(1,3),-p(1),0,1)*prop(6,edge(3,2),k(2),0,1)*prop(7,edge(2,3),k(2)+p(1),0,1)*prop(8,edge(2,5),-p(1),0,2))"
        )
    );
}

/// A massive tadpole and a massless tadpole at one vertex: scaleless, zero;
/// two massive lines among massless ones: refused (neither a family nor one
/// closure).
#[test]
fn the_closure_back_end_is_zero_when_scaleless_and_refuses_two_massive_lines() {
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    let v = value(
        vec![Some(1), Some(2)],
        Vec::new(),
        vec![
            edge(1, 0, 0, (1, 2), &[1, 0], LineKind::Scalar, 1, Atom::num(1)),
            massless(edge(
                2,
                0,
                0,
                (3, 4),
                &[0, 1],
                LineKind::Scalar,
                1,
                Atom::num(1),
            )),
        ],
        Vec::new(),
        Vec::new(),
    );
    let got = evaluate_factorized_vacuum(&vakint, &settings, &v, &Atom::num(1)).unwrap();
    assert_eq!(got.backend, VacuumBackend::Scaleless);
    assert!(got.vakint_value.is_zero());
    let v = value(
        vec![Some(1), Some(2)],
        Vec::new(),
        vec![
            edge(1, 1, 2, (1, 2), &[1, 0], LineKind::Scalar, 1, Atom::num(1)),
            edge(2, 1, 2, (3, 4), &[0, 1], LineKind::Scalar, 1, Atom::num(1)),
            massless(edge(
                3,
                2,
                1,
                (5, 6),
                &[1, 1],
                LineKind::Scalar,
                1,
                Atom::num(1),
            )),
        ],
        Vec::new(),
        Vec::new(),
    );
    let error = evaluate_factorized_vacuum(&vakint, &settings, &v, &Atom::num(1))
        .unwrap_err()
        .to_string();
    assert!(error.contains("2 massive lines among 3 lines"), "{error}");
}

#[test]
fn the_vacuum_mode_refuses_what_is_outside_its_scope() {
    // a propagator graph (an internal line carries the external momentum)
    let mut v = value(
        vec![Some(1)],
        vec![Some(20)],
        vec![
            edge(1, 0, 0, (1, 2), &[1, 1], LineKind::Scalar, 1, Atom::num(1)),
            leg(20, 0, 1, 1, 1),
        ],
        Vec::new(),
        Vec::new(),
    );
    assert!(contract_to_vakint_vacuum(&v).is_err());
    // two mass scales
    v.edges[0].momentum = vec![1, 0];
    let mut other = edge(2, 0, 0, (3, 4), &[1, 0], LineKind::Scalar, 1, Atom::num(1));
    other.mass_squared = atom("mother");
    v.edges.push(other);
    v.edges.sort_by_key(|e| e.id);
    assert!(contract_to_vakint_vacuum(&v).is_err());
}

/// The two-loop sunrise of `two_loop_sunrise_open_indices` (unmarked).
fn sunrise_value() -> FactorizedNumerator {
    let v0 = format!(
        "{}*{}*{}*{}*{}",
        q(1, &hedge(10)),
        q(2, &index(2, 8)),
        q(20, &index(2, 8)),
        q(2, &index(2, 9)),
        q(20, &index(2, 9))
    );
    let mut v = value(
        vec![Some(1), Some(2)],
        vec![Some(20)],
        vec![
            edge(
                1,
                1,
                2,
                (1, 2),
                &[1, 0, 0],
                LineKind::Scalar,
                1,
                Atom::num(1),
            ),
            edge(
                2,
                1,
                2,
                (3, 4),
                &[0, 1, 0],
                LineKind::Scalar,
                1,
                Atom::num(1),
            ),
            edge(
                3,
                2,
                1,
                (5, 6),
                &[1, 1, 0],
                LineKind::Scalar,
                1,
                atom(&q(3, &hedge(11))),
            ),
            leg(20, 1, 2, 1, 1),
        ],
        vec![vertex(1, atom(&v0)), vertex(2, Atom::num(1))],
        vec![atom(&hedge(10)), atom(&hedge(11))],
    );
    v.label = "2L sunrise".into();
    // a namespace-qualified mass (a marked record may not carry the bare
    // `muvsq`, read into vakint::)
    for e in &mut v.edges {
        if !e.is_external() {
            e.mass_squared = atom("helper_test::muvsq");
        }
    }
    v
}

/// the vacuum mode walks a MARKED value's own atoms (it never calls
/// `validate`): a reserved head inside an edge factor and a wildcard
/// dimension are refused; the marked value without the defect evaluates to
/// the unmarked one's value; an UNMARKED value is not walked (base).
#[test]
fn the_vacuum_mode_walks_a_marked_record() {
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    let run =
        |v: &FactorizedNumerator| evaluate_factorized_vacuum(&vakint, &settings, v, &Atom::num(1));
    let unmarked = sunrise_value();
    let mut marked = unmarked.clone();
    marked.record = Some(super::super::DirectRecord {
        original_cycles: None,
        depth: None,
        weights: Vec::new(),
    });
    assert!(super::super::is_marked(&marked));
    assert!(
        (&run(&marked).unwrap().value - &run(&unmarked).unwrap().value)
            .expand()
            .is_zero()
    );
    let graph = |result: Result<VacuumValue>| match result {
        Err(FactorizedError::Graph { detail }) => detail,
        other => panic!("{other:?}"),
    };
    for (name, head) in [
        ("vakint::dot(vakint::k(1),vakint::k(1))", "vakint::dot"),
        ("vakint::topo(1)", "vakint::topo"),
    ] {
        let mut v = marked.clone();
        v.edges[0].factor = &v.edges[0].factor * atom(name);
        assert_eq!(
            graph(run(&v)),
            format!(
                "reserved symbol {head} in edge 1 factor: the vakint:: namespace is reserved for vakint's internal symbols; a name written without a namespace is read into vakint::"
            )
        );
        // unmarked: not walked (the base behaviour)
        let mut u = unmarked.clone();
        u.edges[0].factor = &u.edges[0].factor * atom(name);
        assert!(
            !matches!(run(&u), Err(FactorizedError::Graph { ref detail }) if detail.starts_with("reserved symbol")),
            "an unmarked value was walked"
        );
    }
    let mut v = marked.clone();
    v.dimension = symbolica::symbol!("UFO::D_");
    assert_eq!(
        graph(run(&v)),
        "a symbol ending in _ cannot be used as dimension: UFO::D_ is a pattern wildcard"
    );
    // the streamed variant and the pub input function walk it too
    let mut v = marked.clone();
    v.edges[0].factor = &v.edges[0].factor * atom("vakint::topo(1)");
    assert!(
        graph(evaluate_factorized_vacuum_streamed(
            &vakint,
            &settings,
            &v,
            &Atom::num(1),
            Streaming::Pieces(2)
        ))
        .starts_with("reserved symbol vakint::topo")
    );
    assert!(matches!(
        vakint_vacuum_input(&settings, &v, &Atom::num(1)),
        Err(FactorizedError::Graph { .. })
    ));
}

/// THE RESULT CHECK on MARKED massive vacuum values: the unit-mass two-loop
/// sunrise, the three-loop banana and the three-loop six-line parent, every
/// line massive (mass witness::msq), marked as v3 direct records, through the
/// vacuum entry in Symbolic and in Numerical mode: no result-check error (the
/// massive-vacuum constants are vakint's output vocabulary); the vakint
/// symbols of the values are printed (`VACUUM_SYMBOLS`).
#[test]
#[ignore = "massive two- and three-loop vacuum values in two modes"]
fn marked_massive_vacuum_values_pass_the_result_check() {
    /// A graph: its name, its lines (id, source, target, loop momentum
    /// coefficients) and its loop count.
    type Graph = (&'static str, Vec<(usize, usize, usize, Vec<i64>)>, usize);
    let graphs: [Graph; 3] = [
        (
            "2L sunrise",
            vec![
                (1, 1, 2, vec![1, 0]),
                (2, 1, 2, vec![0, 1]),
                (3, 2, 1, vec![1, 1]),
            ],
            2,
        ),
        (
            "3L banana",
            vec![
                (1, 1, 2, vec![1, 0, 0]),
                (2, 1, 2, vec![0, 1, 0]),
                (3, 1, 2, vec![0, 0, 1]),
                (4, 2, 1, vec![1, 1, 1]),
            ],
            2,
        ),
        (
            "3L six-line parent",
            vec![
                (1, 1, 2, vec![1, 0, 0]),
                (2, 2, 3, vec![0, 1, 0]),
                (3, 3, 1, vec![0, 0, 1]),
                (4, 1, 4, vec![-1, 0, 1]),
                (5, 2, 4, vec![1, -1, 0]),
                (6, 3, 4, vec![0, 1, -1]),
            ],
            4,
        ),
    ];
    let vakint = Vakint::new().unwrap();
    let mut seen = std::collections::BTreeSet::new();
    for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
        let settings = VakintSettings {
            evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
                RustRedEvaluationOptions { master_mode: mode },
            )]),
            ..no_form_settings()
        };
        for (name, routes, vertices) in &graphs {
            let loops = routes[0].3.len();
            let edges = routes
                .iter()
                .map(|(id, s, t, m)| {
                    let mut e = edge(
                        *id,
                        *s,
                        *t,
                        (2 * id, 2 * id + 1),
                        m,
                        LineKind::Scalar,
                        1,
                        Atom::num(1),
                    );
                    e.mass_squared = atom("witness::msq");
                    e
                })
                .collect();
            let mut v = value(
                (1..=loops).map(Some).collect(),
                Vec::new(),
                edges,
                (1..=*vertices).map(|i| vertex(i, Atom::num(1))).collect(),
                Vec::new(),
            );
            v.label = format!("{name}, every line massive");
            v.record = Some(super::super::DirectRecord {
                original_cycles: None,
                depth: None,
                weights: Vec::new(),
            });
            let got = evaluate_factorized_vacuum(&vakint, &settings, &v, &Atom::num(1))
                .unwrap_or_else(|e| panic!("{mode:?} {name}: {e}"));
            assert!(!got.value.is_zero(), "{mode:?} {name}");
            got.value.as_view().visitor(&mut |part| {
                let symbol = match part {
                    AtomView::Var(x) => Some(x.get_symbol()),
                    AtomView::Fun(f) => Some(f.get_symbol()),
                    _ => None,
                };
                if let Some(symbol) = symbol
                    && symbol.get_name().starts_with("vakint::")
                {
                    seen.insert(format!("{mode:?} {}", symbol.get_name()));
                }
                true
            });
        }
    }
    eprintln!("VACUUM_SYMBOLS {seen:?}");
}

/// The BOUNDS reach the vacuum entry, typed and through the text form (the
/// vacuum mode never calls `validate`): a marked two-loop massive sunrise
/// with its record depth usize::MAX, an edge id or a vertex id of
/// i64::MAX + 1, an edge power or a momentum coefficient of i64::MIN or
/// i64::MAX (also 2^31 + 1), and with 1/P(x) (P identically zero) in a vertex
/// factor: each refused before any evaluation (no panic), with the bound's
/// text; the unchanged value and the bound itself (2^31) are accepted.
#[test]
fn the_bounds_reach_the_vacuum_entry_typed_and_through_text() {
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    let edges = [
        (1, 1, 2, vec![1, 0]),
        (2, 1, 2, vec![0, 1]),
        (3, 2, 1, vec![1, 1]),
    ]
    .iter()
    .map(|(id, s, t, m)| {
        let mut e = edge(
            *id,
            *s,
            *t,
            (2 * id, 2 * id + 1),
            m,
            LineKind::Scalar,
            1,
            Atom::num(1),
        );
        e.mass_squared = atom("witness::msq");
        e
    })
    .collect();
    let mut base = value(
        vec![Some(1), Some(2)],
        Vec::new(),
        edges,
        (1..=2).map(|i| vertex(i, Atom::num(1))).collect(),
        Vec::new(),
    );
    base.label = "2L sunrise, every line massive".into();
    base.record = Some(super::super::DirectRecord {
        original_cycles: None,
        depth: None,
        weights: Vec::new(),
    });
    let big = i64::MAX as usize + 1;
    let renumber_vertex = |v: &mut FactorizedNumerator, id: usize| {
        let old = v.vertices[1].id;
        v.vertices[1].id = id;
        for e in &mut v.edges {
            for end in [&mut e.source, &mut e.target] {
                if *end == super::super::Endpoint::Vertex(old) {
                    *end = super::super::Endpoint::Vertex(id);
                }
            }
        }
    };
    type Change = Box<dyn Fn(&mut FactorizedNumerator)>;
    let cases: Vec<(&str, Change, &str)> = vec![
        (
            "depth usize::MAX",
            Box::new(|v| v.record.as_mut().unwrap().depth = Some(usize::MAX)),
            "the depth",
        ),
        (
            "edge id i64::MAX + 1",
            Box::new(move |v| v.edges[2].id = big),
            "the edge and vertex ids",
        ),
        (
            "vertex id i64::MAX + 1",
            Box::new(move |v| renumber_vertex(v, big)),
            "the edge and vertex ids",
        ),
        (
            "edge power i64::MIN",
            Box::new(|v| v.edges[0].power = i64::MIN),
            "power",
        ),
        (
            "edge power i64::MAX",
            Box::new(|v| v.edges[0].power = i64::MAX),
            "power",
        ),
        (
            "edge power 2^31 + 1",
            Box::new(|v| v.edges[0].power = (1 << 31) + 1),
            "power",
        ),
        (
            "momentum coefficient i64::MIN",
            Box::new(|v| v.edges[0].momentum[0] = i64::MIN),
            "momentum coefficient",
        ),
        (
            "momentum coefficient i64::MAX",
            Box::new(|v| v.edges[0].momentum[0] = i64::MAX),
            "momentum coefficient",
        ),
        (
            "original_cycles with a loop sign applied twice",
            Box::new(|v| {
                v.record.as_mut().unwrap().original_cycles = Some((0, 0));
                v.prefactor.loop_sign = -1;
            }),
            "with original_cycles the weights are the caller's",
        ),
        (
            "a weight applied by vakint other than prefactor_scalars",
            Box::new(|v| {
                v.record.as_mut().unwrap().weights = vec![("scalars".into(), true, Atom::num(2))]
            }),
            "weight scalars applied_by=vakint 2",
        ),
        (
            "an exponent beyond 64 in a vertex factor",
            Box::new(|v| v.vertices[0].factor = atom("1/((1+UFO::x)^1000000000-UFO::y)")),
            "exceeds 64 in modulus",
        ),
        (
            "a caller-written vakint::slash in a vertex factor",
            Box::new(|v| v.vertices[0].factor = atom("vakint::slash(1,1)")),
            "slash",
        ),
        (
            "1/P(x) in a vertex factor",
            Box::new(|v| {
                v.vertices[0].factor = atom("1/((witness::x-3)^2-witness::x^2+6*witness::x-9)")
            }),
            "a denominator vanishes identically",
        ),
    ];
    // an EXTERNAL LEG of power 2^31 + 1 (the momenta get the external
    // column): the bound covers every edge, refused before any other rule
    {
        let mut v = base.clone();
        for e in &mut v.edges {
            e.momentum.push(0);
        }
        let mut leg = v.edges[0].clone();
        leg.id = 4;
        leg.target = super::super::Endpoint::External;
        leg.target_hedge = None;
        leg.momentum = vec![0, 0, 1];
        leg.power = (1 << 31) + 1;
        v.edges.push(leg);
        v.external_edges = vec![Some(4)];
        match evaluate_factorized_vacuum(&vakint, &settings, &v, &Atom::num(1)) {
            Err(e) => assert!(e.to_string().contains("power"), "external leg: {e}"),
            Ok(_) => panic!("external leg of power 2^31 + 1: accepted"),
        }
    }
    for (what, change, text) in &cases {
        let mut v = base.clone();
        change(&mut v);
        // the public vacuum input functions and builders: refused too
        for (function, result) in [
            (
                "vakint_vacuum_input",
                vakint_vacuum_input(&settings, &v, &Atom::num(1)).map(|_| ()),
            ),
            (
                "vakint_vacuum_input_streamed",
                vakint_vacuum_input_streamed(&settings, &v, &Atom::num(1), Streaming::Pieces(2))
                    .map(|_| ()),
            ),
            (
                "contract_to_vakint_vacuum",
                contract_to_vakint_vacuum(&v).map(|_| ()),
            ),
            (
                "contract_to_vakint_vacuum_streamed",
                contract_to_vakint_vacuum_streamed(&settings, &v, 2).map(|_| ()),
            ),
        ] {
            // the builders take no settings and no prefactor: the shape and
            // bound rules of validate_vacuum (the exponent and slash cases
            // included); the input functions the entry checks too
            match result {
                Err(e) => assert!(e.to_string().contains(text), "{what} ({function}): {e}"),
                Ok(()) => panic!("{what} ({function}): accepted"),
            }
        }
        // typed (within seconds: the shape rules run first)
        let started = std::time::Instant::now();
        let typed = evaluate_factorized_vacuum(&vakint, &settings, &v, &Atom::num(1));
        assert!(
            started.elapsed().as_secs() < 10,
            "{what}: {:?}",
            started.elapsed()
        );
        match typed {
            Err(e) => assert!(e.to_string().contains(text), "{what} (typed): {e}"),
            Ok(_) => panic!("{what} (typed): accepted"),
        }
        // through the vacuum mode's text form: refused when written, read or
        // evaluated
        let refused = match v.to_text_vacuum() {
            Err(_) => true,
            Ok(written) => match FactorizedNumerator::from_text_vacuum(&written) {
                Err(_) => true,
                Ok(read) => {
                    evaluate_factorized_vacuum(&vakint, &settings, &read, &Atom::num(1)).is_err()
                }
            },
        };
        assert!(refused, "{what} (text): accepted");
    }
    // the bound itself is accepted (the value is evaluated)
    let mut v = base.clone();
    v.edges[0].power = 1 << 31;
    assert!(v.check_marked_bounds(true).is_ok());
    evaluate_factorized_vacuum(&vakint, &settings, &base, &Atom::num(1)).unwrap();
}

/// A marked DIRECT value whose projector carries a power of p^2 needs an
/// external momentum: the massive sunrise (no external leg) with the
/// projector 1 and p2_power -1 is refused by validation ("p2_power without an
/// external momentum"); with p2_power 0 it is accepted.
#[test]
fn p2_power_needs_an_external_momentum_on_the_direct_kind() {
    let edges = [
        (1, 1, 2, vec![1, 0]),
        (2, 1, 2, vec![0, 1]),
        (3, 2, 1, vec![1, 1]),
    ]
    .iter()
    .map(|(id, s, t, m)| {
        let mut e = edge(
            *id,
            *s,
            *t,
            (2 * id, 2 * id + 1),
            m,
            LineKind::Scalar,
            1,
            Atom::num(1),
        );
        e.mass_squared = atom("witness::msq");
        e
    })
    .collect();
    let mut v = value(
        vec![Some(1), Some(2)],
        Vec::new(),
        edges,
        (1..=2).map(|i| vertex(i, Atom::num(1))).collect(),
        Vec::new(),
    );
    v.record = Some(super::super::DirectRecord {
        original_cycles: None,
        depth: None,
        weights: Vec::new(),
    });
    v.projector = Some(Projector {
        tensor: Atom::num(1),
        p2_power: -1,
    });
    match v.validate() {
        Err(e) => assert!(
            e.to_string()
                .contains("p2_power without an external momentum"),
            "{e}"
        ),
        Ok(()) => panic!("accepted"),
    }
}

/// THE WEIGHTS TABLE on the vacuum kind (a marked two-loop massive sunrise),
/// typed (the vacuum mode's validation, and the vacuum entry for the
/// refusals) and through text: every cell as the table says.
#[test]
fn every_cell_of_the_weights_table_holds_for_the_vacuum_kind() {
    use super::super::insertion_records_tests::{
        text_of_weight_cell, weight_cells, with_weight_cell,
    };
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    let edges = [
        (1, 1, 2, vec![1, 0]),
        (2, 1, 2, vec![0, 1]),
        (3, 2, 1, vec![1, 1]),
    ]
    .iter()
    .map(|(id, s, t, m)| {
        let mut e = edge(
            *id,
            *s,
            *t,
            (2 * id, 2 * id + 1),
            m,
            LineKind::Scalar,
            1,
            Atom::num(1),
        );
        e.mass_squared = atom("witness::msq");
        e
    })
    .collect();
    let mut base = value(
        vec![Some(1), Some(2)],
        Vec::new(),
        edges,
        (1..=2).map(|i| vertex(i, Atom::num(1))).collect(),
        Vec::new(),
    );
    base.record = Some(super::super::DirectRecord {
        original_cycles: None,
        depth: None,
        weights: Vec::new(),
    });
    let mut wrong = Vec::new();
    for cell in weight_cells() {
        let v = with_weight_cell(&base, &cell);
        let typed = contract_to_vakint_vacuum(&v).map(|_| ());
        if typed.is_ok() != cell.accepted {
            wrong.push(format!("typed {}: {typed:?}", cell.label));
        }
        let text =
            FactorizedNumerator::from_text_vacuum(&text_of_weight_cell(&base, &cell)).map(|_| ());
        if text.is_ok() != cell.accepted {
            wrong.push(format!("text {}: {text:?}", cell.label));
        }
        if !cell.accepted
            && evaluate_factorized_vacuum(&vakint, &settings, &v, &Atom::num(1)).is_ok()
        {
            wrong.push(format!("vacuum entry {}: accepted", cell.label));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// THE ADAPTED K5: the vendored L2-17 K5 direct record with its
/// two loop momenta, ports, factors and insertion kept, every internal line
/// given the one mass scale of the K2 control and its external momentum
/// coefficients set to 0: a valid vacuum-mode value (the vacuum mode checks
/// no momentum conservation at an external leg) that the general rules
/// refuse (conservation at vertex 0).
fn adapted_k5() -> FactorizedNumerator {
    let k2 = FactorizedNumerator::from_text(include_str!("../fixtures/wh-k2-child-ins.record.txt"))
        .unwrap();
    let FactorizedKind::Closure(spec) = &k2.kind else {
        panic!("the K2 control is a closure record")
    };
    let mass = spec.mass_squared.clone();
    let mut v = FactorizedNumerator::from_text(include_str!("../fixtures/wh-k5-direct.record.txt"))
        .unwrap();
    let loops = v.loops();
    for e in &mut v.edges {
        if !e.is_external() {
            e.momentum[loops..].fill(0);
            e.mass_squared = mass.clone();
        }
    }
    v
}

/// ONE VALIDATION PER MODE, the vacuum mode. The BUILDERS
/// (`contract_to_vakint_vacuum`, streamed) take no settings: they accept a
/// value <=> `to_text_vacuum` writes it (when refused: EXACTLY the builder's
/// error) <=> `from_text_vacuum` reads the text back, the read value is
/// written to the same text and every vacuum function gives it the same
/// result. The INPUT FUNCTIONS (`vakint_vacuum_input`, streamed; hence the
/// evaluation entries) add the SETTINGS RULES (master modes, the settings' ε
/// and scale names, the fields finite with the settings' ε, the number of
/// terms against the record's depth, the prefactor argument), which no
/// writer can run: they accept => the writer writes; the writer writes and
/// the settings rules hold => they accept (here: the settings' number of
/// terms is the record's depth); a written value refused by the depth rule
/// alone is a named case. The diagnostic text of every value is refused by
/// both readers (its schema line). Over the
/// unmarked and the marked sunrise, two refused marked sunrises (a reserved
/// head, a wildcard dimension), the massive sunrise with every cell of the
/// weights table and with two mass scales, and the ADAPTED K5
/// (named: written byte-identical to the text `to_text` wrote before it validated,
/// SHA-256 aadb5f5b…; refused by `to_text` and `from_text` with the general
/// rules' error) and the adapted K5 with two mass scales (refused).
#[test]
fn to_text_vacuum_refuses_exactly_what_the_vacuum_entry_refuses_and_round_trips_the_rest() {
    use super::super::insertion_records_tests::{weight_cells, with_weight_cell};
    use sha2::{Digest, Sha256};
    let settings = no_form_settings();
    let one = Atom::num(1);
    let unmarked = sunrise_value();
    let mut marked = unmarked.clone();
    marked.record = Some(super::super::DirectRecord {
        original_cycles: None,
        depth: None,
        weights: Vec::new(),
    });
    let mut reserved = marked.clone();
    reserved.edges[0].factor = &reserved.edges[0].factor * atom("vakint::topo(1)");
    let mut wildcard = marked.clone();
    wildcard.dimension = symbolica::symbol!("UFO::D_");
    let mut massive = value(
        vec![Some(1), Some(2)],
        Vec::new(),
        [
            (1, 1, 2, vec![1, 0]),
            (2, 1, 2, vec![0, 1]),
            (3, 2, 1, vec![1, 1]),
        ]
        .iter()
        .map(|(id, s, t, m)| {
            let mut e = edge(
                *id,
                *s,
                *t,
                (2 * id, 2 * id + 1),
                m,
                LineKind::Scalar,
                1,
                Atom::num(1),
            );
            e.mass_squared = atom("witness::msq");
            e
        })
        .collect(),
        (1..=2).map(|i| vertex(i, Atom::num(1))).collect(),
        Vec::new(),
    );
    massive.record = marked.record.clone();
    let mut two_scales = massive.clone();
    two_scales.edges[2].mass_squared = atom("witness::msq2");
    let k5 = adapted_k5();
    let mut k5_two_scales = k5.clone();
    let internal = k5_two_scales
        .edges
        .iter()
        .position(|e| !e.is_external())
        .unwrap();
    k5_two_scales.edges[internal].mass_squared = atom("witness::msq2");
    let mut cases: Vec<(String, FactorizedNumerator, Option<bool>)> = vec![
        ("the unmarked sunrise".into(), unmarked, Some(true)),
        ("the marked sunrise".into(), marked, Some(true)),
        (
            "a reserved head in an edge factor".into(),
            reserved,
            Some(false),
        ),
        ("a wildcard dimension".into(), wildcard, Some(false)),
        ("the massive sunrise".into(), massive.clone(), Some(true)),
        (
            "the massive sunrise, two mass scales".into(),
            two_scales,
            Some(false),
        ),
        ("THE ADAPTED K5".into(), k5.clone(), Some(true)),
        (
            "the adapted K5, two mass scales".into(),
            k5_two_scales,
            Some(false),
        ),
    ];
    // the record strings (one rule: what the writer would refuse)
    let mut v = massive.clone();
    v.vertices[0].rule = String::new();
    cases.push(("an empty vertex rule".into(), v, Some(false)));
    let mut v = massive.clone();
    v.vertices[0].rule = "A\rB".into();
    cases.push(("a vertex rule with a CR".into(), v, Some(false)));
    let mut v = massive.clone();
    v.edges[0].particle = " x".into();
    cases.push(("a particle with a leading space".into(), v, Some(false)));
    let mut v = massive.clone();
    v.label = "a\u{0}b".into();
    cases.push(("a label with a NUL".into(), v, Some(false)));
    let mut v = massive.clone();
    v.label = "sunrise ≤ 3 loops, route=x".into();
    cases.push(("a label with non-ASCII, '=' and ','".into(), v, Some(true)));
    for cell in weight_cells() {
        cases.push((
            format!("the massive sunrise, weights cell {}", cell.label),
            with_weight_cell(&massive, &cell),
            Some(cell.accepted),
        ));
    }
    let debug = |r: &std::result::Result<(), FactorizedError>| format!("{r:?}");
    let mut wrong = Vec::new();
    for (label, v, expected) in &cases {
        // the settings rules hold: the number of terms is the record's depth
        let settings = VakintSettings {
            number_of_terms_in_epsilon_expansion: v
                .record
                .as_ref()
                .and_then(|r| r.depth)
                .map_or(settings.number_of_terms_in_epsilon_expansion, |d| d as i64),
            ..settings.clone()
        };
        let settings = &settings;
        let built = contract_to_vakint_vacuum(v);
        let others = [
            (
                "contract_to_vakint_vacuum_streamed",
                contract_to_vakint_vacuum_streamed(settings, v, 2).map(|(a, _, _)| a),
            ),
            (
                "vakint_vacuum_input",
                vakint_vacuum_input(settings, v, &one).map(|(a, _)| a),
            ),
            (
                "vakint_vacuum_input_streamed",
                vakint_vacuum_input_streamed(settings, v, &one, Streaming::Pieces(2))
                    .map(|(a, _, _)| a),
            ),
        ];
        let written = v.to_text_vacuum();
        if let Some(e) = expected
            && built.is_ok() != *e
        {
            wrong.push(format!(
                "{label}: the builder {built:?}, expected accepted={e}"
            ));
        }
        for (name, r) in &others {
            if r.is_ok() != built.is_ok() {
                wrong.push(format!("{label}: {name} {r:?} but the builder {built:?}"));
            }
        }
        match (&built, &written) {
            (Err(b), Err(w)) => {
                if format!("{b:?}") != format!("{w:?}") {
                    wrong.push(format!(
                        "{label}: the writer's error {w:?}, the builder's {b:?}"
                    ));
                }
            }
            (Ok(_), Err(w)) => wrong.push(format!("{label}: accepted, not written: {w:?}")),
            (Err(b), Ok(_)) => wrong.push(format!("{label}: refused ({b:?}), written")),
            (Ok((a, _)), Ok(text)) => match FactorizedNumerator::from_text_vacuum(text) {
                Err(e) => wrong.push(format!("{label}: written, not read: {e:?}")),
                Ok(read) => {
                    if read.to_text_vacuum().as_ref().ok() != Some(text) {
                        wrong.push(format!("{label}: the read value is written otherwise"));
                    }
                    if contract_to_vakint_vacuum(&read)
                        .map(|(x, _)| x)
                        .as_ref()
                        .ok()
                        != Some(a)
                    {
                        wrong.push(format!("{label}: the read value builds another scalar"));
                    }
                    let again = [
                        contract_to_vakint_vacuum_streamed(settings, &read, 2).map(|(x, _, _)| x),
                        vakint_vacuum_input(settings, &read, &one).map(|(x, _)| x),
                        vakint_vacuum_input_streamed(settings, &read, &one, Streaming::Pieces(2))
                            .map(|(x, _, _)| x),
                    ];
                    for ((name, before), after) in others.iter().zip(again) {
                        if before.as_ref().ok() != after.as_ref().ok() {
                            wrong.push(format!("{label}: {name} differs on the read value"));
                        }
                    }
                }
            },
        }
        // the diagnostic text: never read, by either reader
        if let Ok(diagnostic) = v.to_text_unvalidated_for_diagnostics() {
            for (reader, r) in [
                (
                    "from_text",
                    FactorizedNumerator::from_text(&diagnostic).map(|_| ()),
                ),
                (
                    "from_text_vacuum",
                    FactorizedNumerator::from_text_vacuum(&diagnostic).map(|_| ()),
                ),
            ] {
                // marked: the diagnostic schema refusal; unmarked (v1): the
                // base's unknown schema refusal
                let refused = match &r {
                    Err(FactorizedError::TextSyntax { line: 1, detail }) => detail
                        .contains(".unvalidated: the text of to_text_unvalidated_for_diagnostics"),
                    Err(FactorizedError::TextSchema { line: 1, found }) => {
                        !super::super::is_marked(v)
                            && found == "pint6.factorized-numerator.v1.unvalidated"
                    }
                    _ => false,
                };
                if !refused {
                    wrong.push(format!("{label}: {reader} on the diagnostic text: {r:?}"));
                }
            }
        }
    }
    // THE ADAPTED K5 by name: the bytes to_text wrote before it validated; the general
    // writer and reader refuse it with the general rules' error (the bytes
    // carry the K2 control's closing mass: rstar_mass_squared since R*
    // rearranges the mass, lane-taylor)
    let text = k5.to_text_vacuum().unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(text.as_bytes())),
        "b981bc469611b415433031be68e57a04dcaf33fc8133d3bbad07ba62adc34f75",
        "{text}"
    );
    let general = debug(&k5.validate());
    assert!(general.contains("MomentumNotConserved"), "{general}");
    assert_eq!(debug(&k5.to_text().map(|_| ())), general);
    assert!(FactorizedNumerator::from_text(&text).is_err());
    assert_eq!(FactorizedNumerator::parse_text(&text).unwrap(), k5);
    // THE ASYMMETRY: the input functions run the settings rules too, which no
    // writer can: the adapted K5 (depth 2) is written, and refused by the
    // input functions with 3 terms by exactly the depth rule
    let three = VakintSettings {
        number_of_terms_in_epsilon_expansion: 3,
        ..settings.clone()
    };
    for r in [
        vakint_vacuum_input(&three, &k5, &one).map(|_| ()),
        vakint_vacuum_input_streamed(&three, &k5, &one, Streaming::Pieces(2)).map(|_| ()),
    ] {
        assert_eq!(
            debug(&r),
            debug(&Err(FactorizedError::Graph {
                detail: "the depth 2 of the record differs from the settings' number of terms 3 (they must be equal)".into()
            }))
        );
    }
    eprintln!("VACUUM WRITER {} cases, {} wrong", cases.len(), wrong.len());
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// THE GENERAL CONTRACT IN THE VACUUM MODE, for a marked value: each rule the
/// vacuum mode applies from the general contract refuses a marked vacuum
/// value that breaks it, at the vacuum builder and in `to_text_vacuum`, with
/// that rule's error (the same as the general rules give): a LOOP momentum
/// not conserved at a vertex (`MomentumNotConserved`), an index three times
/// in one factor (the per-factor index analysis, `IndexOverContracted`), a
/// vertex factor with a slot of a half-edge at another vertex (locality,
/// `IndexNotLocal`), a slot never contracted and not a port (contraction,
/// `IndexUncontracted`), a fermion edge's gamma with row and column swapped
/// (fermion orientation, `FermionOrientation`), an edge to a vertex the
/// record does not list (structure, `Graph`). The external components are
/// not conserved: the adapted K5 is accepted (its legs carry p(1), no
/// internal line does).
#[test]
fn the_vacuum_mode_applies_the_general_contract_with_the_loop_momenta_conserved() {
    let marked = |mut v: FactorizedNumerator| {
        v.record = Some(super::super::DirectRecord {
            original_cycles: None,
            depth: None,
            weights: Vec::new(),
        });
        for e in &mut v.edges {
            if !e.is_external() {
                e.mass_squared = atom("helper_test::muvsq");
            }
        }
        v
    };
    // the massive sunrise: edges e = 1, 2 (1 -> 2), 3 (2 -> 1), half-edges
    // (2e, 2e + 1); vertices 1 and 2
    let sunrise = marked(value(
        vec![Some(1), Some(2)],
        Vec::new(),
        [
            (1, 1, 2, vec![1, 0]),
            (2, 1, 2, vec![0, 1]),
            (3, 2, 1, vec![1, 1]),
        ]
        .iter()
        .map(|(id, s, t, m)| {
            edge(
                *id,
                *s,
                *t,
                (2 * id, 2 * id + 1),
                m,
                LineKind::Scalar,
                1,
                Atom::num(1),
            )
        })
        .collect(),
        (1..=2).map(|i| vertex(i, Atom::num(1))).collect(),
        Vec::new(),
    ));
    contract_to_vakint_vacuum(&sunrise).map(|_| ()).unwrap();
    // the one-loop fermion trace with two open ports, marked and massive
    let slash = |e: usize, hs: usize, ht: usize| {
        let mu = index(e, 1);
        atom(&format!("{}*{}", q(e, &mu), gamma(ht, hs, &mu)))
    };
    let trace = marked(value(
        vec![Some(1)],
        Vec::new(),
        vec![
            edge(1, 0, 1, (1, 2), &[1], LineKind::Fermion, 1, slash(1, 1, 2)),
            edge(2, 1, 0, (3, 4), &[1], LineKind::Fermion, 1, slash(2, 3, 4)),
        ],
        vec![
            vertex(0, atom(&gamma(1, 4, &hedge(10)))),
            vertex(1, atom(&gamma(3, 2, &hedge(11)))),
        ],
        vec![atom(&hedge(10)), atom(&hedge(11))],
    ));
    // one closed fermion loop
    let mut trace = trace;
    trace.prefactor.loop_sign = -1;
    trace.prefactor.nf_power = 1;
    contract_to_vakint_vacuum(&trace).map(|_| ()).unwrap();
    let slot = hedge;
    type Expected = fn(&FactorizedError) -> bool;
    let mut cases: Vec<(&str, FactorizedNumerator, Expected)> = Vec::new();
    let mut v = sunrise.clone();
    v.edges[2].momentum = vec![1, 0];
    cases.push(("a loop momentum not conserved", v, |e| {
        matches!(e, FactorizedError::MomentumNotConserved { .. })
    }));
    let mut v = sunrise.clone();
    v.vertices[0].factor = atom(&format!(
        "{}*{}*{}",
        q(1, &slot(2)),
        q(2, &slot(2)),
        q(3, &slot(2))
    ));
    cases.push(("an index three times in one factor", v, |e| {
        matches!(e, FactorizedError::IndexOverContracted { .. })
    }));
    let mut v = sunrise.clone();
    v.vertices[0].factor = atom(&format!("{METRIC}({},{})", slot(2), slot(3)));
    v.edges[0].factor = atom(&format!("{METRIC}({},{})", slot(2), slot(3)));
    cases.push(("a vertex factor with a slot of another vertex", v, |e| {
        matches!(e, FactorizedError::IndexNotLocal { .. })
    }));
    let mut v = sunrise.clone();
    v.vertices[0].factor = atom(&q(1, &slot(2)));
    cases.push(("a slot never contracted, not a port", v, |e| {
        matches!(e, FactorizedError::IndexUncontracted { .. })
    }));
    let mut v = trace.clone();
    let mu = index(1, 1);
    v.edges[0].factor = atom(&format!("{}*{}", q(1, &mu), gamma(1, 2, &mu)));
    cases.push((
        "a fermion edge's gamma with row and column swapped",
        v,
        |e| matches!(e, FactorizedError::FermionOrientation { .. }),
    ));
    let mut v = sunrise.clone();
    v.vertices.truncate(1);
    cases.push(("an edge to a vertex the record does not list", v, |e| {
        matches!(e, FactorizedError::Graph { detail } if detail.ends_with("vertex 2 does not exist"))
    }));
    for (what, v, expected) in &cases {
        let built = contract_to_vakint_vacuum(v).map(|_| ()).unwrap_err();
        assert!(expected(&built), "{what}: {built:?}");
        assert_eq!(
            format!("{:?}", v.to_text_vacuum().unwrap_err()),
            format!("{built:?}"),
            "{what}"
        );
        assert_eq!(
            format!("{:?}", v.validate().unwrap_err()),
            format!("{built:?}"),
            "{what}: the general rules give the same error"
        );
    }
    // the external components are not conserved in the vacuum mode
    let k5 = adapted_k5();
    contract_to_vakint_vacuum(&k5).map(|_| ()).unwrap();
    assert!(matches!(
        k5.validate(),
        Err(FactorizedError::MomentumNotConserved { .. })
    ));
}

/// The one-loop massive doubled line of the vacuum p2_power witness (`leg`:
/// with the external leg 20 of p(1); `free`: without external momentum),
/// with the projector `1` and `p2_power`.
fn p2_witness(leg: bool, p2_power: i64) -> String {
    let (momenta, external, edges, line1, leg_lines, lines) = if leg {
        (
            "loops=1\texternals=1",
            "external\t1\tedge=20\n",
            2,
            "1,0",
            "edge\t20\tsource=ext\ttarget=0\thedges=-,120\tparticle=x\tline=vector\tpower=1\tmomentum=0,1\t0\nedge_factor\t20\t1\n",
            29,
        )
    } else {
        ("loops=1\texternals=0", "", 1, "1", "", 26)
    };
    format!(
        "schema\tpint6.factorized-numerator.v3\nlabel\twitness\nkind\tdirect\texternals=conserved\ndimension\tgammalooprs::{{}}::dim\nmomenta\t{momenta}\nloop\t1\tedge=1\n{external}edges\t{edges}\nedge\t1\tsource=0\ttarget=0\thedges=1,2\tparticle=x\tline=scalar\tpower=2\tmomentum={line1}\thelper_test::{{}}::mass_squared\nedge_factor\t1\t1\n{leg_lines}vertices\t1\nvertex\t0\trule=V\t1\nports\t0\nprojector\tp2_power={p2_power}\t1\nopen\t0\nprefactor\tloop_sign=1\tnf_power=0\nprefactor_overall\t1\nprefactor_scalars\t1\nprefactor_colour\t1\ncolour_branch\tnone\nclosure\tnone\ntaylor\tnone\nsofts\t0\noriginal_cycles\tfermion=0\tghost=0\ndepth\t2\ninsertions\t0\nlines\t{lines}\nend\n"
    )
}

/// THE VACUUM MODE DOES NOT APPLY p2_power: a marked vacuum value with a
/// projector power of p² (+1 and -1; with the external leg of p(1) and
/// without external momentum) was accepted and evaluated as if p2_power were
/// 0 (the pole i/(16 π² ε) where p² i/(16 π² ε) is meant): it is REFUSED, with
/// one text, by the builders, the input functions, the entries, to_text_vacuum
/// and from_text_vacuum; with p2_power 0 the same value is accepted and
/// written byte-identical to its text.
#[test]
fn the_vacuum_mode_refuses_a_projector_power_of_p_squared() {
    let vakint = Vakint::new().unwrap();
    let settings = VakintSettings {
        number_of_terms_in_epsilon_expansion: 2,
        ..no_form_settings()
    };
    let one = Atom::num(1);
    for leg in [true, false] {
        let text = p2_witness(leg, 0);
        let base = FactorizedNumerator::from_text_vacuum(&text).unwrap();
        assert_eq!(base.to_text_vacuum().unwrap(), text);
        evaluate_factorized_vacuum(&vakint, &settings, &base, &one).unwrap();
        for p2_power in [1, -1] {
            let expected = format!(
                "vacuum: projector p2_power={p2_power}: the vacuum mode does not apply (p²)^p2_power (write p² into the projector or a factor; p2_power must be 0)"
            );
            let mut v = base.clone();
            v.projector.as_mut().unwrap().p2_power = p2_power;
            let results = [
                ("to_text_vacuum", v.to_text_vacuum().map(|_| ())),
                (
                    "from_text_vacuum",
                    FactorizedNumerator::from_text_vacuum(&p2_witness(leg, p2_power)).map(|_| ()),
                ),
                (
                    "contract_to_vakint_vacuum",
                    contract_to_vakint_vacuum(&v).map(|_| ()),
                ),
                (
                    "contract_to_vakint_vacuum_streamed",
                    contract_to_vakint_vacuum_streamed(&settings, &v, 2).map(|_| ()),
                ),
                (
                    "vakint_vacuum_input",
                    vakint_vacuum_input(&settings, &v, &one).map(|_| ()),
                ),
                (
                    "vakint_vacuum_input_streamed",
                    vakint_vacuum_input_streamed(&settings, &v, &one, Streaming::Pieces(2))
                        .map(|_| ()),
                ),
                (
                    "evaluate_factorized_vacuum",
                    evaluate_factorized_vacuum(&vakint, &settings, &v, &one).map(|_| ()),
                ),
                (
                    "evaluate_factorized_vacuum_streamed",
                    evaluate_factorized_vacuum_streamed(
                        &vakint,
                        &settings,
                        &v,
                        &one,
                        Streaming::Pieces(2),
                    )
                    .map(|_| ()),
                ),
            ];
            for (what, r) in results {
                match r {
                    Err(FactorizedError::Graph { detail }) => {
                        assert_eq!(detail, expected, "{what} leg={leg}")
                    }
                    other => panic!("{what} leg={leg} p2_power={p2_power}: {other:?}"),
                }
            }
        }
    }
}

/// THE VACUUM VALUE DOES NOT DEPEND ON THE FIELDS IT DOES NOT READ, which the
/// format makes provenance (the label, an edge's particle, a vertex's rule,
/// the colour branch, which are informational): the marked massive sunrise
/// with each of them changed is accepted and evaluates to the same value.
#[test]
fn the_vacuum_value_does_not_depend_on_its_provenance_fields() {
    let vakint = Vakint::new().unwrap();
    let settings = no_form_settings();
    let one = Atom::num(1);
    let mut base = value(
        vec![Some(1), Some(2)],
        Vec::new(),
        [
            (1, 1, 2, vec![1, 0]),
            (2, 1, 2, vec![0, 1]),
            (3, 2, 1, vec![1, 1]),
        ]
        .iter()
        .map(|(id, s, t, m)| {
            let mut e = edge(
                *id,
                *s,
                *t,
                (2 * id, 2 * id + 1),
                m,
                LineKind::Scalar,
                1,
                Atom::num(1),
            );
            e.mass_squared = atom("witness::msq");
            e
        })
        .collect(),
        (1..=2).map(|i| vertex(i, Atom::num(1))).collect(),
        Vec::new(),
    );
    base.record = Some(super::super::DirectRecord {
        original_cycles: None,
        depth: None,
        weights: Vec::new(),
    });
    let reference = evaluate_factorized_vacuum(&vakint, &settings, &base, &one)
        .unwrap()
        .value;
    let mut variants = Vec::<(&str, FactorizedNumerator)>::new();
    let mut v = base.clone();
    v.label = "another label".into();
    variants.push(("the label", v));
    let mut v = base.clone();
    v.edges[0].particle = "phi".into();
    variants.push(("an edge's particle", v));
    let mut v = base.clone();
    v.vertices[0].rule = "V_other".into();
    variants.push(("a vertex's rule", v));
    let mut v = base.clone();
    v.colour_branch = Some(super::super::ColourBranchInfo {
        index: 1,
        count: 2,
        rows: vec![0, 1],
    });
    variants.push(("the colour branch", v));
    for (what, v) in variants {
        let got = evaluate_factorized_vacuum(&vakint, &settings, &v, &one)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .value;
        assert!((&got - &reference).expand().is_zero(), "{what}");
    }
}

/// A two-loop value with two open ports and an external leg (the sunrise of
/// [`two_loop_sunrise_open_indices`], factors unit): the mapping's lookup table.
fn two_loop_ports() -> FactorizedNumerator {
    let line = |id, s, t, h, momentum: &[i64]| {
        edge(id, s, t, h, momentum, LineKind::Scalar, 1, Atom::num(1))
    };
    value(
        vec![Some(1), Some(2)],
        vec![Some(20)],
        vec![
            line(1, 1, 2, (1, 2), &[1, 0, 0]),
            line(2, 1, 2, (3, 4), &[0, 1, 0]),
            line(3, 2, 1, (5, 6), &[1, 1, 0]),
            leg(20, 1, 2, 1, 1),
        ],
        vec![vertex(1, Atom::num(1))],
        vec![atom(&hedge(10)), atom(&hedge(11))],
    )
}

/// S3: [`map_to_vakint_vacuum`] with each distinct image computed once
/// ([`MemoImages`]) gives the atom the former per-occurrence computation
/// ([`FormerImages`]) gives, on an input where a memo key that dropped a
/// component would differ: dots of the pairs (1,2), (1,1), (2,3), (20,3), each
/// more than once; edge 3 at BOTH open ports; a metric between the ports.
#[test]
fn memoised_images_are_the_former_images() {
    let v = two_loop_ports();
    let compact = format!("{MINK}({DIM})");
    let dot = |a, b| format!("spenso::dot({},{})", q(a, &compact), q(b, &compact));
    let metric = format!("{METRIC}({},{})", hedge(10), hedge(11));
    let contracted = atom(&format!(
        "{d12}*{d11}^2 + 3*{d23}*{q3a}*{q3b} + {d203}*{d12}*{q1b} - 5*{d11}*{d23}*{q3a}^2 + {metric}*{d203}",
        d12 = dot(1, 2),
        d11 = dot(1, 1),
        d23 = dot(2, 3),
        d203 = dot(20, 3),
        q3a = q(3, &hedge(10)),
        q3b = q(3, &hedge(11)),
        q1b = q(1, &hedge(11)),
    ));
    let former = map_new_features(&v, &contracted, &FormerImages { value: &v }).unwrap();
    let memo = map_new_features(&v, &contracted, &MemoImages::new(&v)).unwrap();
    assert_eq!(memo, former);
    // the images themselves (the table the memo must not merge): one dot
    // per pair, edge 3 at port 9001 and at port 9002
    assert_eq!(
        former,
        atom(
            "dot(k(1),k(2))*dot(k(1),k(1))^2 + 3*dot(k(2),k(1)+k(2))*(k(1,9001)+k(2,9001))*(k(1,9002)+k(2,9002)) \
             + dot(p(1),k(1)+k(2))*dot(k(1),k(2))*k(1,9002) - 5*dot(k(1),k(1))*dot(k(2),k(1)+k(2))*(k(1,9001)+k(2,9001))^2 \
             + g(9001,9002)*dot(p(1),k(1)+k(2))"
        )
    );
}

/// S3: an unknown edge fails with the former message under both providers.
#[test]
fn memoised_images_fail_as_the_former_images() {
    let v = two_loop_ports();
    let compact = format!("{MINK}({DIM})");
    let contracted = atom(&format!(
        "spenso::dot({},{})",
        q(1, &compact),
        q(7, &compact)
    ));
    let former = map_new_features(&v, &contracted, &FormerImages { value: &v }).unwrap_err();
    let memo = map_new_features(&v, &contracted, &MemoImages::new(&v)).unwrap_err();
    assert_eq!(memo.to_string(), former.to_string());
    assert!(
        former.to_string().contains("a dot of unknown edges 1, 7"),
        "{former}"
    );
}
