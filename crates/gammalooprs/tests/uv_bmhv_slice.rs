//! Cases of the BMHV scheme in GammaLoop's UV forest that need fermion lines
//! (integration tests: the library's test build checks fermion lines).
//!
//! (vii) A pure Dirac word: the full word `gamma_mu gamma^mu` on an open spin
//! line times a unit-residue logarithmic bubble has the pole `(4 + h)/eps`
//! under rule alpha (every Dirac matrix in `4 + dh`), not `4/eps`; inside the
//! one-loop child of a two-loop parent that closes the spin line into a trace
//! with `gamma5` and four barred matrices, every key of the parent is
//! `(4 + h)` times the key of the same graph without the word.
//! Expected values are read from `tests/resources/uv_bmhv/slice_cases/`, with
//! their provenance.

#[path = "helpers/by_value.rs"]
mod by_value;

use gammalooprs::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        evaluation::{ForestRequest, evaluate_forest},
        settings::VakintSettings,
    },
};
use idenso::{dirac::AGS, tensor::SymbolicTensor};
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    symbol,
};

const MODEL: &str = include_str!("resources/uv_bmhv/toy_two_loop/toy_model.json");
const DIRAC_WORD: &str = include_str!("resources/uv_bmhv/slice_cases/dirac_word.dot");
const DIRAC_WORD_VALUE: &str = include_str!("resources/uv_bmhv/slice_cases/dirac_word.json");
const DIRAC_PARENT: &str = include_str!("resources/uv_bmhv/slice_cases/dirac_parent.dot");

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

fn bmhv() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: rustred(),
        ..Default::default()
    }
}

/// The per-loop factor `c` of GammaLoop's vacuum integrals relative to the
/// oracle's measure (see `uv_bmhv_toy.rs`).
fn per_loop_factor(settings: &VakintSettings) -> Atom {
    let parse = |text: &str| Atom::parse(text, "vakint", Default::default()).unwrap();
    let bind = |atom: Atom| {
        atom.replace(parse("n_loops"))
            .with(Atom::num(1))
            .replace(parse("log_mu_sq"))
            .with(Atom::Zero)
    };
    let msbar = bind(parse(
        &vakint::LoopNormalizationFactor::MSbar.to_expression(),
    ));
    let reference = bind(parse(
        &vakint::LoopNormalizationFactor::FMFTandMATAD.to_expression(),
    ));
    let epsilon = parse("eps");
    let AtomView::Var(epsilon) = epsilon.as_view() else {
        unreachable!("eps is a symbol")
    };
    let series = (msbar / reference)
        .series(epsilon.get_symbol(), Atom::Zero, 2)
        .unwrap();
    let mut leading = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power == 0 {
            leading = coefficient.clone();
        }
    }
    (leading * parse(&settings.additional_normalization)).expand()
}

/// GammaLoop's DOT reader keeps a vertex's explicit `num` and then drops its
/// `int_id` (`graph/vertex.rs`); FeynKit's diagrams, the production route of
/// the package (`Graph::from_feynkit`), carry both. The toy's graphs are DOT
/// files with explicit numerators, so the vertex rule named by each vertex's
/// `int_id` is restored here, as `Graph::from_feynkit` would set it.
fn attach_vertex_rules(graph: &mut Graph, dot: &str, model: &Model) {
    let mut rules = std::collections::HashMap::new();
    for line in dot.lines() {
        let line = line.trim();
        let (Some(open), Some(start)) = (line.find(" ["), line.find("int_id=\"")) else {
            continue;
        };
        if line[..open].contains("->") {
            continue;
        }
        let rest = &line[start + 8..];
        let end = rest.find('"').expect("a closed int_id");
        rules.insert(line[..open].trim().to_owned(), rest[..end].to_owned());
    }
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        if let Some(rule) = rules.get(&vertex.name.value) {
            vertex.vertex_rule = Some(model.vertex_rule_id(rule).expect("a rule of the toy model"));
        }
    }
}

/// (vii), open spin line: `Z = -c (4 + h)/eps` times the spinor identity of
/// the line (two propagators and no Minkowski square: no sign).
#[test]
fn bmhv_pure_dirac_word_on_an_open_line() {
    test_initialise().unwrap();
    let model = Model::from_json(MODEL).unwrap();
    let mut graphs: Vec<Graph> = DIRAC_WORD.into_finalized_runtime_graph(&model).unwrap();
    let mut graph = graphs.remove(0);
    attach_vertex_rules(&mut graph, DIRAC_WORD, &model);
    let evaluation = evaluate_forest(&mut graph, &model, &bmhv(), &ForestRequest::default())
        .unwrap_or_else(|error| panic!("{error:?}"));
    let eta = Atom::var(symbol!("UFO::eta"));
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in &evaluation.keys {
        value += coefficient * eta.pow(*r as i64) / Atom::var(GS.dim_epsilon).pow(*k as i64);
    }
    // The spinor structure: the value is a multiple of the line's identity;
    // its trace over the open spinor pair is 4 times that multiple.
    let fixture: serde_json::Value = serde_json::from_str(DIRAC_WORD_VALUE).unwrap();
    let expected = Atom::parse(
        fixture["pole"].as_str().unwrap(),
        "uv_bmhv_fixture",
        Default::default(),
    )
    .unwrap()
    .replace(Atom::var(symbol!("uv_bmhv_fixture::eta")))
    .with(eta.clone())
    .replace(Atom::var(symbol!("uv_bmhv_fixture::eps")))
    .with(Atom::var(GS.dim_epsilon));
    let c = per_loop_factor(&rustred());
    let text = value.to_canonical_string();
    let structure = SymbolicTensor::infer(value.expand())
        .map(|tensor| format!("{:?}", tensor.structure()))
        .unwrap_or_default();
    // The multiple of the line's identity `g(bis(..), bis(..))`.
    let scalar = value
        .replace(Atom::parse("spenso::g(x_,y_)", "uv_bmhv_slice", Default::default()).unwrap())
        .with(Atom::one())
        .expand();
    let difference = (&scalar - -(&c * &expected)).expand();
    assert!(
        difference.is_zero(),
        "the pure Dirac word: got {text} (structure {structure}), expected -c (4 - 2 eta)/eps times the identity"
    );
}

/// The keys of `dot` assembled as `sum_(r,k) key eta^r / eps^k`.
fn assembled(dot: &str, model: &Model) -> Atom {
    let mut graphs: Vec<Graph> = dot.into_finalized_runtime_graph(model).unwrap();
    let mut graph = graphs.remove(0);
    attach_vertex_rules(&mut graph, dot, model);
    let evaluation = evaluate_forest(&mut graph, model, &bmhv(), &ForestRequest::default())
        .unwrap_or_else(|error| panic!("{error:?}"));
    let eta = Atom::var(symbol!("UFO::eta"));
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in &evaluation.keys {
        value += coefficient * eta.pow(*r as i64) / Atom::var(GS.dim_epsilon).pow(*k as i64);
    }
    value.expand()
}

/// (vii), the parent: the word's vertex is the spin-line vertex of the
/// child (the `H` bubble), and the parent's fermion loop closes the line
/// through a vertex `gamma5 gbar^mu1 gbar^mu2 gbar^mu3 gbar^mu4` (four
/// distinct open `mink(4)` indices) with full slashed propagators. The word
/// is the `eps`-free scalar `4 + h` and `K_f(c X) = c K_f X`, so every key of
/// the parent equals `(4 + h) = (4 - 2 eta)` times the key of the same graph
/// with the identity in place of the word, and that value is non-zero. The
/// value itself is computed here, not typed. It is the first Dirac chain
/// with `gamma5` through Vakint's canonicalization and tensor reduction.
#[test]
fn bmhv_pure_dirac_word_in_a_child_of_a_chiral_trace() {
    test_initialise().unwrap();
    let model = Model::from_json(MODEL).unwrap();
    let word = "spenso::gamma(spenso::bis(4,hedge(7)),spenso::bis(4,uv_toy::s),spenso::mink(UFO::d,uv_toy::m))*spenso::gamma(spenso::bis(4,uv_toy::s),spenso::bis(4,hedge(10)),spenso::mink(UFO::d,uv_toy::m))";
    assert!(DIRAC_PARENT.contains(word));
    let identity = DIRAC_PARENT.replace(
        word,
        "spenso::g(spenso::bis(4,hedge(7)),spenso::bis(4,hedge(10)))",
    );
    let with_word = assembled(DIRAC_PARENT, &model);
    let without_word = assembled(&identity, &model);
    assert!(
        !without_word.is_zero(),
        "the parent without the word vanishes"
    );
    // The closed trace is reduced: no Dirac matrix is left, and every term
    // holds the Levi-Civita tensor of the four barred indices (the status of
    // the reduction is not trusted, the result is read).
    assert!(
        [AGS.gamma, AGS.gamma5, AGS.projp, AGS.projm]
            .iter()
            .all(|matrix| !without_word.contains_symbol(*matrix)),
        "a Dirac matrix is left in the closed chiral trace: {without_word}"
    );
    let summands = match without_word.as_view() {
        AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
        _ => vec![without_word.clone()],
    };
    // The tensor as the engine names it (`blocks::levi_civita_symbol`, the
    // one head of the written keys), not a text.
    let levi_civita = gammalooprs::uv::blocks::levi_civita_symbol();
    for term in summands {
        assert!(
            term.contains_symbol(levi_civita),
            "a term of the chiral trace without the Levi-Civita tensor: {term}"
        );
    }
    // The word's scalar `4 + h`: the open line's pole of the fixture (a
    // unit-residue bubble) times `eps`.
    let fixture: serde_json::Value = serde_json::from_str(DIRAC_WORD_VALUE).unwrap();
    let four_plus_h = (Atom::parse(
        fixture["pole"].as_str().unwrap(),
        "uv_bmhv_fixture",
        Default::default(),
    )
    .unwrap()
    .replace(Atom::var(symbol!("uv_bmhv_fixture::eta")))
    .with(Atom::var(symbol!("UFO::eta")))
        * Atom::var(symbol!("uv_bmhv_fixture::eps")))
    .expand();
    assert!(
        !four_plus_h.contains_symbol(symbol!("uv_bmhv_fixture::eps")),
        "the word's pole is not a simple pole: {four_plus_h}"
    );
    // By value through the engine's functions (`helpers/by_value.rs`).
    let expected = (&four_plus_h * &without_word).expand();
    assert_ne!(
        by_value::verdict(&bmhv(), &model, &with_word, &expected),
        by_value::Verdict::Different,
        "the parent with the word is not (4 - 2 eta) times the parent without it:\n  with    {with_word}\n  without {without_word}"
    );
}
