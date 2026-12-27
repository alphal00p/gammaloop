//! The direct (coloured-vertex) method in the BMHV scheme, option A, on abelian chiral QED
//! at one loop (`tests/resources/uv_bmhv/chiral_qed/`, the
//! fixtures of `uv_bmhv_chiral_qed.rs`, whose helpers this file copies)
//! through GammaLoop's public forest entry (`evaluate_forest`), on both
//! prefactor routes (`open_slot_threshold` 0 and 5).
//!
//! Expected direct values. The direct value of a graph is its tagged
//! value of `values.json` on the diagonal `eta = eps` with the `eps^0`
//! coefficient projected (`phat -> 0`), poles unprojected:
//! [`direct_expected`]. In particular `ghff1` gives the constant
//! `-i qbar_slash P_R` and no pole; `gha1` gives the pole `i qhat^2/(3 eps)`
//! and the constant `i qbar^2/3` (times `qbar_nu`).
//!
//! Units and the reading of open lines and slots: as `uv_bmhv_chiral_qed.rs`
//! (the keys are `-i^(1-L) c^L` times the Minkowski reference).

use std::collections::BTreeMap;

#[path = "helpers/barred_lines.rs"]
mod barred_lines;

use barred_lines::with_barred_lines;
use gammalooprs::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        evaluation::{
            ConstantCertificate, ForestEvaluation, ForestRequest, KeyForm, RecordLevel,
            evaluate_forest,
        },
        lorentz::{BmhvDirectSettings, DirectOption},
        settings::VakintSettings,
    },
};
use idenso::{
    CookMode, CookSettings,
    dirac::{AGS, BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraSettings, SymbolicTensor},
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, symbol,
};

const MODEL: &str = include_str!("resources/uv_bmhv/chiral_qed/chiral_qed_model.json");
const VALUES: &str = include_str!("resources/uv_bmhv/chiral_qed/values.json");

macro_rules! dot {
    ($name:literal) => {
        include_str!(concat!(
            "resources/uv_bmhv/chiral_qed/",
            $name,
            ".dot"
        ))
    };
}

fn ufo(name: &str) -> Symbol {
    symbol!(format!("UFO::{name}"))
}

fn eta() -> Atom {
    Atom::var(ufo("eta"))
}

fn epsilon() -> Atom {
    Atom::var(GS.dim_epsilon)
}

fn model() -> Model {
    Model::from_json(MODEL).expect("the chiral-QED model loads")
}

/// GammaLoop's DOT reader keeps a vertex's explicit `num` and then drops its
/// `int_id` (`graph/vertex.rs`); the vertex rule named by each vertex's
/// `int_id` is restored here, as `Graph::from_feynkit` would set it (the
/// same helper as in `uv_bmhv_toy.rs`).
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
            vertex.vertex_rule = Some(
                model
                    .vertex_rule_id(rule)
                    .expect("a rule of the chiral-QED model"),
            );
        }
    }
}

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

/// Bookkeeping B*: the BMHV scheme with the symbols of the model's
/// `regularization` block and the default split guard, the pole part
/// everywhere, RustRed only. The guard counts the full gamma matrices of each
/// distinct Dirac structure of the integrated value (one monomial of tensor
/// objects, as the algebra receives it); every graph here passes at the
/// default.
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

/// The per-loop factor `c`: Vakint's `MSbar` normalisation divided by its
/// `FMFTandMATAD` normalisation at one loop and `mu = 1`, its `epsilon^0`
/// coefficient, times GammaLoop's additional normalisation (as in
/// `uv_bmhv_toy.rs`).
fn per_loop_factor() -> Atom {
    let settings = rustred();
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
    let eps = parse("eps");
    let AtomView::Var(eps) = eps.as_view() else {
        unreachable!("eps is a symbol")
    };
    let series = (msbar / reference)
        .series(eps.get_symbol(), Atom::Zero, 2)
        .expect("the normalisation ratio has a series");
    let mut leading = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power == 0 {
            leading = coefficient.clone();
        }
    }
    (leading * parse(&settings.additional_normalization)).expand()
}

/// `-i^(1-L) c^L`: GammaLoop's keys over the reference value at `L` loops.
fn units(loops: i64) -> Atom {
    -(Atom::i().pow(1 - loops) * per_loop_factor().pow(loops)).expand()
}

/// The loop normalisation of GammaLoop's keys, stated once.
/// The per-loop factor computed from Vakint's normalisation strings and
/// GammaLoop's additional normalisation is `c = -i/(16 pi^2)` exactly, so
/// the keys of an `L`-loop graph are `-i^(1-L) c^L = (-1)^(L+1) i/(16 pi^2)^L`
/// times its value in units `i/(16 pi^2)^L`: the keys are
/// `(-1)^(L+1) K_f Rbar_eta G` of the Minkowski amplitude (`+K_f G` at one
/// loop, `-K_f Rbar_eta G` at two, `+` at three). The sign alternates with
/// the loop number, so a normalisation fitted at one loop is wrong at two.
/// Every value test of this file divides by [`units`] and meets its
/// Minkowski reference (BM21 at two loops), so the factor is asserted on
/// values at one and two loops, and in closed form here.
#[test]
fn keys_loop_normalisation() {
    test_initialise().unwrap();
    let pi_squared = Atom::parse("𝜋^2", "vakint", Default::default()).unwrap();
    let sixteen_pi_squared = Atom::num(16) * pi_squared;
    let c = (-Atom::i() / sixteen_pi_squared.clone()).expand();
    assert_equal(&per_loop_factor(), &c, "the per-loop factor c");
    for loops in 1..=4 {
        let sign = if loops % 2 == 1 { 1 } else { -1 };
        let expected = (Atom::num(sign) * Atom::i() / sixteen_pi_squared.pow(loops)).expand();
        assert_equal(
            &units(loops),
            &expected,
            &format!("keys over the Minkowski value at {loops} loops"),
        );
    }
}

fn evaluate(dot: &str, records: RecordLevel, settings: &UVgenerationSettings) -> ForestEvaluation {
    evaluate_with(dot, records, settings).unwrap_or_else(|error| {
        panic!(
            "evaluate_forest: {}\n{error:?}",
            error
                .chain()
                .map(|cause| cause.to_string())
                .collect::<Vec<_>>()
                .join(" / ")
        )
    })
}

/// [`evaluate`] with other settings, the error returned.
fn evaluate_with(
    dot: &str,
    records: RecordLevel,
    settings: &UVgenerationSettings,
) -> eyre::Result<ForestEvaluation> {
    let model = model();
    let mut graphs: Vec<Graph> = dot
        .into_finalized_runtime_graph(&model)
        .expect("the chiral-QED graph parses");
    assert_eq!(graphs.len(), 1);
    let mut graph = graphs.remove(0);
    attach_vertex_rules(&mut graph, dot, &model);
    evaluate_forest(&mut graph, &model, settings, &ForestRequest { records })
}

/// `Z(G)` from the keys, the finite counterterms' couplings set to `c` BY
/// VALUE: the engine writes a coupling in the model's input parameters
/// (`blocks::couplings_written_in_parameters`, e.g. `GC_CTFIN_K = cK ee^2`),
/// linear in the counterterm's own parameter (`cK`, `cV`, `cAA`, in no other
/// coupling), so that parameter `x` is replaced by `x c / w` with `w` the
/// coupling as the engine writes it: the coupling becomes `c`, whatever its
/// written form. A coupling left as its symbol is set to `c` as well.
fn assemble(keys: &BTreeMap<(u32, u32), Atom>) -> Atom {
    let c = per_loop_factor();
    let model = model();
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in keys {
        value += coefficient * eta().pow(*r as i64) / epsilon().pow(*k as i64);
    }
    for (coupling, parameter) in [
        ("GC_CTFIN_K", "cK"),
        ("GC_CTFIN_V", "cV"),
        ("GC_CTFIN_AA", "cAA"),
    ] {
        let written = gammalooprs::uv::blocks::couplings_written_in_parameters(
            &model,
            &Atom::var(ufo(coupling)),
        )
        .unwrap();
        let parameter = Atom::var(ufo(parameter));
        assert!(
            written.contains_symbol(ufo(coupling)) || written.contains(parameter.as_view()),
            "{coupling} is written {written}"
        );
        value = value
            .replace(Atom::var(ufo(coupling)))
            .with(c.clone())
            .replace(parameter.clone())
            .with(&parameter * &c / &written);
    }
    value.expand()
}

/// No auxiliary mass, logarithm, master constant, generator head or tensor
/// left in a value after its projection to scalars. The raw keys are not
/// canonical (equal terms may differ by dummy labels, and a single
/// Levi-Civita tensor contracted with an open Dirac chain is left as it is),
/// so locality is read on the projected value: values, not texts.
fn assert_local(value: &Atom, what: &str) {
    if let Some(reason) = not_local(value) {
        panic!("{what}: {reason} in {value}");
    }
}

/// Why a projected value is not local (see [`assert_local`]), if it is not.
fn not_local(value: &Atom) -> Option<String> {
    for symbol in [GS.m_uv_vacuum, GS.m_uv_expansion] {
        if value.contains_symbol(symbol) {
            return Some("auxiliary mass".to_owned());
        }
    }
    let text = value.to_canonical_string();
    [
        "log",
        "zeta",
        "EulerGamma",
        "RustRed",
        "feynkit_generator",
        "epsilon",
        "mink",
        "bis",
    ]
    .into_iter()
    .find(|word| text.contains(word))
    .map(|word| format!("{word} left"))
}

/// A test vector: GammaLoop's external-momentum head with an id that no
/// graph uses, in a barred slot.
const W: usize = 90;
const V: usize = 91;
const U: usize = 92;

fn vector(id: usize, index: Atom) -> Atom {
    function!(
        GS.external_mom,
        Atom::num(id as i64),
        Minkowski {}.to_symbolic([Atom::num(4), index])
    )
}

fn bis(index: Atom) -> Atom {
    function!(symbol!("spenso::bis"), 4, index)
}

fn hedge(h: usize) -> Atom {
    function!(GS.hedgeaind, Atom::num(h as i64))
}

/// Idenso's BMHV algebra on a closed expression, then dot products (the
/// steps of GammaLoop's integrated reduction, `uv::approx::integrated`).
fn reduce(expression: &Atom) -> Atom {
    let spaces = BmhvSpaces::new(GS.dim, ufo("dh")).expect("two distinct dimensions");
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let cooked = cooking
        .try_cook(expression.as_view())
        .expect("the expression cooks");
    let simplified = SymbolicTensor::infer_indexed(cooked)
        .and_then(|tensor| tensor.simplify_algebra(&settings))
        .and_then(|tensor| tensor.to_dots())
        .unwrap_or_else(|error| panic!("the BMHV algebra: {error:?} on {expression}"));
    let reduced = cooking.uncook(simplified.expression().as_view()).expand();
    assert!(
        [AGS.gamma, AGS.gamma5, AGS.projp, AGS.projm]
            .iter()
            .all(|matrix| !reduced.contains_symbol(*matrix)),
        "a Dirac matrix is left after closing the trace: {reduced}"
    );
    reduced
}

/// `(1/2) Tr[wbar_slash X]` of an open line `X` with the outgoing spinor
/// index on hedge `out` and the incoming one on hedge `inn`.
fn close_line(value: &Atom, out: usize, inn: usize) -> Atom {
    let z = Atom::var(symbol!("gl_parity::z"));
    let slash = function!(
        AGS.gamma,
        bis(hedge(inn)),
        bis(hedge(out)),
        Minkowski {}.to_symbolic([Atom::num(4), z.clone()])
    ) * vector(W, z);
    (reduce(&(value * slash).expand()) / Atom::num(2)).expand()
}

/// An open barred photon slot on hedge `h` contracted with the test vector `id`.
fn close_slot(value: &Atom, h: usize, id: usize) -> Atom {
    (value * vector(id, hedge(h))).expand()
}

fn momentum(id: usize, dimension: Atom) -> Atom {
    function!(
        GS.external_mom,
        Atom::num(id as i64),
        Minkowski {}.to_symbolic([dimension])
    )
}

fn dot(a: &Atom, b: &Atom) -> Atom {
    function!(SPENSO_TAG.dot, a, b)
}

fn fixture_symbol(name: &str) -> Atom {
    Atom::var(symbol!(format!("uv_bmhv_fixture::{name}")))
}

/// The scalar products of a closed value as the fixture's symbols: `wq`,
/// `wp`, `vq`, `uv`, `up`, `vp` (barred, `q` the external momentum `P(q)`,
/// `p` the momentum `P(p)`), and `pb2`, `ph2` the barred and hatted squares of
/// `P(q)` with the full square `pbar^2 + phat^2` (externals in `4 + dh`).
fn read_invariants(value: &Atom, q: usize, p: Option<usize>) -> Atom {
    let bar = |id| momentum(id, Atom::num(4));
    let mut value = value.clone();
    let mut pairs = vec![
        (dot(&bar(W), &bar(q)), "wq"),
        (dot(&bar(q), &bar(W)), "wq"),
        (dot(&bar(V), &bar(q)), "vq"),
        (dot(&bar(q), &bar(V)), "vq"),
        (dot(&bar(U), &bar(V)), "uv"),
        (dot(&bar(V), &bar(U)), "uv"),
        (dot(&bar(U), &bar(q)), "uq"),
        (dot(&bar(q), &bar(U)), "uq"),
        (dot(&bar(W), &bar(V)), "wv"),
        (dot(&bar(V), &bar(W)), "wv"),
        (dot(&bar(q), &bar(q)), "pb2"),
        (
            dot(
                &momentum(q, Atom::var(ufo("dh"))),
                &momentum(q, Atom::var(ufo("dh"))),
            ),
            "ph2",
        ),
    ];
    if let Some(p) = p {
        pairs.push((dot(&bar(W), &bar(p)), "wp"));
        pairs.push((dot(&bar(p), &bar(W)), "wp"));
    }
    for (pattern, name) in pairs {
        value = value.replace(pattern).with(fixture_symbol(name));
    }
    let full = dot(
        &momentum(q, Atom::var(GS.dim)),
        &momentum(q, Atom::var(GS.dim)),
    );
    value
        .replace(full)
        .with(fixture_symbol("pb2") + fixture_symbol("ph2"))
        .expand()
}

/// A fixture value with its symbols bound (`eta`, `eps`, the invariants).
fn fixture(path: &[&str]) -> Atom {
    let values: serde_json::Value = serde_json::from_str(VALUES).unwrap();
    let text = path
        .iter()
        .fold(&values, |node, key| &node[*key])
        .as_str()
        .unwrap_or_else(|| panic!("fixture value {path:?}"));
    Atom::parse(text, "uv_bmhv_fixture", Default::default())
        .unwrap()
        .replace(fixture_symbol("eta"))
        .with(eta())
        .replace(fixture_symbol("eps"))
        .with(epsilon())
        .expand()
}

fn assert_equal(actual: &Atom, expected: &Atom, what: &str) {
    let difference = (actual - expected).expand();
    assert!(
        difference.is_zero(),
        "{what}:\n  actual   {actual}\n  expected {expected}\n  difference {difference}"
    );
}

/// A graph of the class `(gh, psibar, psi)` (externals `0` the ghost, `q`,
/// incoming, `1` the incoming `psi`, `2` the outgoing `psibar`) of an
/// evaluation already made: the projected value in reference units
/// (`(1/2) Tr[wbar_slash X]` over the units of `loops` loops), with `q = P(0)`.
fn line_value(name: &str, evaluation: &ForestEvaluation, loops: i64) -> Atom {
    let value = line_projection(name, evaluation, loops);
    assert_local(&value, name);
    // The value is proportional to qbar_slash P_R = (p'bar - pbar)_slash P_R.
    assert!(
        !value.contains_symbol(symbol!("uv_bmhv_fixture::wp")),
        "{name}: a term not proportional to qbar_slash P_R: {value}"
    );
    value
}

/// The projection of [`line_value`] without its checks.
fn line_projection(name: &str, evaluation: &ForestEvaluation, loops: i64) -> Atom {
    assert!(!evaluation.keys.is_empty(), "{name}: no key");
    let closed = close_line(&assemble(&evaluation.keys), 2, 1);
    (read_invariants(&closed, 0, Some(1)) / units(loops)).expand()
}

/// A graph of the class `(gh, A)`: externals `0` the ghost (`q`, incoming)
/// and `1` the photon (outgoing, the open barred slot on hedge 1). Returns the
/// coefficient of `qbar_nu` in reference units.
fn photon_class(name: &str, dot: &str, loops: i64, settings: &UVgenerationSettings) -> Atom {
    let evaluation = evaluate(dot, RecordLevel::None, settings);
    assert!(!evaluation.keys.is_empty(), "{name}: no key");
    let closed = reduce(&close_slot(&assemble(&evaluation.keys), 1, V));
    let value = (read_invariants(&closed, 0, None) / units(loops)).expand();
    assert_local(&value, name);
    let vq = fixture_symbol("vq");
    let coefficient = (value / &vq).expand();
    assert!(
        !coefficient.contains_symbol(symbol!("uv_bmhv_fixture::vq")),
        "{name}: not linear in qbar_nu: {coefficient}"
    );
    coefficient
}

// --- the direct method --------------------------------------------------------

/// The direct method, option A, with the B\* fields of [`bmhv`] and the
/// prefactor route `open_slot_threshold`.
fn direct(open_slot_threshold: usize) -> UVgenerationSettings {
    let UvLorentzScheme::Bmhv(scheme) = bmhv().lorentz_scheme else {
        unreachable!("bmhv() is the tagged method")
    };
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
            direct_option: DirectOption::A,
            publication_manifest_sha256: None,
            bmhv: BmhvSchemeSettings {
                open_slot_threshold,
                ..scheme
            },
        }),
        ..bmhv()
    }
}

/// Both prefactor routes.
const ROUTES: [usize; 2] = [0, 5];

/// A tagged reference value (`eta`, `eps`, the fixture's invariants) on the
/// diagonal `eta = eps`: its poles unprojected, its `eps^0` coefficient
/// projected (`ph2 -> 0`), positive powers dropped.
fn direct_expected(tagged: &Atom) -> Atom {
    let on_the_diagonal = tagged.replace(eta()).with(epsilon()).expand();
    let series = on_the_diagonal
        .series(GS.dim_epsilon, Atom::Zero, 0)
        .expect("a Laurent series in eps");
    let mut out = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power < 0 {
            out += coefficient * epsilon().pow(power);
        } else if power == 0 {
            out += coefficient
                .replace(fixture_symbol("ph2"))
                .with(Atom::Zero);
        }
    }
    out.expand()
}

/// The direct readout of an evaluation: key form, option A, `complete`, no
/// key with `r > 0`.
fn assert_direct_readout(evaluation: &ForestEvaluation, what: &str) {
    assert_eq!(evaluation.key_form, KeyForm::BMHV_DIRECT, "{what}");
    let readout = evaluation.direct.as_ref().expect("the direct readout");
    assert_eq!(readout.option, DirectOption::A, "{what}");
    assert_eq!(readout.constant, ConstantCertificate::Complete, "{what}");
    assert!(
        evaluation.keys.keys().all(|(r, _)| *r == 0),
        "{what}: a key with r > 0: {:?}",
        evaluation.keys
    );
}

/// The one-loop ghost vertex `(gh, psibar, psi)`: the constant `-i
/// qbar_slash P_R`, no pole.
#[test]
fn direct_chiral_qed_one_loop_ghost_vertex() {
    test_initialise().unwrap();
    for route in ROUTES {
        let settings = direct(route);
        let evaluation = evaluate(dot!("ghff1"), RecordLevel::None, &settings);
        eprintln!("EVIDENCE ghff1 direct (route {route}): {:?}", evaluation.keys);
        assert_direct_readout(&evaluation, "ghff1");
        let value = line_value("ghff1", &evaluation, 1);
        let expected = direct_expected(&fixture(&["one_loop", "ghff1"]));
        assert_equal(
            &expected,
            &(Atom::num(-1) * Atom::i() * fixture_symbol("wq")).expand(),
            "the reference on the diagonal",
        );
        assert_equal(&value, &expected, &format!("ghff1 direct (route {route})"));
    }
}

/// The one-loop ghost-photon two-point function `(gh, A)`: the pole
/// `i qhat^2/(3 eps)` and the constant `i qbar^2/3`, times `qbar_nu`.
#[test]
fn direct_chiral_qed_one_loop_ghost_photon() {
    test_initialise().unwrap();
    for route in ROUTES {
        let settings = with_barred_lines(direct(route));
        let value = photon_class("gha1", dot!("gha1"), 1, &settings);
        let expected = direct_expected(&fixture(&["one_loop", "gha1"]));
        assert_equal(
            &expected,
            &(Atom::i() * fixture_symbol("pb2") / Atom::num(3)
                + Atom::i() * fixture_symbol("ph2") / (Atom::num(3) * epsilon()))
            .expand(),
            "the reference on the diagonal",
        );
        assert_equal(&value, &expected, &format!("gha1 direct (route {route})"));
        let evaluation = evaluate(dot!("gha1"), RecordLevel::None, &settings);
        assert_direct_readout(&evaluation, "gha1");
    }
}

