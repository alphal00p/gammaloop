//! Abelian chiral QED through GammaLoop's own UV forest with the BMHV scheme
//! (`gammalooprs::uv::evaluation::evaluate_forest`): one-loop Dirac traces
//! with `gamma5`, against exact references.
//!
//! The model is one right-handed Weyl fermion of unit charge with its sterile
//! left-handed partner (the fermion line is the full Dirac propagator, the
//! current `psibar gbar^mu P_R psi`), the photon in Feynman gauge, the tree
//! breaking `Delta_1` of the regularised action and the finite counterterms
//! of order one (`tests/resources/uv_bmhv/chiral_qed/`: the model
//! fixture, the DOT graphs with explicit numerators written by `make_dots.py`
//! from the Feynman rules of the references, and `values.json` with the
//! expected values and their provenance).
//!
//! The cases: the fermion self-energy, the vertex, the ghost-1 vertex
//! `(gh, psibar, psi)`, the open-slot photon self-energy and the ghost-1
//! two-point function `(gh, A)` with full gammas and `gamma5`.
//!
//! Units and sign. The references give `K_f Rbar_eta G` of the
//! Minkowski amplitude (vertices `i V`, propagators `i N/q^2`, `-1` per
//! closed fermion loop) in units `i/(16 pi^2)^L`. GammaLoop returns
//! `Z(G) = -K_f T Rbar_eta G` for the integrand of the DOT graph with its
//! per-loop normalisation; the per-loop factor `c` is computed from Vakint's
//! normalisation strings as in `uv_bmhv_toy.rs` (whose calibration bubble
//! fixes `Z = -c/eps` for the integrand `1/(k^2 (k+p)^2)`, of Minkowski value
//! `i/(16 pi^2) (1/eps + ...)`), so that the keys are `-i^(1-L) c^L` times
//! the reference at every loop order `L`, with every square read as the
//! Minkowski square and no Wick-rotation sign (the references are Minkowski
//! values).
//!
//! Projections. An open fermion line `X` (the left spinor index on the
//! outgoing `psibar`) is read as `(1/2) Tr[wbar_slash X]` with a barred test
//! vector `w`; an open photon slot is contracted with a barred test vector
//! `v` (and `u`); the trace is closed with Idenso's BMHV algebra and the
//! result is asserted to hold no Dirac matrix (the reduction status is not
//! trusted, the result is read).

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
        evaluation::{ForestEvaluation, ForestRequest, RecordLevel, evaluate_forest},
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

fn evaluate(dot: &str, records: RecordLevel) -> ForestEvaluation {
    evaluate_with(dot, records, &bmhv())
        .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"))
}

/// [`evaluate`] of a DOT with a photon index in dimension 4.
fn evaluate_barred(dot: &str, records: RecordLevel) -> ForestEvaluation {
    evaluate_with(dot, records, &with_barred_lines(bmhv()))
        .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"))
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

/// A graph of the class `(gh, psibar, psi)`: externals `0` the ghost (`q`,
/// incoming), `1` the incoming `psi`, `2` the outgoing `psibar`. Returns the
/// projected value in reference units (`(1/2) Tr[wbar_slash X]` over the
/// units of `loops` loops), with `q = P(0)`.
fn line_class(name: &str, dot: &str, loops: i64) -> Atom {
    line_value(name, &evaluate(dot, RecordLevel::None), loops)
}

/// [`line_class`] of an evaluation already made.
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
fn photon_class(name: &str, dot: &str, loops: i64) -> Atom {
    let evaluation = evaluate_barred(dot, RecordLevel::None);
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

// --- one loop ---------------------------------------------------------------

/// The fermion self-energy: `K_f T i Sigma^(1)(p) = (1/eps) pbar_slash P_R`.
#[test]
fn chiral_qed_one_loop_fermion_self_energy() {
    test_initialise().unwrap();
    let evaluation = evaluate(dot!("sigma1"), RecordLevel::None);
    // externals: 0 the incoming psi (p), 1 the outgoing psibar
    let closed = close_line(&assemble(&evaluation.keys), 1, 0);
    let value = (read_invariants(&closed, 0, Some(0)) / units(1)).expand();
    let value = value
        .replace(fixture_symbol("wq"))
        .with(fixture_symbol("wp"))
        .expand();
    assert_local(&value, "sigma1");
    assert_equal(&value, &fixture(&["one_loop", "sigma1"]), "Sigma^(1)");
}

/// The vertex at zero momentum: `K_f T i Gamma^(1)^mu = (1/eps) gbar^mu P_R`.
#[test]
fn chiral_qed_one_loop_vertex() {
    test_initialise().unwrap();
    let evaluation = evaluate_barred(dot!("gamma1"), RecordLevel::None);
    // externals: 0 psi in, 1 psibar out, 2 the photon (open slot, hedge 2)
    let closed = close_line(&close_slot(&assemble(&evaluation.keys), 2, V), 1, 0);
    let value = (read_invariants(&closed, 0, None) / units(1)).expand();
    assert_local(&value, "gamma1");
    assert_equal(&value, &fixture(&["one_loop", "gamma1"]), "Gamma^(1)");
}

/// The ghost-1 vertex: `K_f T i Gamma^(1)_{gh psibar psi} = -i eta/eps qbar_slash P_R`.
#[test]
fn chiral_qed_one_loop_ghost_vertex() {
    test_initialise().unwrap();
    let value = line_class("ghff1", dot!("ghff1"), 1);
    assert_equal(&value, &fixture(&["one_loop", "ghff1"]), "Gamma^(1)_ghFF");
}

/// The ghost-1 vertex under the default split guard
/// (`BmhvSchemeSettings::default().max_split_gammas`, which [`bmhv`] keeps):
/// exactly the value of [`chiral_qed_one_loop_ghost_vertex`], with no
/// refusal. A guard that counted the full gamma matrices of the whole
/// unexpanded integrated value instead of each distinct Dirac structure
/// refused this graph at the default (30 of them).
#[test]
fn chiral_qed_one_loop_ghost_vertex_at_the_default_split_limit() {
    test_initialise().unwrap();
    let limit = BmhvSchemeSettings::default().max_split_gammas;
    let settings = bmhv();
    let UvLorentzScheme::Bmhv(scheme) = &settings.lorentz_scheme else {
        panic!("the BMHV scheme");
    };
    assert_eq!(scheme.max_split_gammas, limit);
    let evaluation = evaluate_with(dot!("ghff1"), RecordLevel::None, &settings)
        .unwrap_or_else(|error| panic!("ghff1 at the default split limit {limit}: {error:?}"));
    let value = line_value("ghff1 (default split limit)", &evaluation, 1);
    assert_equal(
        &value,
        &fixture(&["one_loop", "ghff1"]),
        "Gamma^(1)_ghFF at the default split limit",
    );
}

/// (p2) The open-slot photon self-energy of the Weyl fermion, both slots
/// barred and open: `(-2/3 pbar^2 - 1/3 phat^2) gbar_{mu nu}/eps + 2/3
/// pbar_mu pbar_nu/eps` (the root identifies the expansion mass with the
/// vacuum mass, so the term `2 (M_vac^2 - M_exp^2) gbar` is not in the keys).
#[test]
fn chiral_qed_one_loop_photon_self_energy_open_slots() {
    test_initialise().unwrap();
    let evaluation = evaluate_barred(dot!("pi1"), RecordLevel::None);
    // externals: 0 the incoming photon (slot u, hedge 0), 1 the outgoing one (slot v, hedge 1)
    let value = assemble(&evaluation.keys);
    let closed = reduce(&close_slot(&close_slot(&value, 0, U), 1, V));
    let mut projected = read_invariants(&closed, 0, None);
    // u.pbar and v.pbar
    let bar = |id| momentum(id, Atom::num(4));
    for (pattern, name) in [
        (dot(&bar(U), &bar(0)), "up"),
        (dot(&bar(0), &bar(U)), "up"),
        (dot(&bar(V), &bar(0)), "vp"),
        (dot(&bar(0), &bar(V)), "vp"),
    ] {
        projected = projected.replace(pattern).with(fixture_symbol(name));
    }
    let projected = projected
        .replace(fixture_symbol("uq"))
        .with(fixture_symbol("up"))
        .replace(fixture_symbol("vq"))
        .with(fixture_symbol("vp"))
        .expand();
    let value = (projected / units(1)).expand();
    assert_local(&value, "pi1");
    let expected = fixture(&["one_loop", "pi1"]);
    // The ratios of every coefficient to the pbar_mu pbar_nu one (verified), then the absolute
    // value with the computed per-loop factor `c`.
    let pp = (fixture_symbol("up") * fixture_symbol("vp")).expand();
    let coefficient = |value: &Atom, monomial: &Atom| {
        let lambda = symbol!("gl_parity::lambda");
        (value.replace(monomial.clone()).with(Atom::var(lambda))
            - value.replace(monomial.clone()).with(Atom::Zero))
        .expand()
        .replace(Atom::var(lambda))
        .with(Atom::one())
        .expand()
    };
    let gbar = fixture_symbol("uv");
    let ratio_actual = (coefficient(&value, &gbar) / coefficient(&value, &pp)).expand();
    let ratio_expected = (coefficient(&expected, &gbar) / coefficient(&expected, &pp)).expand();
    assert_equal(&ratio_actual, &ratio_expected, "Pi^(1) gbar / pbar pbar");
    assert_equal(&value, &expected, "Pi^(1) with the report's c");
}

/// (p1) The ghost-1 two-point function `(gh, A)` at one loop with full
/// gammas and `gamma5`: `(i eta qbar^2/3 + i eta qhat^2/3 + i qhat^2/3)/eps
/// qbar_nu`.
#[test]
fn chiral_qed_one_loop_ghost_photon() {
    test_initialise().unwrap();
    let value = photon_class("gha1", dot!("gha1"), 1);
    assert_equal(&value, &fixture(&["one_loop", "gha1"]), "(gh, A) one loop");
}

/// The Delta vertex of a DOT with each of its two hatted products
/// `gammahat . khat` rewritten by `rewrite(product, hatted slot, term)`.
fn rewrite_delta(dot: &str, rewrite: impl Fn(&str, &str, &str) -> String) -> String {
    let mut text = dot.to_owned();
    for term in ["1", "2"] {
        let hatted = format!("spenso::mink(UFO::dh,cqed::vD_y{term})");
        let start = text
            .find(&format!(
                "spenso::gamma(spenso::bis(4,hedge(2)),spenso::bis(4,cqed::vD_s{term}),{hatted})"
            ))
            .expect("the hatted gamma of the Delta vertex");
        let product_end = text[start..]
            .find(&format!("{hatted})*Q("))
            .map(|at| start + at + hatted.len() + 1)
            .expect("the hatted gamma times the hatted momentum");
        let momentum_end = text[product_end..]
            .find(&format!("{hatted})"))
            .map(|at| product_end + at + hatted.len() + 1)
            .expect("the hatted momentum");
        let product = text[start..momentum_end].to_owned();
        let rewritten = rewrite(&product, &hatted, term);
        text.replace_range(start..momentum_end, &rewritten);
    }
    assert!(!text.contains("UFO::dh"), "a hatted slot is left: {text}");
    text
}

/// The ghost-1 numerators at tag zero of a DOT (one per ghost-1 element).
fn numerators_at_tag_zero(
    name: &str,
    dot: &str,
    evaluate: fn(&str, RecordLevel) -> ForestEvaluation,
) -> Vec<(Vec<usize>, Atom)> {
    let evaluation = evaluate(dot, RecordLevel::ElementsAndNumerators);
    assert!(
        !evaluation.numerators_at_tag_zero.is_empty(),
        "{name}: no numerator record"
    );
    evaluation.numerators_at_tag_zero
}

/// With `gamma5` (the numerator check of the records): the numerator record at tag zero
/// ([`RecordLevel::ElementsAndNumerators`]) of the one-loop ghost-1 graphs, the closed chiral loop
/// of `(gh, A)` (a trace with `gamma5`) and the open line of `(gh, psibar, psi)`: after Idenso's
/// BMHV algebra, at `eta = 0` and without its hatted terms, every numerator vanishes (Lemma E with
/// Dirac traces). The Delta vertex of `(gh, A)` written "full minus barred" (`kslash - kbar_slash`
/// for `khat_slash`) is the same vertex under rule alpha (every Dirac matrix in `4 + dh`), so its
/// record vanishes too. Negative control: the Delta vertex written on the barred subspace
/// (`kbar_slash` for `khat_slash`, a breaking vertex outside the hatted ideal) gives a non-zero
/// record.
#[test]
fn chiral_qed_one_loop_numerator_probe() {
    test_initialise().unwrap();
    let full = |term: &str| format!("spenso::mink(UFO::d,cqed::vD_y{term})");
    let barred = |term: &str| format!("spenso::mink(4,cqed::vD_y{term})");
    let full_minus_barred = rewrite_delta(dot!("gha1"), |product, hatted, term| {
        format!(
            "({}-{})",
            product.replace(hatted, &full(term)),
            product.replace(hatted, &barred(term))
        )
    });
    let cases: [(&str, &str, fn(&str, RecordLevel) -> ForestEvaluation); 3] = [
        ("gha1", dot!("gha1"), evaluate_barred),
        ("ghff1", dot!("ghff1"), evaluate),
        (
            "gha1, Delta full minus barred",
            &full_minus_barred,
            evaluate_barred,
        ),
    ];
    for (name, dot, evaluate) in cases {
        for (support, numerator) in numerators_at_tag_zero(name, dot, evaluate) {
            assert!(
                numerator.is_zero(),
                "{name}: the ghost-1 numerator of {support:?} at tag zero: {numerator}"
            );
        }
    }
    let on_barred = rewrite_delta(dot!("gha1"), |product, hatted, term| {
        product.replace(hatted, &barred(term))
    });
    let (_, numerator) =
        numerators_at_tag_zero("gha1, Delta barred", &on_barred, evaluate_barred).remove(0);
    println!("chiral QED control (gha1, Delta barred): {numerator}");
    assert!(
        !numerator.is_zero(),
        "the Delta vertex written on the barred subspace gives a non-zero record"
    );
}

