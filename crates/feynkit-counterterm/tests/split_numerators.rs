//! Graphs generated with split Lorentz spaces from the version-2 example model
//! of the format specification (a gluon, a quark with the barred left-handed
//! coupling `gammabar^mu P_L`, the ghost and the breaking vertex `Delta_1`
//! with hatted momenta).
//!
//! The expectations are the report's statements (03_setup after eq:extraction,
//! the classes g0_VV and g1_cV of 04_classes): a ghost-number-0 graph has
//! `N_1 = 0`, and the ghost--gluon breaking graph has `N_0 = c qhat^2 qbar^nu`
//! and `N_1 = c q^2 qbar^nu` with the same constant; every pole is free of
//! the auxiliary mass. The numerical values are compared with independent
//! references (the toolkit's golden cases and the package's exact loop
//! back-end) by the Python tests of `hepkit_renorm`.

use feynkit_counterterm::{CountertermExtractor, CountertermRequest, ExtractionError, LaurentKey};
use feynkit_generator::{GenerationFilter, GenerationOptions, LorentzSpaces, Process};
use feynkit_graph::FeynmanDiagram;
use feynkit_model::{Model, VertexRole};
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::symbol;

fn example_model() -> Model {
    Model::from_json(include_str!(
        "../../feynkit-model/tests/fixtures/schema_v2_example.json"
    ))
    .unwrap()
}

fn one_loop(incoming: &[&str], outgoing: &[&str], breaking: usize) -> Vec<FeynmanDiagram> {
    one_loop_of(example_model(), incoming, outgoing, breaking)
}

fn one_loop_of(
    model: Model,
    incoming: &[&str],
    outgoing: &[&str],
    breaking: usize,
) -> Vec<FeynmanDiagram> {
    let options = GenerationOptions::default()
        .threads(1)
        .lorentz_spaces(LorentzSpaces::Split)
        .with_loop_count(1, 1)
        .unwrap()
        .with_graph_filter(GenerationFilter::RoleCounts(
            [
                (VertexRole::Breaking, (breaking, Some(breaking))),
                (VertexRole::CtSingular, (0, Some(0))),
                (VertexRole::CtFinite, (0, Some(0))),
            ]
            .into(),
        ));
    Process::new(incoming.iter().copied(), outgoing.iter().copied())
        .generate_diagrams(model, &options)
        .unwrap()
        .diagrams
}

/// Replace every compact scalar product `dot(v, v)` or `g(v, v)` whose
/// vector `v(..., mink(D))` lives in `dimension` by `marker`.
fn mark_squares(expression: &Atom, dimension: Symbol, marker: &Atom) -> Atom {
    let in_dimension = |vector: AtomView<'_>| {
        let AtomView::Fun(vector) = vector else {
            return false;
        };
        let Some(AtomView::Fun(representation)) = vector.iter().last() else {
            return false;
        };
        representation.get_nargs() == 1
            && representation.iter().next() == Some(Atom::var(dimension).as_view())
    };
    expression.replace_map(|node, _, out| {
        if let AtomView::Fun(function) = node
            && (function.get_symbol() == SPENSO_TAG.dot || function.get_symbol() == ETS.metric)
            && function.get_nargs() == 2
        {
            let arguments = function.iter().collect::<Vec<_>>();
            if arguments[0] == arguments[1] && in_dimension(arguments[0]) {
                **out = marker.clone();
            }
        }
    })
}

#[test]
fn ghost_number_zero_quark_loop_has_no_tagged_pole() {
    let model = example_model();
    let extractor = CountertermExtractor::from_model(&model).unwrap();
    let diagrams = one_loop(&["G"], &["G"], 0);
    assert!(!diagrams.is_empty());
    for diagram in &diagrams {
        let laurent = extractor
            .extract(diagram, &CountertermRequest::one_loop())
            .unwrap();
        assert!(laurent.poles_independent_of(extractor.uv_mass().as_view()));
        assert!(
            laurent.n1().unwrap().is_zero(),
            "N1 = {}",
            laurent.n1().unwrap().expression()
        );
    }
    // The quark loop has a pole with evanescent structure (phat^2 gbar).
    let poles = diagrams
        .iter()
        .map(|diagram| {
            extractor
                .extract(diagram, &CountertermRequest::one_loop())
                .unwrap()
        })
        .filter(|laurent| !laurent.n0().unwrap().is_zero())
        .count();
    assert!(poles >= 1);
}

#[test]
fn breaking_ghost_gluon_graph_has_n0_and_n1_of_the_same_form() {
    let model = example_model();
    let extractor = CountertermExtractor::from_model(&model).unwrap();
    let diagrams = one_loop(&["ghG"], &["G"], 1);
    assert_eq!(diagrams.len(), 1, "one quark loop through Delta_1");
    let laurent = extractor
        .extract(&diagrams[0], &CountertermRequest::one_loop())
        .unwrap();
    assert!(laurent.poles_independent_of(extractor.uv_mass().as_view()));
    let n0 = laurent.n0().unwrap().expression().expand();
    let n1 = laurent.n1().unwrap().expression().expand();
    assert!(!n0.is_zero() && !n1.is_zero());
    // N0 = c qhat^2 qbar, N1 = c q^2 qbar (report g1_cV): equal after marking
    // the hatted square in N0 and the full square in N1.
    let marker = Atom::var(symbol!("split_test::square"));
    let dh = model.regularization().unwrap().hat_dimension.unwrap();
    let d = model.regularization().unwrap().dimension.unwrap();
    let n0_marked = mark_squares(&n0, dh, &marker);
    let n1_marked = mark_squares(&n1, d, &marker);
    assert!(n0_marked.contains(marker.as_view()), "N0 = {n0}");
    assert_eq!(
        (n0_marked - n1_marked).expand(),
        Atom::Zero,
        "N0 = {n0}\nN1 = {n1}"
    );
    // The physical projection removes N0 and keeps the finite breaking.
    let projected = laurent.physical_projection(extractor.spaces()).unwrap();
    assert!(
        projected
            .coefficient(LaurentKey { tag: 0, eps: -1 })
            .is_none()
    );
    assert!(
        projected
            .coefficient(LaurentKey { tag: 1, eps: -1 })
            .is_some()
    );
}

/// Generated numerators keep Idenso's reversible index encoding; the
/// extraction works on, and returns, the diagram's own index labels.
#[test]
fn poles_carry_the_diagram_index_labels() {
    let model = example_model();
    let extractor = CountertermExtractor::from_model(&model).unwrap();
    let diagrams = one_loop(&["ghG"], &["G"], 1);
    let laurent = extractor
        .extract(&diagrams[0], &CountertermRequest::one_loop())
        .unwrap();
    let n0 = laurent.n0().unwrap().expression().to_canonical_string();
    assert!(!n0.contains("cooked_"), "N0 = {n0}");
    assert!(n0.contains("::hedge(1,1)"), "N0 = {n0}");
}

/// The quark triangles with three external gluons put Levi-Civita tensors
/// (the chiral trace) and a colour trace of three generators into one sum.
/// Idenso's planner of the p_integral line has not terminated on such a sum
/// with the colour and Levi-Civita identities enabled in one call; the
/// extraction runs the Lorentz and the colour algebra one after the other.
/// The time bound is far above the observed cost (well under a second per
/// diagram) and only turns a hang into a failure.
#[test]
fn three_gluon_quark_triangles_finish() {
    let (sender, receiver) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let model = example_model();
        let extractor = CountertermExtractor::from_model(&model).unwrap();
        let diagrams = one_loop(&["G"], &["G", "G"], 0);
        let mut poles = 0;
        for diagram in &diagrams {
            let laurent = extractor
                .extract(diagram, &CountertermRequest::one_loop())
                .unwrap();
            assert!(laurent.poles_independent_of(extractor.uv_mass().as_view()));
            poles += usize::from(!laurent.n0().unwrap().is_zero());
        }
        sender.send((diagrams.len(), poles)).unwrap();
    });
    let (diagrams, poles) = receiver
        .recv_timeout(std::time::Duration::from_secs(300))
        .expect("the extraction of the three-gluon graphs did not finish within 300 s");
    assert!(diagrams >= 2, "{diagrams} diagrams");
    assert!(poles >= 1, "{poles} of {diagrams} diagrams have a pole");
}

/// The example with a mass `MQ` for the quark, which couples to both
/// chiralities, and with `slash` and `mass` in the numerator of its line.
fn massive_quark(slash: &str, mass: &str) -> Model {
    let mut text =
        include_str!("../../feynkit-model/tests/fixtures/schema_v2_example.json").to_owned();
    let one = "Identity(idx(1,2),idx(1,1))";
    let gs = r#"{"name": "gs", "lhablock": "EXAMPLE", "lhacode": [1], "nature": "external", "parameter_type": "real", "value": [1.0, 0.0], "expression": null}"#;
    let mq = gs.replace("gs", "MQ").replace("[1]", "[2]");
    let (massless, massive) = (
        r#", "denominator": "(P(idx(1,1)))^2""#,
        r#", "denominator": "P(1)^2-MQ^2""#,
    );
    let (line, back) = (
        "1𝑖*PSlash(idx(1,2),idx(1,1))\"",
        "-1𝑖*PSlash(idx(1,1),idx(1,2))\"",
    );
    for (old, new) in [
        (gs.to_owned(), format!("{gs}, {mq}")),
        (
            r#""color": 3, "mass": "ZERO", "width": "ZERO", "texname": "Q""#.into(),
            r#""color": 3, "mass": "MQ", "width": "ZERO", "texname": "Q""#.into(),
        ),
        (
            r#""color": -3, "mass": "ZERO", "width": "ZERO", "texname": "\\bar{Q}""#.into(),
            r#""color": -3, "mass": "MQ", "width": "ZERO", "texname": "\\bar{Q}""#.into(),
        ),
        (
            format!("{line}{massless}"),
            format!("1𝑖*({slash}+{mass}*{one})\"{massive}"),
        ),
        (
            format!("{back}{massless}"),
            format!("1𝑖*(-1*PSlash(idx(1,1),idx(1,2))+MQ*{one})\"{massive}"),
        ),
        (
            "idx(1,1),dummy(1))*ProjM(dummy(1),idx(1,2))\"".into(),
            "idx(1,1),idx(1,2))\"".into(),
        ),
    ] {
        assert_eq!(text.matches(&old).count(), 1, "{old}");
        text = text.replace(&old, &new);
    }
    Model::from_json(&text).unwrap()
}

const SLASH: &str = "PSlash(idx(1,2),idx(1,1))";
/// The momentum that comes in at the first end of the line, which is minus the
/// momentum of the line.
const SLASH_OF_AN_END: &str = "Gamma(dummy(1),idx(1,2),idx(1,1))*P(dummy(1),idx(1,1))";

/// The self-energy of the quark of [`massive_quark`] and the extractor of its
/// model.
fn massive_self_energy(slash: &str, mass: &str) -> (CountertermExtractor, FeynmanDiagram) {
    let model = massive_quark(slash, mass);
    let extractor = CountertermExtractor::from_model(&model).unwrap();
    let mut diagrams = one_loop_of(model, &["Q"], &["Q"], 0);
    assert_eq!(diagrams.len(), 1);
    (extractor, diagrams.remove(0))
}

#[test]
fn mass_id_and_the_end_of_a_line_in_a_numerator_are_refused() {
    for (slash, mass, unread) in [
        (SLASH, "Mass(id)", "Mass(id)"),
        (SLASH, "Width(id)", "Width(id)"),
        (SLASH_OF_AN_END, "MQ", "P(dummy(1),idx(1,1))"),
    ] {
        let (extractor, diagram) = massive_self_energy(slash, mass);
        match extractor.extract(&diagram, &CountertermRequest::one_loop()) {
            Err(ExtractionError::UnreadPropagatorNumerator {
                edge,
                particle,
                part,
                numerator,
                propagator,
            }) => {
                assert_eq!(
                    (particle.as_str(), part.as_str(), propagator.as_str()),
                    ("Q", unread, "Q_prop")
                );
                assert!(
                    edge > 1 && numerator.contains(unread),
                    "{edge}: {numerator}"
                );
            }
            other => panic!("{unread}: {other:?}"),
        }
    }
}

/// Why a momentum that names the end of the line is refused: the diagram holds
/// the slash with the other sign. A supplied numerator takes the place of the
/// one of the file, so the numerator that the diagram has can still be
/// calculated: the slash of the external momentum changes its sign, the mass
/// does not. In the usual form the pole is `slash(pbar) + 2 slash(phat) - 4 m`,
/// times the colour factor `4/3`: with barred vertices
/// `gbar^mu gbar^nu gbar_mu = -2 gbar^nu`, `gbar^mu ghat^nu gbar_mu = -4 ghat^nu`
/// and `gbar^mu gbar_mu = 4`.
#[test]
fn a_slash_of_the_end_of_a_line_changes_the_sign_of_the_pole() {
    let pole = |slash: &str, supplied: bool| {
        let (extractor, diagram) = massive_self_energy(slash, "MQ");
        let mut request = CountertermRequest::one_loop();
        if supplied {
            let all = diagram.momentum_subgraph();
            let none = diagram.underlying().empty_subgraph();
            let numerator = diagram.numerator_of(&all, &none).unwrap();
            request = request.with_numerator(numerator.expression().clone());
        }
        let laurent = extractor.extract(&diagram, &request).unwrap();
        laurent.n0().unwrap().expression().expand()
    };
    let mass = Atom::var(symbol!("UFO::MQ"));
    let massless = |value: &Atom| value.replace(mass.clone()).with(Atom::Zero).expand();
    let usual = pole(SLASH, false);
    let [out, into] = [1, 0].map(|end| format!("spenso::bis(4,gammalooprs::hedge({end},1))"));
    let slash = |dimension: &str| {
        format!(
            "spenso::chain({out},{into},spenso::gamma(spenso::in,spenso::out,gammalooprs::Q(0,spenso::mink({dimension}))))"
        )
    };
    let colour = "spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(1,1))),spenso::cof(3,gammalooprs::hedge(0,1)))";
    let expected = format!(
        "4/3*UFO::GC_QQG^2*{colour}*({}+2*{}-4*UFO::MQ*spenso::g({into},{out}))",
        slash("4"),
        slash("UFO::dh")
    );
    let expected = Atom::parse(&expected, "split_test", Default::default()).unwrap();
    assert!(
        (&usual - expected).expand().is_zero(),
        "{}",
        usual.to_canonical_string()
    );
    assert_eq!(pole(SLASH, true), usual);
    let other = pole(SLASH_OF_AN_END, true);
    assert!(
        !massless(&usual).is_zero() && massless(&usual) != usual,
        "{usual}"
    );
    assert!(
        (massless(&other) + massless(&usual)).expand().is_zero(),
        "{other}"
    );
    assert_eq!(
        (&other - massless(&other)).expand(),
        (&usual - massless(&usual)).expand()
    );
}
