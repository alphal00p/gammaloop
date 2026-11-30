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

use feynkit_counterterm::{CountertermExtractor, CountertermRequest, LaurentKey};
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
        .generate_diagrams(example_model(), &options)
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
