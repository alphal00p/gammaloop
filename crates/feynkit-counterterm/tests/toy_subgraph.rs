//! The evanescent toy subgraph of report sec:m-beyond and the scout's
//! prototype: `int_k (q-hat)^2 / ((k^2 - m^2)(q^2 - m^2))` on the s-channel
//! bubble of `phi^4`, `q` the momentum of the second line. The independent
//! oracle is the stand-alone toolkit (`bmhvkit.loop.uv_pole`):
//! `N_0 = qhat^2 / 3`, `N_1 = q^2 / 6 - m^2` in units of `i/(16 pi^2 eps)`
//! (`q` the external momentum through the bubble), independent of `M_UV`.

use feynkit_counterterm::{
    CountertermExtractor, CountertermRequest, ExtractionError, LaurentKey, OverallFactor,
    Unimplemented,
};
use feynkit_generator::{GenerationOptions, Process};
use feynkit_graph::{EdgeId, FeynmanDiagram, symbols};
use feynkit_model::Model;
use idenso::{
    dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraSettings, SymbolicTensor},
};
use linnet::half_edge::{
    involution::HedgePair,
    subgraph::{ModifySubSet, SuBitGraph},
};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, FunctionBuilder, Symbol},
    symbol,
};

fn spaces() -> BmhvSpaces {
    BmhvSpaces::new(symbol!("toy::d"), symbol!("toy::dh")).unwrap()
}

fn extractor() -> CountertermExtractor {
    CountertermExtractor::new(spaces(), symbol!("toy::eps"), symbol!("toy::eta"))
}

fn bubble() -> FeynmanDiagram {
    let options = GenerationOptions::default()
        .threads(1)
        .with_loop_count(1, 1)
        .unwrap();
    Process::new(["phi", "phi"], ["phi", "phi"])
        .generate_diagrams(Model::phi4(), &options)
        .unwrap()
        .diagrams
        .remove(0)
}

/// Whether two tensor expressions agree after the scheme's canonicalisation.
fn same(actual: &Atom, expected: &Atom) -> bool {
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces()))),
        epsilon: true,
        ..Default::default()
    };
    SymbolicTensor::infer(actual - expected)
        .unwrap()
        .simplify_algebra(&settings)
        .unwrap()
        .to_dots()
        .unwrap()
        .expression()
        .expand()
        == Atom::Zero
}

fn momentum(edge: usize, dimension: Symbol) -> Atom {
    symbols::momentum().call((edge, Minkowski {}.new_rep(dimension).to_symbolic([])))
}

#[test]
fn toy_subgraph_matches_the_toolkit_and_is_independent_of_the_auxiliary_mass() {
    let diagram = bubble();
    let basis = diagram
        .momentum_basis_of(&diagram.momentum_subgraph())
        .unwrap();
    // Edge 4 carries k, edge 5 carries -k + Q(1) - Q(2).
    assert_eq!(basis.loop_edges.len(), 1);
    let (dh, d) = (spaces().hat(), spaces().full());
    let c = Atom::var(symbol!("toy::c"));
    let q = symbols::momentum().call((5, Minkowski {}.new_rep(dh).to_symbolic([c])));
    let request = CountertermRequest::one_loop()
        .with_numerator(&q * &q)
        .with_overall_factor(OverallFactor::Omitted);
    let extractor = extractor();
    let laurent = extractor.extract(&diagram, &request).unwrap();

    let external = |dimension: Symbol| momentum(1, dimension) - momentum(2, dimension);
    let qhat = external(dh);
    let n0 = ETS.metric_literal(&qhat, &qhat) / Atom::num(3);
    let full_dot = |left: usize, right: usize| {
        FunctionBuilder::new(SPENSO_TAG.dot)
            .add_arg(momentum(left, d))
            .add_arg(momentum(right, d))
            .finish()
    };
    let dot = full_dot(1, 1) - Atom::num(2) * full_dot(1, 2) + full_dot(2, 2);
    let mass = Atom::var(symbol!("UFO::mass"));
    let n1 = dot / Atom::num(6) - mass.pow(Atom::num(2));
    assert!(
        same(laurent.n0().unwrap().expression(), &n0),
        "N0 = {}",
        laurent.n0().unwrap().expression()
    );
    assert!(
        same(laurent.n1().unwrap().expression(), &n1),
        "N1 = {}",
        laurent.n1().unwrap().expression()
    );
    // No higher tag at the pole, and the poles do not know M_UV.
    assert!(
        laurent
            .coefficient(LaurentKey { tag: 2, eps: -1 })
            .is_none()
    );
    assert!(laurent.poles_independent_of(extractor.uv_mass().as_view()));
    // The finite term does (it is not local counterterm data).
    assert_eq!(laurent.max_eps_power(), 0);
    let finite = laurent.coefficient(LaurentKey { tag: 1, eps: 0 }).unwrap();
    assert!(finite.expression().contains(extractor.uv_mass().as_view()));
    // K drops eta/eps; K_eta - K = N1 (eq:m-K).
    let k = laurent.k().unwrap();
    let k_eta = laurent.k_eta().unwrap();
    assert!(same(
        k.coefficient(LaurentKey { tag: 0, eps: -1 })
            .unwrap()
            .expression(),
        &n0
    ));
    assert!(k.coefficient(LaurentKey { tag: 0, eps: 0 }).is_none());
    assert!(same(
        k_eta
            .coefficient(LaurentKey { tag: 0, eps: 0 })
            .unwrap()
            .expression(),
        &n1
    ));
    // The physical projection removes the evanescent N0 and keeps N1.
    let projected = laurent.physical_projection(&spaces()).unwrap();
    assert!(
        projected
            .coefficient(LaurentKey { tag: 0, eps: -1 })
            .is_none()
    );
}

#[test]
fn convergent_and_tree_regions_give_zero() {
    let options = GenerationOptions::default()
        .threads(1)
        .with_loop_count(0, 0)
        .unwrap();
    let tree = Process::new(["phi", "phi"], ["phi", "phi"])
        .generate_diagrams(Model::phi4(), &options)
        .unwrap()
        .diagrams
        .remove(0);
    let laurent = extractor()
        .extract(&tree, &CountertermRequest::one_loop())
        .unwrap();
    assert!(laurent.is_zero());
}

#[test]
fn requests_beyond_one_loop_are_refused_clearly() {
    let diagram = bubble();
    let error = extractor()
        .extract(&diagram, &CountertermRequest::new(2))
        .unwrap_err();
    assert!(matches!(
        error,
        ExtractionError::NotImplemented(Unimplemented::LoopOrder { requested: 2 })
    ));
    assert!(
        error
            .to_string()
            .contains("only loop order 1 is implemented")
    );
}

#[test]
fn coupling_values_with_poles_are_refused_instead_of_misread() {
    // The coefficient reader takes non-negative powers of eps and eta only; a
    // coupling value with a pole used to leave eps^-1 or eta^-1 inside the
    // coefficients (e.g. a double pole and log(M_UV) in c[0, -1]).
    let diagram = bubble();
    let (eps, eta) = (
        Atom::var(symbol!("toy::eps")),
        Atom::var(symbol!("toy::eta")),
    );
    let g = Atom::var(symbol!("toy::g"));
    let base = CountertermRequest::one_loop()
        .with_numerator(g.clone())
        .with_overall_factor(OverallFactor::Omitted);
    for value in [&g / &eps, &g / &eta] {
        let request = base.clone().with_coupling_value(g.clone(), value);
        let error = extractor().extract(&diagram, &request).unwrap_err();
        assert!(matches!(error, ExtractionError::Series(_)), "{error}");
    }
    // Non-negative powers stay supported: g (1 + eta + eps) gives the plain pole
    // plus the tagged pole with the same residue.
    let request = base.with_coupling_value(g.clone(), &g * (Atom::num(1) + &eta + &eps));
    let laurent = extractor().extract(&diagram, &request).unwrap();
    let n0 = laurent.n0().unwrap().expression().clone();
    assert_eq!(n0, g);
    assert_eq!(laurent.n1().unwrap().expression(), &g);
}

/// The `phi^4` model in format version 2 with `mass: ZERO`, the declared
/// squared mass `mass_squared: mass` (the parameter `mass` read as `M^2`) and
/// the propagator denominator `denominator`.
fn declared_squared_mass_model(denominator: &str) -> Result<Model, String> {
    let json = Model::phi4()
        .to_json()
        .unwrap()
        .replacen('{', "{\"schema_version\":2,", 1)
        .replacen(
            "\"mass\":\"mass\"",
            "\"mass\":\"ZERO\",\"mass_squared\":\"mass\"",
            1,
        )
        .replacen("(P(idx(1,1)))^2+-1*mass^2", denominator, 1);
    Model::from_json(&json).map_err(|error| error.to_string())
}

#[test]
fn declared_squared_masses_enter_the_lines() {
    // The lines of a particle with a declared squared mass M^2 = mass are
    // massive: the toy numerator gives the N1 of the massive bubble with
    // mass^2 read as mass.
    let c = Atom::var(symbol!("toy::c"));
    let q = symbols::momentum().call((5, Minkowski {}.new_rep(spaces().hat()).to_symbolic([c])));
    let request = CountertermRequest::one_loop()
        .with_numerator(&q * &q)
        .with_overall_factor(OverallFactor::Omitted);
    let model = declared_squared_mass_model("(P(idx(1,1)))^2-mass").unwrap();
    let options = GenerationOptions::default()
        .threads(1)
        .with_loop_count(1, 1)
        .unwrap();
    let declared = Process::new(["phi", "phi"], ["phi", "phi"])
        .generate_diagrams(model, &options)
        .unwrap()
        .diagrams
        .remove(0);
    let laurent = extractor().extract(&declared, &request).unwrap();
    let massive = extractor().extract(&bubble(), &request).unwrap();
    let mass = Atom::var(symbol!("UFO::mass"));
    let expected = massive
        .n1()
        .unwrap()
        .expression()
        .replace(mass.pow(Atom::num(2)).to_pattern())
        .with(mass.to_pattern());
    let n1 = laurent.n1().unwrap().expression().clone();
    assert!(n1.contains(mass.as_view()), "N1 = {n1}");
    assert!(same(&n1, &expected), "N1 = {n1}");
    // A denominator that disagrees with the declared squared mass is refused
    // when the model is loaded.
    let error = declared_squared_mass_model("2*((P(idx(1,1)))^2-mass)").unwrap_err();
    assert!(error.contains("squared mass"), "{error}");
}

/// The bubble of `phi^4` with the propagator of the model changed by `change`.
fn bubble_with(change: impl Fn(String) -> String) -> FeynmanDiagram {
    let model = Model::from_json(&change(Model::phi4().to_json().unwrap())).unwrap();
    let options = GenerationOptions::default()
        .threads(1)
        .with_loop_count(1, 1)
        .unwrap();
    Process::new(["phi", "phi"], ["phi", "phi"])
        .generate_diagrams(model, &options)
        .unwrap()
        .diagrams
        .remove(0)
}

#[test]
fn a_line_with_another_denominator_in_the_model_file_is_refused() {
    // Every line is calculated with `P^2 - M^2`, so another denominator, or none, would give the value of another graph.
    const LINE: &str = "(P(idx(1,1)))^2+-1*mass^2";
    let with = |denominator: &str| {
        bubble_with(|json| {
            assert_eq!(json.matches(LINE).count(), 1);
            json.replace(LINE, denominator)
        })
    };
    let c = Atom::var(symbol!("toy::c"));
    let q = symbols::momentum().call((5, Minkowski {}.new_rep(spaces().hat()).to_symbolic([c])));
    let request = CountertermRequest::one_loop()
        .with_numerator(&q * &q)
        .with_overall_factor(OverallFactor::Omitted);
    let expected = extractor().extract(&bubble(), &request).unwrap();
    // The same denominator in another spelling gives the same value.
    let same = extractor()
        .extract(&with("(P(1)-mass)*(P(1)+mass)"), &request)
        .unwrap();
    assert_eq!(same.to_expression(), expected.to_expression());
    assert!(!expected.is_zero());

    let refused = |diagram: &FeynmanDiagram| match extractor().extract(diagram, &request) {
        Err(ExtractionError::UnsupportedPropagator {
            edge,
            particle,
            found,
        }) => {
            assert!((4..=5).contains(&edge), "{edge}");
            assert_eq!(particle, "phi");
            found
        }
        other => panic!("{other:?}"),
    };
    let squared = refused(&with("((P(idx(1,1)))^2-mass^2)^2"));
    assert!(
        squared.starts_with("the denominator ") && squared.ends_with(" in phi_prop"),
        "{squared}"
    );
    assert!(refused(&with("P(1)^2")).ends_with(" in phi_prop"));
    // The entry goes, and with it its name in the particle.
    let missing = bubble_with(|json| {
        let (before, rest) = json.split_once("\"propagators\":[{").unwrap();
        let (_, after) = rest.split_once("}]").unwrap();
        let json = format!("{before}\"propagators\":[]{after}");
        assert_eq!(json.matches("\"propagator\":\"phi_prop\"").count(), 1);
        json.replace("\"propagator\":\"phi_prop\"", "\"propagator\":null")
    });
    assert!(refused(&missing).starts_with("no propagator"));
}

/// Two scalars `phi` and `X` with the vertices `phi^2 X` and `phi^4`.
const TWO_SCALARS: &str = r#"{
  "name": "two_scalars",
  "restriction": null,
  "orders": [{"name": "SCALAR", "expansion_order": 99, "hierarchy": 1}],
  "parameters": [
    {"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal", "parameter_type": "real", "value": [0.0, 0.0], "expression": null},
    {"name": "mass", "lhablock": "SCALAR", "lhacode": [1], "nature": "external", "parameter_type": "real", "value": [1.0, 0.0], "expression": null},
    {"name": "MX", "lhablock": "SCALAR", "lhacode": [2], "nature": "external", "parameter_type": "real", "value": [2.0, 0.0], "expression": null},
    {"name": "g", "lhablock": "SCALAR", "lhacode": [3], "nature": "external", "parameter_type": "real", "value": [1.0, 0.0], "expression": null},
    {"name": "lam", "lhablock": "SCALAR", "lhacode": [4], "nature": "external", "parameter_type": "real", "value": [1.0, 0.0], "expression": null}
  ],
  "particles": [
    {"pdg_code": 9000001, "name": "phi", "antiname": "phi", "spin": 1, "color": 1, "mass": "mass", "width": "ZERO", "texname": "phi", "antitexname": "phi", "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0, "propagating": true, "goldstone": false, "propagator": "phi_prop"},
    {"pdg_code": 9000002, "name": "X", "antiname": "X", "spin": 1, "color": 1, "mass": "MX", "width": "ZERO", "texname": "X", "antitexname": "X", "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0, "propagating": true, "goldstone": false, "propagator": "X_prop"}
  ],
  "propagators": [
    {"name": "phi_prop", "particle": "phi", "numerator": "1𝑖", "denominator": "P(1)^2-mass^2"},
    {"name": "X_prop", "particle": "X", "numerator": "X_NUMERATOR", "denominator": "X_DENOMINATOR"}
  ],
  "lorentz_structures": [
    {"name": "SCALAR3", "spins": [1, 1, 1], "structure": "1"},
    {"name": "SCALAR4", "spins": [1, 1, 1, 1], "structure": "1"}
  ],
  "couplings": [
    {"name": "GC_3", "expression": "-1𝑖*g", "orders": [["SCALAR", 1]], "value": [0.0, -1.0]},
    {"name": "GC_4", "expression": "-1𝑖*lam", "orders": [["SCALAR", 1]], "value": [0.0, -1.0]}
  ],
  "vertex_rules": [
    {"name": "V_3", "particles": ["phi", "phi", "X"], "color_structures": ["1"], "lorentz_structures": ["SCALAR3"], "couplings": [["GC_3"]]},
    {"name": "V_4", "particles": ["phi", "phi", "phi", "phi"], "color_structures": ["1"], "lorentz_structures": ["SCALAR4"], "couplings": [["GC_4"]]}
  ],
  "functions": [],
  "form_factors": []
}"#;

/// The numerator and the denominator of the line of `X`: the ordinary ones, the same line with a factor two in both,
/// which is refused, and a numerator that is not calculated with.
const ORDINARY: [&str; 2] = ["1𝑖", "P(1)^2-MX^2"];
const DOUBLED: [&str; 2] = ["2𝑖", "2*(P(1)^2-MX^2)"];
const UNREAD: [&str; 2] = ["1𝑖*Mass(id)", "P(1)^2-MX^2"];

/// The edge, the particle and the two nodes of an inner line.
type InnerLine = (usize, String, [usize; 2]);

/// The one-loop graphs with `legs` legs `phi` on either side, each with its inner lines.
fn graphs_with_x(
    legs: usize,
    [numerator, denominator]: [&str; 2],
) -> Vec<(FeynmanDiagram, Vec<InnerLine>)> {
    let text = TWO_SCALARS
        .replace("X_NUMERATOR", numerator)
        .replace("X_DENOMINATOR", denominator);
    let options = GenerationOptions::default()
        .threads(1)
        .with_loop_count(1, 1)
        .unwrap();
    let diagrams = Process::new(vec!["phi"; legs], vec!["phi"; legs])
        .generate_diagrams(Model::from_json(&text).unwrap(), &options)
        .unwrap()
        .diagrams;
    let with_lines = |diagram: FeynmanDiagram| {
        let graph = diagram.underlying();
        let lines = graph
            .iter_edges_of(&diagram.internal_subgraph())
            .map(|(pair, edge, data)| {
                let HedgePair::Paired { source, sink } = pair else {
                    panic!("an inner line with one end");
                };
                let particle = diagram.model().particle_by_id(data.data.particle).unwrap();
                let nodes = [source, sink].map(|half| graph.node_id(half).0);
                (edge.0, particle.name.clone(), nodes)
            })
            .collect();
        (diagram, lines)
    };
    diagrams.into_iter().map(with_lines).collect()
}

/// Whether the lines join the same two nodes.
fn parallel(lines: &[&InnerLine]) -> bool {
    let ends = |line: &InnerLine| (line.2[0].min(line.2[1]), line.2[0].max(line.2[1]));
    let first = ends(lines[0]);
    first.0 != first.1 && lines.iter().all(|line| ends(line) == first)
}

/// A forest element of two nodes holds the near half of a line that joins them to the rest of the graph. Nothing of this
/// line enters the integral, so its form in the model file makes no difference.
#[test]
fn a_line_that_the_forest_element_cuts_is_not_looked_at() {
    // a loop of two lines phi, joined by X to the third vertex
    let values = |line: [&str; 2]| {
        let mut values = Vec::new();
        for (diagram, lines) in graphs_with_x(2, line) {
            let (bridge, inside): (Vec<_>, Vec<_>) =
                lines.iter().partition(|(_, name, _)| name == "X");
            if bridge.len() != 1 || inside.len() != 2 || !parallel(&inside) {
                continue;
            }
            let graph = diagram.underlying();
            let mut selected: SuBitGraph = graph.empty_subgraph();
            for half in graph.iter_edges().flat_map(|(pair, ..)| match pair {
                HedgePair::Paired { source, sink } => vec![source, sink],
                HedgePair::Unpaired { hedge, .. } => vec![hedge],
                HedgePair::Split { .. } => panic!("a whole graph has no split line"),
            }) {
                if inside[0].2.contains(&graph.node_id(half).0) {
                    selected.add(half);
                }
            }
            let cut = graph
                .iter_edges_of(&selected)
                .filter(|(pair, ..)| matches!(pair, HedgePair::Split { .. }))
                .map(|(_, edge, _)| edge.0)
                .collect::<Vec<_>>();
            assert_eq!(cut, [bridge[0].0]);
            let request = CountertermRequest::one_loop().with_forest_element(selected);
            let laurent = extractor().extract(&diagram, &request).unwrap();
            assert!(!laurent.is_zero());
            values.push(laurent.to_expression());
        }
        values
    };
    let expected = values(ORDINARY);
    assert!(!expected.is_empty());
    assert_eq!(values(DOUBLED), expected);
    assert_eq!(values(UNREAD), expected);
}

/// The denominator of a line with the power zero does not enter the integral. With its own power it does, and the line is
/// refused; its numerator is looked at in both cases.
#[test]
fn a_denominator_with_the_power_zero_is_not_looked_at() {
    // the loop of the lines phi and X between two vertices
    let bubble = |line: [&str; 2]| {
        let mut found = graphs_with_x(1, line)
            .into_iter()
            .filter_map(|(diagram, lines)| {
                let x = lines.iter().find(|(_, name, _)| name == "X")?.0;
                let two = lines.len() == 2 && parallel(&lines.iter().collect::<Vec<_>>());
                two.then_some((diagram, x))
            });
        let bubble = found.next().expect("the loop of phi and X");
        assert!(found.next().is_none());
        bubble
    };
    let one = CountertermRequest::one_loop()
        .with_numerator(Atom::num(1))
        .with_overall_factor(OverallFactor::Omitted);
    let without = |request: &CountertermRequest, x: usize| {
        request.clone().with_edge_powers([(EdgeId(x), 0)].into())
    };
    let [ordinary, doubled] = [ORDINARY, DOUBLED].map(|line| {
        let (diagram, x) = bubble(line);
        extractor().extract(&diagram, &without(&one, x)).unwrap()
    });
    assert!(!ordinary.is_zero());
    assert_eq!(doubled.to_expression(), ordinary.to_expression());

    let (diagram, x) = bubble(DOUBLED);
    let refused = extractor().extract(&diagram, &one);
    assert!(
        matches!(&refused, Err(ExtractionError::UnsupportedPropagator { edge, particle, .. })
            if *edge == x && particle == "X"),
        "{refused:?}"
    );
    let (diagram, x) = bubble(UNREAD);
    let own = CountertermRequest::one_loop();
    for request in [without(&own, x), own] {
        let refused = extractor().extract(&diagram, &request);
        assert!(
            matches!(&refused, Err(ExtractionError::UnreadPropagatorNumerator { edge, .. })
                if *edge == x),
            "{refused:?}"
        );
    }
}

/// The numerator and the powers of a request decide whether it diverges, not those of the graph. The triangle of X and two
/// lines phi converges. With the power zero for X it is the loop of two lines, and with the square of a momentum in the
/// numerator it diverges as well. Both have the pole 1 in units of `i/(16 pi^2 eps)`.
#[test]
fn the_numerator_and_the_powers_of_the_request_decide_whether_it_diverges() {
    let triangles = |line: [&str; 2]| {
        let mut triangles = Vec::new();
        for (diagram, lines) in graphs_with_x(2, line) {
            let mut x = lines.iter().filter(|(_, name, _)| name == "X");
            let (Some(first), None) = (x.next(), x.next()) else {
                continue;
            };
            // three lines in one loop, no two of them between the same nodes
            let ends = |line: &InnerLine| (line.2[0].min(line.2[1]), line.2[0].max(line.2[1]));
            let pairs: std::collections::BTreeSet<_> = lines.iter().map(ends).collect();
            if lines.len() == 3 && pairs.len() == 3 && pairs.iter().all(|(low, high)| low != high) {
                let edge = first.0;
                triangles.push((diagram, edge));
            }
        }
        assert!(!triangles.is_empty());
        triangles
    };
    let with_numerator = |numerator: Atom| {
        CountertermRequest::one_loop()
            .with_numerator(numerator)
            .with_overall_factor(OverallFactor::Omitted)
    };
    let pole = |diagram: &FeynmanDiagram, request: &CountertermRequest| {
        let laurent = extractor().extract(diagram, request).unwrap();
        assert!(laurent.n1().unwrap().expression().is_zero());
        laurent.n0().unwrap().expression().clone()
    };
    let one = with_numerator(Atom::num(1));
    for line in [ORDINARY, DOUBLED] {
        for (diagram, x) in triangles(line) {
            let without_x = one.clone().with_edge_powers([(EdgeId(x), 0)].into());
            assert_eq!(pole(&diagram, &without_x), Atom::num(1), "{line:?}");
        }
    }
    for (diagram, x) in triangles(ORDINARY) {
        assert!(extractor().extract(&diagram, &one).unwrap().is_zero());
        let index = Atom::var(symbol!("toy::c"));
        let full = Minkowski {}.new_rep(spaces().full()).to_symbolic([index]);
        let momentum = symbols::momentum().call((x, full));
        let square = with_numerator(&momentum * &momentum);
        assert_eq!(pole(&diagram, &square), Atom::num(1));
    }
}
