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
use feynkit_graph::{FeynmanDiagram, symbols};
use feynkit_model::Model;
use idenso::{
    dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraSettings, SymbolicTensor},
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
