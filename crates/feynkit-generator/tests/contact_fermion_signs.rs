//! The signs of graphs with contacts: vertices whose anticommuting legs are not one antiparticle
//! and one particle.
//!
//! The absolute sign checks use hand calculations or models with pair vertices, where every vertex
//! continues one line: a contact is the exchange of a field with a constant propagator, and the
//! particle and the antiparticle of a field may exchange their names. One cross section is compared
//! with a textbook trace. The grouping and DOT checks compare against the original contact
//! diagrams.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_amplitude::SpinSum;
use feynkit_generator::{
    Counts, Cuts, ExternalLabel, FeynmanDiagramRulesExt, GenerationError, GraphGroupingOptions,
    Grouping, Loops, NumeratorOptions, Orders, Process, Request, Restrict, Run, Symmetrize,
    TopologyRules,
};
use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_graph::symbols;
use feynkit_graph::{DotDiagram, FeynmanDiagram};
use feynkit_kinematics::symbols as kinematics_symbols;
use feynkit_model::Model;
use idenso::dirac::AGS;
use idenso::representations::Bispinor;
use idenso::tensor::{AlgebraSettings, ContractSettings, SymbolicTensor};
use serde_json::json;
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::dimension::Dimension;
use spenso::structure::representation::{Minkowski, RepName};
use symbolica::atom::{Atom, AtomCore, Symbol};
use symbolica::{function, symbol};

/// Name, name of the antiparticle, PDG code, spin (-1 for a ghost), and the numerator of the
/// propagator. The spinors and `H` have the mass `M`.
type Field = (&'static str, &'static str, i64, i64, &'static str);

const SPINOR: &str = "1𝑖*(PSlash(2,1)+M*Identity(2,1))";
const FIELDS: [Field; 15] = [
    ("e-", "e+", 11, 2, SPINOR),
    ("n-", "n+", 17, 2, SPINOR),
    ("m-", "m+", 13, 2, SPINOR),
    // The charge conjugate of m-: its particle is the antiparticle of m-.
    ("t-", "t+", 15, 2, SPINOR),
    ("h", "h", 25, 1, "1𝑖"),
    ("H", "H", 35, 1, "1𝑖"),
    ("v", "v", 22, 3, "-1𝑖*Metric(1,2)"),
    // A line of u or r joins two vertices with different rules.
    ("u", "u~", 9000006, 3, "-1𝑖*Metric(1,2)"),
    ("r", "r~", 9000007, 1, "1𝑖"),
    ("w", "w~", 9000001, -1, "1𝑖"),
    // The field w with commuting values.
    ("s", "s~", 9000002, 1, "1𝑖"),
    ("c", "c~", 9000003, -1, "1𝑖"),
    ("d", "d~", 9000004, -1, "1𝑖"),
    // The field d with exchanged names, b = d~. The exchange of the two ends of its propagator
    // changes the sign.
    ("b", "b~", 9000005, -1, "-1𝑖"),
    // A ghost that is its own antiparticle.
    ("k", "k", 9000008, -1, "1𝑖"),
];

/// A vertex rule. It has no `order` if it is for a file of version 1.
struct Rule {
    particles: &'static [&'static str],
    order: &'static [usize],
    /// The Lorentz structures with their couplings.
    terms: Vec<(&'static str, &'static str)>,
}

fn rule<const N: usize>(
    particles: &'static [&'static str],
    order: &'static [usize],
    terms: [(&'static str, &'static str); N],
) -> Rule {
    Rule {
        particles,
        order,
        terms: terms.to_vec(),
    }
}

fn model(version: u32, rules: &[Rule]) -> Arc<Model> {
    let mut particles = Vec::new();
    let mut propagators = Vec::new();
    for (name, antiname, pdg, spin, numerator) in FIELDS {
        let ghost = if spin == -1 { 1 } else { 0 };
        let (mass, denominator) = if spin == 2 || name == "H" {
            ("M", "P(-1)**2-M**2")
        } else {
            ("ZERO", "P(-1)**2")
        };
        let mut both = vec![(name, antiname, pdg, ghost)];
        if name != antiname {
            both.push((antiname, name, -pdg, -ghost));
        }
        for (name, antiname, pdg, ghost) in both {
            particles.push(json!({
                "pdg_code": pdg, "name": name, "antiname": antiname, "spin": spin, "color": 1,
                "mass": mass, "width": "ZERO", "texname": name,
                "antitexname": antiname, "charge": 0.0, "ghost_number": ghost,
                "lepton_number": 0, "y_charge": 0
            }));
        }
        propagators.push(json!({
            "name": format!("{name}_propagator"), "particle": name,
            "numerator": numerator, "denominator": denominator
        }));
    }
    let spin = |name: &str| {
        (FIELDS.iter())
            .find(|field| field.0 == name || field.1 == name)
            .unwrap()
            .3
    };
    let mut structures = Vec::new();
    let mut couplings = Vec::new();
    let mut vertex_rules = Vec::new();
    for Rule {
        particles,
        order,
        terms,
    } in rules
    {
        let spins = particles.iter().map(|name| spin(name)).collect::<Vec<_>>();
        let mut names = [vec![], vec![]];
        for (structure, coupling) in terms {
            let [structure_name, coupling_name] =
                ["L", "GC_"].map(|kind| format!("{kind}{}", structures.len()));
            structures
                .push(json!({"name": structure_name, "spins": spins, "structure": structure}));
            couplings.push(json!({
                "name": coupling_name, "expression": coupling, "orders": [["NP", 1]], "value": null
            }));
            names[0].push(structure_name);
            names[1].push(coupling_name);
        }
        let mut rule = json!({
            "name": particles.concat(), "particles": particles, "color_structures": ["1"],
            "lorentz_structures": names[0], "couplings": [names[1]]
        });
        if version > 1 {
            rule["grassmann_order"] = json!(order);
        }
        vertex_rules.push(rule);
    }
    let mut definition = json!({
        "name": "contacts",
        "restriction": null,
        "orders": [{"name": "NP", "expansion_order": 99, "hierarchy": 1}],
        "parameters": [
            {"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
             "parameter_type": "real", "value": [0.0, 0.0], "expression": null},
            {"name": "M", "lhablock": "MASS", "lhacode": [11], "nature": "external",
             "parameter_type": "real", "value": [2.0, 0.0], "expression": null}
        ],
        "particles": particles,
        "propagators": propagators,
        "lorentz_structures": structures,
        "couplings": couplings,
        "vertex_rules": vertex_rules
    });
    if version > 1 {
        definition["schema_version"] = json!(version);
    }
    Arc::new(Model::from_json(&definition.to_string()).unwrap())
}

/// Also graphs with an exchanged field that ends in a tadpole.
fn topology() -> TopologyRules {
    TopologyRules::new().with_zero_flow_edges(true)
}

fn amplitude(initial: &[&'static str], finals: &[&'static str], loops: usize) -> Request {
    Process::new(initial.iter().copied(), finals.iter().copied())
        .amplitude(Loops::total(loops..=loops))
        .with_topology(topology())
}

fn cross_section(initial: &[&'static str], finals: &[&'static str]) -> Request {
    Process::new(initial.iter().copied(), finals.iter().copied())
        .cross_section(Loops::forward(1..=1))
        .with_topology(topology())
        .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0))
}

/// The request in which a graph and its mirror image are one.
fn mirrored(request: &Request) -> Request {
    let cuts = (Cuts::new().with_blobs(1..=1)).with_spectators(0..=0);
    (request.clone()).with_cuts(cuts.with_symmetrize_left_right(true))
}

fn momentum(label: usize, index: Atom) -> Atom {
    kinematics_symbols::momentum().call((label, index))
}

/// Close the open spinor lines: each `[field, conjugate]` is a pair of external legs, by whether
/// the leg is a field or a conjugate field of a vertex, and gets the matrix `mass + Q(leg)` for the
/// first of the two legs.
fn closed(pairs: &[[usize; 2]], mass: i64) -> Atom {
    let slot = |leg: usize| {
        let hedge = symbols::hedge_index().call((leg, 1));
        Bispinor {}.new_rep(4).to_symbolic([hedge])
    };
    (pairs.iter()).fold(Atom::num(1), |product, &[field, conjugate]| {
        let first = field.min(conjugate);
        let index = Minkowski {}.new_rep(4).to_symbolic([Atom::num(70 + first)]);
        let slash = function!(AGS.gamma, slot(field), slot(conjugate), index.clone())
            * momentum(first, index);
        product * (slash + Atom::num(mass) * ETS.metric(slot(field), slot(conjugate)))
    })
}

fn build(model: &Arc<Model>, request: &Request, projector: &Atom) -> Vec<FeynmanDiagram> {
    let options = NumeratorOptions::default().with_projector(projector.clone());
    build_with(model, request, &options)
}

fn build_with(
    model: &Arc<Model>,
    request: &Request,
    options: &NumeratorOptions,
) -> Vec<FeynmanDiagram> {
    let run = Run::default().threads(1);
    let built = (request.generate(Arc::clone(model), &run).unwrap())
        .build(options, &run)
        .unwrap();
    built.diagrams().to_vec()
}

/// The external states of a cross section after the spin sums of its beams.
fn spin_sums(diagram: &FeynmanDiagram) -> Atom {
    let model = diagram.model();
    let mut states = diagram.projector().expression().clone();
    for (edge, _, data) in diagram.edges() {
        if data.external.is_some() {
            let particle = model.particle_by_id(data.particle).unwrap();
            let momentum = kinematics_symbols::momentum().call(edge.0);
            states = (SpinSum::new(particle, model).unwrap())
                .apply(&states, &momentum, edge.0, None, None)
                .unwrap();
        }
    }
    states
}

/// The label of the momentum of external leg `index`, and of the internal lines of a spinor.
const EXTERNAL: usize = 1000;
const INTERNAL: usize = 2000;

fn gram(left: usize, right: usize) -> i64 {
    let vector = |label: usize| match label {
        2011 => [5, 1, -2, 3],
        2013 => [11, -3, 4, 1],
        leg => {
            let leg = i64::try_from(leg - EXTERNAL).unwrap();
            [7 + leg, 1 + leg * leg, 2 - leg, 3]
        }
    };
    minkowski_product(vector(left), vector(right))
}

fn minkowski_product(left: [i64; 4], right: [i64; 4]) -> i64 {
    let products = left.into_iter().zip(right);
    (products.map(|(left, right)| left * right).enumerate())
        .map(|(component, product)| if component == 0 { product } else { -product })
        .sum()
}

/// Everything that multiplies the denominators, for one momentum of all lines of a field in the
/// direction from the conjugate field to the field.
fn value(diagram: &FeynmanDiagram) -> Atom {
    value_with(diagram, diagram.projector().expression())
}

/// [`value`] with other external states.
fn value_with(diagram: &FeynmanDiagram, states: &Atom) -> Atom {
    let model = diagram.model();
    let mut value = diagram.numerator().unwrap().expression()
        * diagram.numerator_prefactor().expression()
        * states
        * evaluate_overall_factor(diagram.overall_factor().as_view());
    let index = || Atom::var(symbol!("contacts::index_"));
    let mut labels = BTreeSet::new();
    for (edge, _, data) in diagram.edges() {
        let pdg_code = model.particle_by_id(data.particle).unwrap().pdg_code;
        let (label, sign) = match (&data.external, pdg_code.unsigned_abs()) {
            (Some(leg), _) => (EXTERNAL + leg.index, 1),
            (None, 15) => (INTERNAL + 13, -pdg_code.signum()),
            (None, 11 | 13) => (
                INTERNAL + usize::try_from(pdg_code.unsigned_abs()).unwrap(),
                pdg_code.signum(),
            ),
            _ => continue,
        };
        value = (value.replace(momentum(edge.0, index()).to_pattern()))
            .with((momentum(label, index()) * Atom::num(sign)).to_pattern());
        labels.insert(label);
    }
    reduce(value, &labels, &|left, right| Atom::num(gram(left, right)))
}

/// Contract `value` and replace the products of the momenta `labels`.
fn reduce(value: Atom, labels: &BTreeSet<usize>, gram: &dyn Fn(usize, usize) -> Atom) -> Atom {
    let scalars = ContractSettings {
        collect_chains: false,
        collect_traces: false,
        ..Default::default()
    };
    let mut value = (SymbolicTensor::infer(value).unwrap())
        .with_lorentz_dimension(Dimension::Concrete(4))
        .unwrap()
        .contract(ContractSettings::default().without_rank_one_tensors())
        .unwrap()
        .simplify_algebra(&AlgebraSettings::hep())
        .unwrap()
        .contract(scalars)
        .unwrap()
        .into_expression()
        .expand();
    let [first, second] =
        ["contacts::first___", "contacts::second___"].map(|name| Atom::var(symbol!(name)));
    for &left in labels {
        for &right in labels {
            for head in [SPENSO_TAG.dot, ETS.metric] {
                let product = function!(
                    head,
                    momentum(left, first.clone()),
                    momentum(right, second.clone())
                );
                value = (value.replace(product.to_pattern())).with(gram(left, right).to_pattern());
            }
        }
    }
    value
}

/// The values of all graphs in the parameters of the model, in an order that does not depend on
/// the order of the graphs.
fn values(model: &Arc<Model>, request: &Request, projector: &Atom) -> Vec<Atom> {
    values_of(&build(model, request, projector), value)
}

fn values_of(diagrams: &[FeynmanDiagram], value: impl Fn(&FeynmanDiagram) -> Atom) -> Vec<Atom> {
    let mut values = (diagrams.iter())
        .map(|diagram| diagram.model().expand_couplings(&value(diagram)).expand())
        .collect::<Vec<_>>();
    assert!(!values.is_empty(), "no graph");
    for value in &values {
        assert!(!value.is_zero(), "a zero tests nothing");
        assert!(
            !value.contains_symbol(kinematics_symbols::momentum()),
            "not reduced: {value}"
        );
    }
    values.sort_by_cached_key(Atom::to_canonical_string);
    values
}

fn sum(values: Vec<Atom>) -> Atom {
    let sum = (values.into_iter()).fold(Atom::Zero, |sum, value| sum + value);
    let sum = sum.expand();
    assert!(!sum.is_zero(), "the graphs cancel");
    sum
}

/// The counts are those of the graphs. Return them with the weights of the graphs.
fn assert_counts(model: &Arc<Model>, request: &Request) -> (Counts, Vec<Atom>) {
    let run = Run::default().threads(1);
    let counts = request.count(Arc::clone(model), &run).unwrap();
    let mut weights = (build(model, request, &Atom::num(1)).iter())
        .map(|diagram| evaluate_overall_factor(diagram.overall_factor().as_view()))
        .collect::<Vec<_>>();
    let weight = (weights.iter()).fold(Atom::Zero, |sum, weight| sum + weight);
    assert_eq!(counts.diagrams, weights.len().into());
    assert_eq!(
        counts.physical_weight.to_string(),
        weight.expand().to_string()
    );
    weights.sort_by_cached_key(Atom::to_canonical_string);
    (counts, weights)
}

/// The beams, the final states that are requested together, the number of graphs without and with
/// the mirror images, and the sum of the weights of the graphs, which the images do not change.
type MirrorCase = (&'static str, Vec<&'static [&'static str]>, [usize; 2], i64);

/// Compare the counts of cross sections with one beam. The graphs may have open spinor lines,
/// because no numerator is built.
fn assert_mirror_cases(model: &Arc<Model>, restrict: &Restrict, cases: Vec<MirrorCase>) {
    let run = Run::default().threads(1);
    let mut wrong = Vec::new();
    for (beam, finals, graphs, weight) in cases {
        let request = Process::new([beam], finals[0].iter().copied())
            .with_final_state_alternatives(finals.iter().map(|state| state.iter().copied()))
            .unwrap()
            .cross_section(Loops::forward(1..=1))
            .with_topology(topology())
            .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0))
            .with_restrict(restrict.clone());
        for (request, graphs) in [request.clone(), mirrored(&request)].iter().zip(graphs) {
            let counted = (request.count(Arc::clone(model), &run))
                .map(|counts| (counts.diagrams, counts.physical_weight.to_string()));
            let generated = (request.generate(Arc::clone(model), &run)).map(|set| set.len());
            let right = (counted.as_ref())
                .is_ok_and(|found| *found == (graphs.into(), weight.to_string()))
                && generated.as_ref().is_ok_and(|found| *found == graphs);
            if !right {
                let mirror = request.cuts().symmetrize_left_right;
                wrong.push(format!(
                    "{beam} > {finals:?}, mirror {mirror}: {counted:?} and {generated:?} graphs \
                     instead of {graphs} with the weight {weight}"
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

const VECTOR: &str = "Gamma(3,1,2)";
const SCALAR: &str = "Identity(1,2)";

/// Two charged leptons with three interactions of one line of each: the exchange of a vector and of
/// a scalar, and of a scalar that turns one lepton into the other.
fn exchange_model() -> Arc<Model> {
    model(
        1,
        &[
            rule(&["e+", "e-", "u"], &[], [(VECTOR, "y")]),
            rule(&["m+", "m-", "u~"], &[], [(VECTOR, "y")]),
            rule(&["e+", "e-", "s"], &[], [(SCALAR, "z")]),
            rule(&["m+", "m-", "s~"], &[], [(SCALAR, "z")]),
            rule(&["e+", "m-", "r"], &[], [(SCALAR, "x")]),
            rule(&["m+", "e-", "r~"], &[], [(SCALAR, "x")]),
        ],
    )
}

/// The same interactions as one contact, with (ē m)(m̄ e) = -(ē e)(m̄ m) for the order of the
/// fields. Its coefficient is stated for ē e m̄ m, for m̄ e ē m, and with other positions of the
/// legs.
fn contact_models() -> [Arc<Model>; 3] {
    let direct = "Identity(1,2)*Identity(3,4)";
    let crossed = "Identity(1,4)*Identity(3,2)";
    let vector = "Gamma(-1,1,2)*Gamma(-1,3,4)";
    [
        rule(
            &["e+", "e-", "m+", "m-"],
            &[0, 1, 2, 3],
            [
                (vector, "-1𝑖*y*y"),
                (direct, "1𝑖*z*z"),
                (crossed, "-1𝑖*x*x"),
            ],
        ),
        rule(
            &["e+", "e-", "m+", "m-"],
            &[2, 1, 0, 3],
            [(vector, "1𝑖*y*y"), (direct, "-1𝑖*z*z"), (crossed, "1𝑖*x*x")],
        ),
        rule(
            &["m-", "e+", "m+", "e-"],
            &[1, 3, 2, 0],
            [
                ("Gamma(-1,2,4)*Gamma(-1,3,1)", "-1𝑖*y*y"),
                ("Identity(2,4)*Identity(3,1)", "1𝑖*z*z"),
                ("Identity(2,1)*Identity(3,4)", "-1𝑖*x*x"),
            ],
        ),
    ]
    .map(|contact| model(2, &[contact]))
}

#[test]
fn a_contact_is_the_exchange_of_a_field_with_a_constant_propagator() {
    let exchange = exchange_model();
    let models = contact_models();
    // The number of graphs with contacts, counted by hand, and the number of their contacts, each
    // of which is three exchanges.
    let requests = [
        (
            amplitude(&["e-", "m-"], &["e-", "m-"], 0),
            closed(&[[0, 2], [1, 3]], 3),
            (1, 1),
        ),
        (
            amplitude(&["m-", "e-"], &["e-", "m-"], 0),
            closed(&[[1, 2], [0, 3]], 3),
            (1, 1),
        ),
        (
            amplitude(&["e-", "e+"], &["m-", "m+"], 0),
            closed(&[[0, 1], [3, 2]], 3),
            (1, 1),
        ),
        // The line of m is closed at the vertex, or the line runs through the vertex twice.
        (amplitude(&["e-"], &["e-"], 1), closed(&[[0, 1]], 3), (1, 1)),
        // Two boxes, and a line closed at one of the vertices before or after the other vertex.
        (
            amplitude(&["e-", "m-"], &["e-", "m-"], 1),
            closed(&[[0, 2], [1, 3]], 3),
            (6, 2),
        ),
        (
            amplitude(&["e-", "e-"], &["e-", "e-"], 1),
            closed(&[[0, 2], [1, 3]], 3),
            (2, 2),
        ),
        (
            cross_section(&["e-", "e+"], &["m-", "m+"]),
            closed(&[[0, 2], [3, 1]], 3),
            (1, 2),
        ),
        (
            cross_section(&["e-", "m-"], &["e-", "m-"]),
            closed(&[[0, 2], [1, 3]], 3),
            (1, 2),
        ),
    ];
    for (request, projector, (graphs, contacts)) in &requests {
        let expected = values(&exchange, request, projector);
        assert_eq!(expected.len(), graphs * 3_usize.pow(*contacts));
        let expected = sum(expected);
        for model in &models {
            let found = values(model, request, projector);
            assert_eq!(found.len(), *graphs, "{request:?}");
            assert_eq!(sum(found), expected, "{request:?}");
            assert_counts(model, request);
        }
    }
}

#[test]
fn a_graph_with_contacts_keeps_its_value_in_dot() {
    let request = amplitude(&["e-", "m-"], &["e-", "m-"], 1);
    for model in contact_models() {
        for diagram in build(&model, &request, &closed(&[[0, 2], [1, 3]], 3)) {
            let expected = value(&diagram);
            assert!(!expected.is_zero());
            let short = (diagram.explicit_factors())
                .and_then(|factors| Ok(diagram.to_compact_dot_graph(&factors)?.debug_dot()))
                .unwrap();
            for dot in [diagram.to_dot().unwrap(), short] {
                let read = DotDiagram::from_dot(Arc::clone(&model), &dot)
                    .unwrap()
                    .apply_feynman_rules()
                    .unwrap();
                assert_eq!(value(&read), expected, "{dot}");
            }
        }
    }
}

/// Two equal beams with the final state h s~, by the exchange of a field: one beam meets it at a
/// contact, the other sends it from a rule with one line. A graph is `direct` if a beam meets the
/// same kind of rule on both sides of the cut. The other graphs have the opposite sign.
#[test]
fn the_sign_of_a_graph_is_the_same_in_every_frame() {
    let one = |particles| rule(particles, &[0, 1], [("1", "x")]);
    let ghosts = model(
        2,
        &[
            one(&["w", "c", "h"]),
            one(&["c~", "w", "s"]),
            one(&["w~", "c~", "h"]),
            one(&["w~", "c", "s~"]),
            one(&["w", "d", "h"]),
            one(&["d~", "w", "s"]),
            one(&["w~", "d~", "h"]),
            one(&["w~", "d", "s~"]),
        ],
    );
    let spinor = |particles, structure| rule(particles, &[0, 1], [(structure, "x")]);
    let leptons = model(
        2,
        &[
            spinor(&["e-", "m-", "h"], "C(1,2)"),
            spinor(&["m+", "e-", "s"], SCALAR),
            spinor(&["e+", "m+", "h"], "C(1,2)"),
            spinor(&["e+", "m-", "s~"], SCALAR),
        ],
    );
    let part = |request: &Request, direct: bool| {
        request.clone().select(move |view| {
            // The contacts have an even place in the lists of rules.
            let contact = |leg: usize| {
                let is_leg = |label: &ExternalLabel| match label {
                    ExternalLabel::Exact { index, .. } => *index == leg,
                    _ => false,
                };
                let vertex = (0..view.n_vertices())
                    .find(|&vertex| view.legs(vertex).any(|(label, _)| is_leg(label)));
                view.rules(vertex.unwrap()).unwrap()[0] % 2 == 0
            };
            (contact(0) == contact(2)) == direct
        })
    };
    let of_ghosts = cross_section(&["w", "w"], &["h", "s~"]);
    let of_leptons = cross_section(&["e-", "e-"], &["h", "s~"]);
    let exchanged_beams = |request: &Request| request.clone().with_symmetrize(Symmetrize::INITIAL);
    // The number of direct graphs, and how many graphs without symmetrization each of them is.
    // The mirror image of a beam of ghosts is another beam, so there is no image.
    for (model, request, graphs) in [
        (&ghosts, of_ghosts.clone(), Some((8, 1))),
        (&ghosts, exchanged_beams(&of_ghosts), Some((4, 2))),
        (&ghosts, mirrored(&of_ghosts), Some((8, 1))),
        (
            &ghosts,
            mirrored(&exchanged_beams(&of_ghosts)),
            Some((4, 2)),
        ),
        (&leptons, of_leptons.clone(), Some((2, 1))),
        (&leptons, exchanged_beams(&of_leptons), Some((1, 2))),
        (&leptons, mirrored(&of_leptons), None),
        (&leptons, mirrored(&exchanged_beams(&of_leptons)), None),
    ] {
        let (_, all) = assert_counts(model, &request);
        // A hook without an effect lets each graph of an orbit of beams be prepared.
        let (_, hooked) = assert_counts(model, &request.clone().select(|_| true));
        assert_eq!(hooked, all, "{request:?}");
        let [(_, direct), (_, other)] =
            [true, false].map(|direct| assert_counts(model, &part(&request, direct)));
        if let Some((graphs, copies)) = graphs {
            assert_eq!(direct, vec![Atom::num(-copies); graphs], "{request:?}");
            assert_eq!(other, vec![Atom::num(copies); graphs], "{request:?}");
        }
        let mut parts = [direct, other].concat();
        parts.sort_by_cached_key(Atom::to_canonical_string);
        assert_eq!(parts, all, "{request:?}");
    }
    // The lines of c and d have equal propagators, so the four graphs of each part are a group.
    let run = Run::default().threads(1);
    let request = exchanged_beams(&of_ghosts);
    for request in [request.clone(), request.select(|_| true)] {
        let grouped = (request.generate(Arc::clone(&ghosts), &run).unwrap())
            .build(&NumeratorOptions::default(), &run)
            .unwrap()
            .group(&Grouping::UpToSign(GraphGroupingOptions::default()), &run)
            .unwrap();
        let mut weights = (grouped.groups().iter())
            .map(|group| {
                (group.members.iter()).fold(Atom::Zero, |sum, member| {
                    sum + &member.ratio * evaluate_overall_factor(member.overall_factor.as_view())
                })
            })
            .map(|weight| weight.expand())
            .collect::<Vec<_>>();
        weights.sort_by_cached_key(Atom::to_canonical_string);
        let mut expected = vec![Atom::num(-8), Atom::num(8)];
        expected.sort_by_cached_key(Atom::to_canonical_string);
        assert_eq!(weights, expected, "{request:?}");
    }
}

/// CP keeps the ghost number. So a beam of w would enter the mirror image as w̄, which is another
/// process, and every graph stays in its own frame. The beams w and w̄ would change their places.
#[test]
fn a_beam_of_ghosts_has_no_mirror_image() {
    let one = |particles| rule(particles, &[0, 1], [("1", "x")]);
    let contacts = model(2, &[one(&["w", "d", "h"]), one(&["w~", "d~", "h"])]);
    let pair = model(2, &[one(&["w~", "w", "h"])]);
    // Both final states are requested, so the image would pass the selection of the cuts.
    let both = || vec![vec!["d", "h"], vec!["d~", "h"]];
    let scalar = || vec![vec!["h"]];
    // w d w̄ d̄ → d d̄ w̄ w, the line of d and then the beam, takes 4 exchanges, and
    // w d w̄ d̄ → w̄ w d̄ d, the two beams, takes 3. The lines of the beams w and w̄ at two pair
    // vertices close through both beams, and w̄ w w̄ w → w̄ w w w̄ takes one.
    for (model, beams, final_states, loops, weight) in [
        (&contacts, vec!["w"], both(), 1, 1),
        (&contacts, vec!["w~"], both(), 1, 1),
        (&contacts, vec!["w", "d"], scalar(), 0, -1),
        (&contacts, vec!["w~", "d~"], scalar(), 0, -1),
        (&pair, vec!["w", "w~"], scalar(), 0, -1),
        (&pair, vec!["w~", "w"], scalar(), 0, -1),
    ] {
        let request = Process::new(beams.clone(), final_states[0].clone())
            .with_final_state_alternatives(final_states)
            .unwrap()
            .cross_section(Loops::forward(loops..=loops))
            .with_topology(topology())
            .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0));
        for request in [request.clone(), mirrored(&request)] {
            let (_, weights) = assert_counts(model, &request);
            assert_eq!(weights, [Atom::num(weight)], "{request:?}");
            for diagram in build(model, &request, &Atom::num(1)) {
                let entering = (diagram.edges())
                    .filter(|(_, _, data)| data.external.is_some())
                    .map(|(_, _, data)| &model.particle_by_id(data.particle).unwrap().name)
                    .collect::<Vec<_>>();
                assert_eq!(entering, beams, "{request:?}");
            }
        }
    }
}

/// A ghost in the cut is in general also another particle in the mirror image. So the image of a
/// graph for one final state may be the graph for another one. It is used only if that one is
/// requested, too, and if the model has the rules of the image.
#[test]
fn ghosts_in_the_cut_have_a_mirror_image_only_in_the_same_request() {
    let one = |particles| rule(particles, &[0, 1], [("1", "x")]);
    let scalar = model(2, &[one(&["w", "d", "h"]), one(&["w~", "d~", "h"])]);
    // Couplings with an order of their own.
    let with_first = |model: Arc<Model>, couplings: &[usize]| {
        let mut definition: serde_json::Value =
            serde_json::from_str(&model.to_json().unwrap()).unwrap();
        let orders = definition["orders"].as_array_mut().unwrap();
        orders.push(json!({"name": "FIRST", "expansion_order": 99, "hierarchy": 1}));
        for &coupling in couplings {
            definition["couplings"][coupling]["orders"] = json!([["FIRST", 1]]);
        }
        Arc::new(Model::from_json(&definition.to_string()).unwrap())
    };
    // The mirror image would need a rule of r̄, w and d, which the model does not have.
    let behind = |particles| rule(particles, &[1, 2], [("1", "x")]);
    let charged = model(
        2,
        &[
            behind(&["r", "w", "d"]),
            behind(&["r~", "w~", "d~"]),
            rule(&["r", "r~", "h"], &[], [("1", "x")]),
            one(&["w~", "w", "h"]),
        ],
    );
    let charged = with_first(charged, &[0, 1]);
    let line = "Identity(1,3)";
    let four = |particles| rule(particles, &[0, 1, 2, 3], [(line, "x")]);
    let electrons = model(
        2,
        &[
            four(&["e+", "c~", "e-", "d"]),
            four(&["e+", "d~", "e-", "c"]),
        ],
    );
    // Of the ghosts, only w and d may be unresolved here: the other rule has another order.
    let unequal = with_first(scalar.clone(), &[0]);
    // The graph of each final state is the image of the graph of the other one. No ghost can be
    // unresolved: the order is zero, or the request excludes the only ghost of the rule with it.
    let both = Process::new(["h"], ["w", "d"])
        .with_final_state_alternatives([["w", "d"], ["w~", "d~"]])
        .unwrap()
        .cross_section(Loops::forward(1..=1))
        .with_topology(topology())
        .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0));
    let first = |order| Orders::new().perturbative("FIRST", order);
    let zero = both.clone().with_orders(first(0));
    let excluded = both
        .with_orders(first(1))
        .with_restrict(Restrict::new().exclude_particles(["c"]));
    let extra = model(
        2,
        &[
            one(&["c", "e-", "h"]),
            one(&["w", "d", "h"]),
            one(&["w~", "d~", "h"]),
        ],
    );
    let extra = with_first(extra, &[0]);
    let unresolved = |beam: &'static str, order: &str| {
        cross_section(&[beam], &[]).with_orders(Orders::new().perturbative(order, 2))
    };
    // The ghosts are only in a loop: around h on one of the two sides, or in the line of r.
    let loops = (Process::new(["r"], ["r", "h"]).cross_section(Loops::forward(2..=2)))
        .with_orders(Orders::new().exact("FIRST", 2))
        .with_topology(TopologyRules::amputated())
        .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0));
    // w d w̄ d̄ → w w̄ d d̄ takes one exchange. The fields of the electrons and the ghosts take an
    // even number of them, and the spin sum of the beam e+ gives -1.
    let one = &[-1][..];
    for (model, request, without_images, with_images) in [
        (&scalar, cross_section(&["h"], &["w", "d"]), one, one),
        (&scalar, cross_section(&["h"], &["w~", "d~"]), one, one),
        (&charged, cross_section(&["r"], &["w~", "d~"]), one, one),
        (
            &electrons,
            cross_section(&["e-", "e+"], &["c", "d~"]),
            one,
            one,
        ),
        (
            &electrons,
            cross_section(&["e-", "e+"], &["c~", "d"]),
            one,
            one,
        ),
        // Both final states are admitted, and each is the image of the other one.
        (&scalar, unresolved("h", "NP"), &[-1, -1], &[-2]),
        (&unequal, unresolved("h", "FIRST"), one, one),
        (&unequal, zero, &[-1, -1], &[-2]),
        (&extra, excluded, &[-1, -1], &[-2]),
        // The request admits the images, but the model does not have their rules.
        (&charged, unresolved("r", "FIRST"), one, one),
        (&charged, loops, &[-1; 3], &[-1; 3]),
    ] {
        for (request, expected) in [
            (request.clone(), without_images),
            (mirrored(&request), with_images),
        ] {
            let (_, weights) = assert_counts(model, &request);
            let mut expected = expected
                .iter()
                .map(|&weight| Atom::num(weight))
                .collect::<Vec<_>>();
            expected.sort_by_cached_key(Atom::to_canonical_string);
            assert_eq!(weights, expected, "{request:?}");
        }
    }
}

/// In the mirror image e- becomes e+ at each vertex and w stays, so a contact of w and e- becomes
/// a pair vertex of w and e+. On the cut e- is again e-, but w is w̄.
fn ghosts_and_leptons(rules: &[&'static [&'static str]]) -> Arc<Model> {
    let rules = rules
        .iter()
        .map(|particles| rule(particles, &[0, 1], [("1", "x")]));
    model(2, &rules.collect::<Vec<_>>())
}

/// The final states of `h` in the order of the bits of a set of them. The image of a graph for one
/// of them belongs to its neighbour, the first with the second and the third with the fourth.
const GHOST_AND_LEPTON: [&[&str]; 4] = [&["w", "e-"], &["w~", "e-"], &["w", "e+"], &["w~", "e+"]];

#[test]
fn a_mirror_image_is_used_only_if_the_request_admits_it() {
    let all = Restrict::new();
    let model = ghosts_and_leptons(&[
        &["w", "e-", "h"],
        &["w~", "e+", "h"],
        &["w", "e+", "h"],
        &["w~", "e-", "h"],
    ]);
    // Each final state has one graph. With contacts w e- w̄ e+ → w w̄ e- e+ takes one exchange, and
    // with pair vertices one line is closed.
    let sets = (1..16_usize).map(|set| {
        let finals = (0..4).filter(|state| set >> state & 1 == 1);
        let finals = finals
            .map(|state| GHOST_AND_LEPTON[state])
            .collect::<Vec<_>>();
        let graphs = finals.len();
        let closed = [0b0011, 0b1100, 0b1111].contains(&set);
        let images = if closed { graphs / 2 } else { graphs };
        (
            "h",
            finals,
            [graphs, images],
            -i64::try_from(graphs).unwrap(),
        )
    });
    assert_mirror_cases(&model, &all, sets.collect());
    // A beam closes the line.
    let [electron, positron, ghost, antighost]: [&[&str]; 4] =
        [&["e-", "h"], &["e+", "h"], &["w", "h"], &["w~", "h"]];
    assert_mirror_cases(
        &model,
        &all,
        vec![
            ("w", vec![electron], [1, 1], 1),
            ("w", vec![positron], [1, 1], 1),
            ("w~", vec![electron], [1, 1], 1),
            ("w~", vec![positron], [1, 1], 1),
            ("w", vec![electron, positron], [2, 2], 2),
            ("e-", vec![ghost], [1, 1], 1),
            ("e-", vec![antighost], [1, 1], 1),
            ("e-", vec![ghost, antighost], [2, 1], 2),
        ],
    );
    // Only pair vertices, also in the image.
    let ghosts: [&[&str]; 2] = [&["w", "d~"], &["w~", "d"]];
    assert_mirror_cases(
        &ghosts_and_leptons(&[&["w~", "d", "h"], &["d~", "w", "h"]]),
        &all,
        vec![
            ("h", vec![ghosts[0]], [1, 1], -1),
            ("h", vec![ghosts[1]], [1, 1], -1),
            ("h", ghosts.to_vec(), [2, 1], -2),
        ],
    );
}

#[test]
fn a_mirror_image_with_a_missing_or_excluded_rule_is_not_used() {
    let contacts: [&[&str]; 2] = [&["w", "e-", "h"], &["w~", "e+", "h"]];
    let pairs: [&[&str]; 2] = [&["w", "e+", "h"], &["w~", "e-", "h"]];
    let both = ghosts_and_leptons(&[contacts, pairs].concat());
    let without = |rules: [&[&str]; 2]| {
        Restrict::new().exclude_vertices(rules.map(|particles| particles.concat()))
    };
    let [first, second, third, fourth] = GHOST_AND_LEPTON;
    // The two final states with a graph, and the two that would need the other rules.
    for (rules, others, own, other) in [
        (contacts, pairs, [first, fourth], [second, third]),
        (pairs, contacts, [third, second], [fourth, first]),
    ] {
        for (model, restrict) in [
            (&ghosts_and_leptons(&rules), Restrict::new()),
            (&both, without(others)),
        ] {
            assert_mirror_cases(
                model,
                &restrict,
                vec![
                    ("h", vec![own[0]], [1, 1], -1),
                    ("h", vec![own[1]], [1, 1], -1),
                    ("h", vec![other[0]], [0, 0], 0),
                    ("h", vec![other[1]], [0, 0], 0),
                    ("h", own.to_vec(), [2, 2], -2),
                    ("h", vec![own[0], other[0]], [1, 1], -1),
                    ("h", GHOST_AND_LEPTON.to_vec(), [2, 2], -2),
                ],
            );
        }
    }
    // Of two rules with the same legs neither is the one of the image.
    let twice: [&[&str]; 2] = [contacts[0], &["e-", "w", "h"]];
    let ambiguous = ghosts_and_leptons(&[&twice[..], &contacts[1..], &pairs].concat());
    let finals = [["w", "e+"], ["w~", "e+"]];
    let request = Process::new(["h"], finals[0]).with_final_state_alternatives(finals);
    let request = (request.unwrap().cross_section(Loops::forward(1..=1))).with_topology(topology());
    let error = (mirrored(&request).count(ambiguous, &Run::default().threads(1))).unwrap_err();
    assert!(
        matches!(
            &error,
            GenerationError::InvalidCpInteractionRule { candidates, .. }
                if *candidates == twice.map(|particles| particles.concat())
        ),
        "{error:?}"
    );
}

/// The value of a graph of e- e- → h H and back at a point that neither the exchange of the beams
/// nor the mirror image changes: both beams have the same product with the momentum of `h`, and
/// with that of `H`.
fn symmetric_value(diagram: &FeynmanDiagram) -> Atom {
    const BEAMS: [[i64; 4]; 2] = [[5, 1, 2, 0], [5, -1, -2, 0]];
    let model = diagram.model();
    let scalar = |particle| match model.particle_by_id(particle).unwrap().pdg_code {
        25 => Some([7_i64, 0, 0, -1]),
        35 => Some([3, 0, 0, 1]),
        _ => None,
    };
    // Every vertex has one beam, which enters or leaves there, and one scalar. The edge of a beam
    // goes from the vertex where it leaves to the one where it enters.
    let mut beams = BTreeMap::new();
    let mut scalars = BTreeMap::new();
    for (_, ends, data) in diagram.edges() {
        for (vertex, enters) in [(ends.source, false), (ends.target, true)] {
            let vertex = vertex.unwrap();
            if let Some(leg) = &data.external {
                beams.insert(vertex, (BEAMS[leg.index], enters));
            } else if let Some(momentum) = scalar(data.particle) {
                scalars.insert(vertex, momentum);
            }
        }
    }
    // The momenta along the edges. The scalars go from the vertices where the beams enter to those
    // where they leave.
    let momenta = (diagram.edges())
        .map(|(edge, ends, data)| {
            if let Some(leg) = &data.external {
                return (edge.0, BEAMS[leg.index]);
            }
            let source = ends.source.unwrap();
            let (beam, enters) = beams[&source];
            let along = std::array::from_fn(|component| {
                let forward = match scalar(data.particle) {
                    Some(momentum) => momentum[component],
                    None => beam[component] - scalars[&source][component],
                };
                if enters { forward } else { -forward }
            });
            (edge.0, along)
        })
        .collect::<BTreeMap<usize, [i64; 4]>>();
    let value = diagram.numerator().unwrap().expression()
        * diagram.numerator_prefactor().expression()
        * spin_sums(diagram)
        * evaluate_overall_factor(diagram.overall_factor().as_view());
    let labels = momenta.keys().copied().collect();
    reduce(value, &labels, &|left, right| {
        Atom::num(minkowski_product(momenta[&left], momenta[&right]))
    })
}

/// A rule and its conjugate may list two legs of one kind in different orders. Then a graph and
/// its mirror image have different signs, and a member of a group must have the factor of the one
/// whose numerator is compared.
///
/// Both beams are e-, and each side of a graph has one of the leptons n, m and t. The rules of t
/// have a momentum, and n is a copy of t. If the beams and the two sides may be exchanged, a graph
/// is generated with the lepton of the first rules on one fixed side. The rules of n stand before
/// those of m, and those of t after them. So the graphs of n, m and of m, t have the momentum on
/// different sides, and they agree only if one of them is exchanged. Its sign changes, because
/// only the rules of m list the two antiparticles in the order of the two particles.
#[test]
fn a_member_of_a_group_has_the_factor_of_the_frame_that_is_compared() {
    let line = |particles, structure| rule(particles, &[0, 1], [(structure, "x")]);
    let head_on = "C(1,2)";
    let model = model(
        2,
        &[
            line(&["e-", "n-", "h"], head_on),
            line(&["n+", "e-", "H"], "Identity(1,2)*P(-1,2)*P(-1,3)"),
            line(&["n+", "e+", "h"], head_on),
            line(&["e+", "n-", "H"], "Identity(1,2)*P(-1,1)*P(-1,3)"),
            line(&["e-", "m-", "h"], head_on),
            line(&["m+", "e-", "H"], SCALAR),
            line(&["e+", "m+", "h"], head_on),
            line(&["e+", "m-", "H"], SCALAR),
            line(&["e-", "t-", "h"], head_on),
            line(&["t+", "e-", "H"], "Identity(1,2)*P(-1,2)*P(-1,3)"),
            line(&["t+", "e+", "h"], head_on),
            line(&["e+", "t-", "H"], "Identity(1,2)*P(-1,1)*P(-1,3)"),
        ],
    );
    let run = Run::default().threads(1);
    let options = NumeratorOptions::default();
    let total = |diagrams: &[FeynmanDiagram]| sum(values_of(diagrams, symmetric_value));
    let request = cross_section(&["e-", "e-"], &["h", "H"]);
    let graphs = build_with(&model, &request, &options);
    // Three leptons on either side, and two ways to attach the beams on either side.
    assert_eq!(graphs.len(), 36);
    let expected = total(&graphs);
    let exchanged_beams = (request.clone()).with_symmetrize(Symmetrize::INITIAL);
    // The number of members that are compared in a frame with another sign.
    for (request, members) in [
        (request.clone(), 0),
        (exchanged_beams.clone(), 0),
        (mirrored(&request), 0),
        (mirrored(&exchanged_beams), 1),
    ] {
        for grouping in [Grouping::Identical, Grouping::UpToSign] {
            let grouping = grouping(GraphGroupingOptions::default());
            let built = (request.generate(Arc::clone(&model), &run).unwrap())
                .build(&options, &run)
                .unwrap();
            let own = (built.diagrams().iter())
                .map(|diagram| evaluate_overall_factor(diagram.overall_factor().as_view()))
                .collect::<Vec<_>>();
            let grouped = built.group(&grouping, &run).unwrap();
            assert_eq!(total(grouped.diagrams()), expected, "{request:?}");
            let mut other_sign = 0;
            for member in grouped.groups().iter().flat_map(|group| &group.members) {
                let compared = evaluate_overall_factor(member.overall_factor.as_view());
                if compared != own[member.source_diagram] {
                    assert_eq!(compared, -&own[member.source_diagram]);
                    other_sign += 1;
                }
            }
            assert_eq!(other_sign, members, "{request:?}");
        }
    }
}

#[test]
fn exchanged_beams_change_the_weight_of_an_odd_contact() {
    let contact = rule(&["w", "c", "d", "h"], &[0, 1, 2], [("1", "x")]);
    let model = model(2, &[contact]);
    for (initial, weight) in [(["w", "c"], "1"), (["c", "w"], "-1")] {
        let request =
            amplitude(&initial, &["d~", "h"], 0).with_orders(Orders::new().exact("NP", 1));
        // Without a hook, the counter reads the sign from the assignment.
        for request in [request.clone(), request.select(|_| true)] {
            let (counts, weights) = assert_counts(&model, &request);
            assert_eq!(weights.len(), 1);
            assert_eq!(counts.physical_weight.to_string(), weight);
        }
    }
}

#[test]
fn a_cross_section_of_a_contact_is_the_positive_trace() {
    // -i G (ē γ^μ e)(m̄ γ_μ m) for massless fermions: the sum over all spins of |M|² is
    // G² tr(p̸₁ γ^μ p̸₂ γ^ν) tr(k̸₁ γ_μ k̸₂ γ_ν) = 32 G² ((p₁k₁)(p₂k₂) + (p₁k₂)(p₂k₁)).
    let model = model(
        2,
        &[rule(
            &["e+", "e-", "m+", "m-"],
            &[0, 1, 2, 3],
            [("Gamma(-1,1,2)*Gamma(-1,3,4)", "-1𝑖*G")],
        )],
    );
    // p₁p₂ = k₁k₂ = 5, p₁k₁ = p₂k₂ = 2 and p₁k₂ = p₂k₁ = 3.
    let gram = |left: usize, right: usize| {
        Atom::num(match (left.min(right), left.max(right)) {
            (1, 2) | (3, 4) => 5,
            (1, 3) | (2, 4) => 2,
            (1, 4) | (2, 3) => 3,
            _ => 0,
        })
    };
    let run = Run::default().threads(1);
    for beams in [["e-", "e+"], ["e+", "e-"]] {
        let request = cross_section(&beams, &["m-", "m+"]);
        let built = (request.generate(Arc::clone(&model), &run).unwrap())
            .build(&NumeratorOptions::default(), &run)
            .unwrap();
        let [diagram] = built.diagrams() else {
            panic!("one graph with two contacts");
        };
        let entered = (diagram.edges())
            .find(|(_, _, data)| data.external.is_some())
            .and_then(|(_, endpoints, _)| endpoints.target);
        let index = || Atom::var(symbol!("contacts::index_"));
        let mut value = diagram.numerator().unwrap().expression()
            * diagram.numerator_prefactor().expression()
            * evaluate_overall_factor(diagram.overall_factor().as_view());
        let mut momenta = Vec::new();
        for (edge, endpoints, data) in diagram.edges() {
            let particle = model.particle_by_id(data.particle).unwrap();
            let (label, sign) = if let Some(leg) = &data.external {
                (1 + leg.index % 2, 1)
            } else {
                // m- and m+ leave the vertex of the beams with the momenta k₁ and k₂.
                let leaves = endpoints.source == entered;
                let is_particle = leaves == (particle.pdg_code > 0);
                (if is_particle { 3 } else { 4 }, if leaves { 1 } else { -1 })
            };
            momenta.push((edge.0, label, sign));
        }
        value *= spin_sums(diagram);
        for (edge, label, sign) in momenta {
            value = (value.replace(momentum(edge, index()).to_pattern()))
                .with((momentum(EXTERNAL + label, index()) * Atom::num(sign)).to_pattern());
        }
        let labels = (1..=4).map(|label| EXTERNAL + label).collect();
        let value = reduce(value, &labels, &|left, right| {
            gram(left - EXTERNAL, right - EXTERNAL)
        });
        let mass = Atom::var(symbol!("UFO::M"));
        let value = (value.replace(mass.to_pattern())).with(Atom::Zero.to_pattern());
        let expected = Atom::num(32 * (2 * 2 + 3 * 3)) * Atom::var(symbol!("UFO::G")).pow(2);
        assert_eq!(model.expand_couplings(&value).expand(), expected);
    }
}

#[test]
fn an_odd_contact_is_that_of_a_commuting_field_up_to_the_order_of_the_legs() {
    let pairs = || {
        [
            rule(&["e+", "e-", "h"], &[0, 1], [(SCALAR, "z")]),
            rule(&["e+", "e-", "v"], &[0, 1], [(VECTOR, "y")]),
        ]
    };
    let odd = |field| rule(field, &[0, 1, 2], [("Identity(2,3)", "x")]);
    let [h, v] = pairs();
    let commuting = model(1, &[odd(&["s", "e+", "e-", "h"]), h, v]);
    let [h, v] = pairs();
    let anticommuting = model(2, &[odd(&["w", "e+", "e-", "h"]), h, v]);
    // The coefficient belongs to w ē e, so w moves to the left through the legs before it.
    for (initial, finals, loops, before, pairs) in [
        (&["w"][..], &["h"][..], 1, 0, &[][..]),
        (&["w", "h"], &["h", "h"], 1, 0, &[]),
        (&["w", "e-"], &["e-", "h"], 0, 0, &[[1, 2]]),
        (&["e-", "w"], &["e-", "h"], 0, 1, &[[0, 2]]),
        (&["e-"], &["w~", "e-", "h"], 0, 1, &[[0, 2]]),
        (&["e-"], &["e-", "w~", "h"], 0, 2, &[[0, 1]]),
        (&["e-", "w"], &["e-", "h", "h"], 0, 1, &[[0, 2]]),
        (&["e+", "w"], &["e+", "h", "h"], 0, 1, &[[2, 0]]),
        (&["e-", "w"], &["e-", "h"], 1, 1, &[[0, 2]]),
        (
            &["e-", "e-", "w"],
            &["e-", "e-", "h"],
            0,
            2,
            &[[0, 3], [1, 4]],
        ),
        (
            &["e-", "w", "e-"],
            &["e-", "e-", "h"],
            0,
            1,
            &[[0, 3], [2, 4]],
        ),
    ] {
        let request = amplitude(initial, finals, loops);
        let projector = closed(pairs, 3);
        let names = |names: &[&'static str]| {
            (names.iter().copied())
                .map(|name| match name {
                    "w" => "s",
                    "w~" => "s~",
                    name => name,
                })
                .collect::<Vec<_>>()
        };
        let request_commuting = amplitude(&names(initial), &names(finals), loops);
        let sign = Atom::num(if before % 2 == 0 { 1 } else { -1 });
        let expected = values(&commuting, &request_commuting, &projector);
        let found = values(&anticommuting, &request, &(projector * sign));
        assert_eq!(found, expected, "{initial:?} {finals:?}");
        assert_counts(&anticommuting, &request);
    }
}

#[test]
fn a_ghost_and_its_antighost_may_exchange_their_names() {
    let pairs = model(
        1,
        &[
            rule(&["c~", "d", "h"], &[], [("1", "x")]),
            rule(&["d~", "c", "h"], &[], [("1", "y")]),
            rule(&["d~", "d", "h"], &[], [("1", "z")]),
        ],
    );
    // b = d~, so a pair rule has two particles, or two antiparticles, or b b~ in this order.
    let renamed = model(
        2,
        &[
            rule(&["c~", "b~", "h"], &[0, 1], [("1", "x")]),
            rule(&["b", "c", "h"], &[0, 1], [("1", "y")]),
            rule(&["b", "b~", "h"], &[0, 1], [("1", "z")]),
        ],
    );
    let one = Atom::num(1);
    for (initial, finals, loops) in [
        (&["h"][..], &["h"][..], 1),
        (&["h"], &["h"], 2),
        (&["h"], &["h", "h"], 1),
        (&["c"], &["c"], 1),
        (&["c", "h"], &["c", "h"], 0),
        (&["d", "h"], &["d", "h"], 0),
        (&["c", "d"], &["c", "d"], 0),
        (&["d", "c"], &["c", "d"], 1),
        (&["d", "d"], &["d", "d"], 1),
        (&["c", "d~"], &["c", "d~"], 0),
    ] {
        let names = |names: &[&'static str]| {
            (names.iter().copied())
                .map(|name| match name {
                    "d" => "b~",
                    "d~" => "b",
                    name => name,
                })
                .collect::<Vec<_>>()
        };
        let expected = values(&pairs, &amplitude(initial, finals, loops), &one);
        let request = amplitude(&names(initial), &names(finals), loops);
        assert_eq!(
            values(&renamed, &request, &one),
            expected,
            "{initial:?} {finals:?}"
        );
        assert_counts(&renamed, &request);
    }
    let expected = values(&pairs, &cross_section(&["c", "d"], &["c", "d"]), &one);
    // The two ends of a beam stand for its propagator, and that of b has the other sign.
    let request = cross_section(&["c", "b~"], &["c", "b~"]);
    assert_eq!(values(&renamed, &request, &Atom::num(-1)), expected);
}

/// The model of e and t, and two models of e and m with the same interactions:
/// t = C m̄ᵀ and t̄ = mᵀ C, so mᵀ C e = t̄ e, ē C m̄ᵀ = ē t, and m̄ γ m = -t̄ γ t.
fn charge_conjugation_models() -> [Arc<Model>; 3] {
    let pairs = model(
        1,
        &[
            rule(&["t+", "e-", "s~"], &[], [(SCALAR, "z")]),
            rule(&["e+", "t-", "s"], &[], [(SCALAR, "z")]),
            rule(&["t+", "t-", "v"], &[], [(VECTOR, "-y")]),
        ],
    );
    let vector = || rule(&["m+", "m-", "v"], &[0, 1], [(VECTOR, "y")]);
    // The lines of e and m meet head on, first in rules with two particles or two
    // antiparticles, then in one rule with two of each.
    let head_on = model(
        2,
        &[
            rule(&["m-", "e-", "s~"], &[0, 1], [("C(1,2)", "z")]),
            rule(&["e+", "m+", "s"], &[0, 1], [("C(1,2)", "z")]),
            vector(),
        ],
    );
    let balanced = model(
        2,
        &[
            rule(
                &["m-", "e-", "e+", "m+"],
                &[0, 1, 2, 3],
                [("C(1,2)*C(3,4)", "1𝑖*z*z")],
            ),
            vector(),
        ],
    );
    [pairs, head_on, balanced]
}

#[test]
fn a_fermion_and_its_charge_conjugate_may_exchange_their_names() {
    let [pairs, head_on, balanced] = charge_conjugation_models();
    let photon = || {
        let hedge = symbols::hedge_index().call((1, 1));
        momentum(1, Minkowski {}.new_rep(4).to_symbolic([hedge]))
    };
    // The spinor slots of t are those of m times C on either side: C (Q + 3)ᵀ C = Q - 3.
    for (initial, finals, loops, projector, conjugated, exchanged) in [
        (
            &["e-"][..],
            &["e-"][..],
            1,
            closed(&[[0, 1]], 3),
            closed(&[[0, 1]], 3),
            true,
        ),
        (&["s"], &["s"], 1, Atom::num(1), Atom::num(1), false),
        (&["s", "v"], &["s"], 1, photon(), photon(), false),
        (
            &["e-", "v"],
            &["e-"],
            1,
            closed(&[[0, 2]], 3) * photon(),
            closed(&[[0, 2]], 3) * photon(),
            true,
        ),
        (
            &["e-", "m-"],
            &["e-", "m-"],
            0,
            closed(&[[0, 2], [1, 3]], 3),
            closed(&[[0, 2]], 3) * closed(&[[3, 1]], -3),
            true,
        ),
        (
            &["e-", "e-"],
            &["e-", "e-"],
            1,
            closed(&[[0, 2], [1, 3]], 3),
            closed(&[[0, 2], [1, 3]], 3),
            true,
        ),
    ] {
        let names = |names: &[&'static str]| {
            (names.iter().copied())
                .map(|name| if name == "m-" { "t+" } else { name })
                .collect::<Vec<_>>()
        };
        let request = amplitude(initial, finals, loops);
        let expected = sum(values(
            &pairs,
            &amplitude(&names(initial), &names(finals), loops),
            &conjugated,
        ));
        for model in [&head_on, &balanced]
            .into_iter()
            .take(1 + usize::from(exchanged))
        {
            let found = sum(values(model, &request, &projector));
            assert_eq!(found, expected, "{initial:?} {finals:?}");
            assert_counts(model, &request);
        }
    }
}

/// A matrix for the product of two spinors with a scalar, pseudoscalar, vector, axial and tensor
/// part, X = 3 + 5 γ5 + a̸ + b̸ γ5 + 7 c̸ d̸, where a, b, c, d are the momenta of the external legs,
/// starting with leg `first`. For the charge conjugate of a field, whose two spinors are those of
/// the field times C, it is C Xᵀ C = -3 - 5 γ5 + a̸ - b̸ γ5 - 7 d̸ c̸.
fn spinor_products(first: usize, conjugated: bool, [left, right]: [&Atom; 2]) -> Atom {
    let slash = |ends: [&Atom; 2], vector: usize| {
        let index = Minkowski {}
            .new_rep(4)
            .to_symbolic([Atom::num(80 + 10 * first + vector)]);
        function!(AGS.gamma, ends[0], ends[1], index.clone())
            * momentum(EXTERNAL + (first + vector) % 4, index)
    };
    let middle = |index: usize| {
        let index = Atom::num(100 + 10 * first + index);
        Bispinor {}.new_rep(4).to_symbolic([index])
    };
    let [axial, tensor] = [0, 1].map(middle);
    let (sign, [c, d]) = if conjugated {
        (-1, [3, 2])
    } else {
        (1, [2, 3])
    };
    slash([left, right], 0)
        + Atom::num(sign)
            * (Atom::num(3) * ETS.metric(left, right)
                + Atom::num(5) * function!(AGS.gamma5, left, right)
                + slash([left, &axial], 1) * function!(AGS.gamma5, &axial, right)
                + Atom::num(7) * slash([left, &tensor], c) * slash([&tensor, right], d))
}

/// The default external states of a process with two initial and two final leptons, with
/// [`spinor_products`] for the two spinors of each line `(first, [field, conjugate], conjugated)`.
/// The generator must have given each leg the spinor of its particle.
fn spinor_states(diagram: &FeynmanDiagram, lines: [(usize, [usize; 2], bool); 2]) -> Atom {
    let [left, right] = ["contacts::left_", "contacts::right_"].map(|name| {
        let index = Atom::var(symbol!(name));
        Bispinor {}.new_rep(4).to_symbolic([index])
    });
    let spinor = |leg: usize, [enters, leaves]: [Symbol; 2], slot: &Atom| {
        let edge = (diagram.edges())
            .find(|(_, _, data)| (data.external.as_ref()).is_some_and(|data| data.index == leg))
            .unwrap()
            .0;
        let head = if leg < 2 { enters } else { leaves };
        function!(head, edge.0, slot)
    };
    let mut states = diagram.projector().expression().clone();
    for (first, [field, conjugate], conjugated) in lines {
        let pair = (spinor(field, [symbols::u(), symbols::v()], &left)
            * spinor(conjugate, [symbols::vbar(), symbols::ubar()], &right))
        .to_pattern();
        assert!(
            states.pattern_match(&pair, None, None).next().is_some(),
            "{states} has no {field}, {conjugate}"
        );
        states = (states.replace(pair))
            .with(spinor_products(first, conjugated, [&left, &right]).to_pattern());
    }
    states
}

#[test]
fn the_external_states_of_a_fermion_and_its_charge_conjugate_agree() {
    let [pairs, head_on, balanced] = charge_conjugation_models();
    let renamed = |names: &[&'static str]| {
        (names.iter().copied())
            .map(|name| match name {
                "m-" => "t+",
                "m+" => "t-",
                name => name,
            })
            .collect::<Vec<_>>()
    };
    let options = NumeratorOptions::default();
    // The legs of the field and of the conjugate field, for e and for m.
    for (initial, finals, e, m) in [
        (["e-", "m-"], ["e-", "m-"], [0, 2], [1, 3]),
        (["m-", "e-"], ["e-", "m-"], [1, 2], [0, 3]),
        (["e-", "m-"], ["m-", "e-"], [0, 3], [1, 2]),
        (["e+", "m+"], ["e+", "m+"], [2, 0], [3, 1]),
        (["m+", "e+"], ["e+", "m+"], [2, 1], [3, 0]),
        (["e-", "e+"], ["m-", "m+"], [0, 1], [3, 2]),
    ] {
        let request = amplitude(&initial, &finals, 0);
        let request_pairs = amplitude(&renamed(&initial), &renamed(&finals), 0);
        let expected = sum(values_of(
            &build_with(&pairs, &request_pairs, &options),
            |diagram| {
                let states = [(0, e, false), (1, [m[1], m[0]], true)];
                value_with(diagram, &spinor_states(diagram, states))
            },
        ));
        for model in [&head_on, &balanced] {
            let found = sum(values_of(
                &build_with(model, &request, &options),
                |diagram| {
                    let states = [(0, e, false), (1, m, false)];
                    value_with(diagram, &spinor_states(diagram, states))
                },
            ));
            assert_eq!(found, expected, "{initial:?} {finals:?}");
        }
    }
    // The sum over the spins of the beams, where an antifermion has another sign.
    for beams in [["e-", "m-"], ["m-", "e-"], ["e+", "m+"]] {
        let of_beams = |diagram: &FeynmanDiagram| value_with(diagram, &spin_sums(diagram));
        let request = cross_section(&renamed(&beams), &renamed(&beams));
        let expected = sum(values_of(&build_with(&pairs, &request, &options), of_beams));
        for model in [&head_on, &balanced] {
            let request = cross_section(&beams, &beams);
            let found = sum(values_of(&build_with(model, &request, &options), of_beams));
            assert_eq!(found, expected, "{beams:?}");
        }
    }
}

#[test]
fn grouping_compares_the_signs_of_contacts() {
    // The line of m or t closed at the vertex. The two rules are one interaction, but the graph
    // sign is that of ē m̄ e m and of t̄ ē e t.
    let model = model(
        2,
        &[
            rule(
                &["e+", "m+", "e-", "m-"],
                &[0, 1, 2, 3],
                [("Identity(1,3)*Identity(2,4)", "z")],
            ),
            rule(
                &["t+", "e+", "e-", "t-"],
                &[0, 1, 2, 3],
                [("-Identity(2,3)*Identity(1,4)", "z")],
            ),
        ],
    );
    let request = amplitude(&["e-"], &["e-"], 1);
    let [first, second] = &values(&model, &request, &closed(&[[0, 1]], 3))[..] else {
        panic!("one graph for each rule");
    };
    assert_eq!(first, second);
    let run = Run::default().threads(1);
    let grouped = (request.generate(Arc::clone(&model), &run).unwrap())
        .build(&NumeratorOptions::default(), &run)
        .unwrap()
        .group(&Grouping::UpToSign(GraphGroupingOptions::default()), &run)
        .unwrap();
    let [group] = grouped.groups() else {
        panic!("one group: {:?}", grouped.groups());
    };
    let weights = (group.members.iter())
        .map(|member| &member.ratio * evaluate_overall_factor(member.overall_factor.as_view()))
        .collect::<Vec<_>>();
    assert_eq!(weights.len(), 2);
    assert_eq!(weights[0], weights[1]);
}

#[test]
fn the_ordering_head_of_a_two_point_function_is_the_exchange_of_its_legs() {
    // What remains without `ExternalFermionOrderingSign` is the sign of the kernel, the
    // coefficient of the two legs in the order of a rule: antiparticle, self-conjugate, particle.
    let heads = |model: &Arc<Model>, request: &Request| {
        let [diagram] = &build(model, request, &Atom::num(1))[..] else {
            panic!("one graph");
        };
        ["ExternalFermionOrderingSign", "InternalFermionLoopSign"].map(|name| {
            let sign = symbol!("contacts::sign_");
            let head = symbol!(format!("feynkit_generator_factor::{name}"));
            let pattern = head.call((sign,)).to_pattern();
            let mut found = diagram.overall_factor().pattern_match(&pattern, None, None);
            found
                .next()
                .map_or(1, |found| found[&sign].to_string().parse::<i64>().unwrap())
        })
    };
    let contact = |particles, terms| model(2, &[rule(particles, &[0, 1, 2, 3], terms)]);
    // ē m̄ e m with m closed, m m̄ → 1, is +ē e after 4 exchanges, m̄ ē e m is -ē e after 3.
    let even = contact(
        &["e+", "m+", "e-", "m-"],
        [("Identity(1,3)*Identity(2,4)", "z")],
    );
    let odd = contact(
        &["m+", "e+", "e-", "m-"],
        [("Identity(2,3)*Identity(1,4)", "z")],
    );
    for (model, kernel) in [(even, 1), (odd, -1)] {
        // The process e- → e- has the order e ē, and e+ → e+ the order ē e of the kernel.
        for (leg, exchange) in [("e-", -1), ("e+", 1)] {
            let request = amplitude(&[leg], &[leg], 1);
            assert_eq!(heads(&model, &request), [exchange, kernel], "{leg}");
        }
    }
    // k d and d̄ c with d closed is +k c, the order of the kinds: k is its own antiparticle. The
    // order of c → k is c k, and that of k → c̄ is k c.
    let own = model(
        2,
        &[
            rule(&["k", "d", "h"], &[0, 1], [("1", "x")]),
            rule(&["d~", "c", "h"], &[0, 1], [("1", "y")]),
        ],
    );
    for (initial, finals, exchange) in [("c", "k", -1), ("k", "c~", 1)] {
        let request = amplitude(&[initial], &[finals], 1);
        assert_eq!(heads(&own, &request), [exchange, 1], "{initial} {finals}");
    }
    // Two legs of one kind have no order but that of the process: their exchange stays with the
    // rest.
    let same = model(2, &[rule(&["c", "d", "h"], &[0, 1], [("1", "x")])]);
    for (initial, finals, sign) in [("c", "d~", 1), ("d", "c~", -1)] {
        let request = amplitude(&[initial], &[finals, "h"], 0);
        assert_eq!(heads(&same, &request), [1, sign], "{initial} {finals}");
    }
    // ē e w is -w with the line of e closed, and ē w e is +w.
    let term = [("Identity(1,2)", "z")];
    let last = model(2, &[rule(&["e+", "e-", "w", "h"], &[0, 1, 2], term)]);
    let first = model(
        2,
        &[rule(
            &["w", "e+", "e-", "h"],
            &[0, 1, 2],
            [("Identity(2,3)", "z")],
        )],
    );
    for (model, kernel) in [(last, -1), (first, 1)] {
        assert_eq!(heads(&model, &amplitude(&["w"], &["h"], 1)), [1, kernel]);
    }
}
