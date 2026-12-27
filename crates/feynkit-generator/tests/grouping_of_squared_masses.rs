//! Diagrams are grouped by their numerators only if they have the same
//! denominators, also where a model declares squared masses (`mass_squared`,
//! version 2): every such particle has the mass `ZERO`.
//!
//! The model is made up. The scalar `phi` couples with one and the same
//! coupling to pairs of the scalars `l`, `m`, `h` and `o`. `l` and `m` have the
//! same squared mass and differ by their names, `h` has another one and `o` has
//! none.

use std::collections::BTreeSet;
use std::sync::Arc;

use feynkit_generator::{
    GenerationOptions, GenerationResult, GraphGroupingOptions, NumeratorGrouping, Process,
};
use feynkit_graph::FeynmanDiagram;
use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_model::Model;
use serde_json::json;
use symbolica::atom::Atom;

/// How the model file writes the masses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Declared {
    Mass,
    MassSquared,
}

fn model(declared: Declared) -> Arc<Model> {
    let mut particles = Vec::new();
    let mut propagators = Vec::new();
    for (pdg, name, parameter) in [
        (9001, "phi", None),
        (9002, "l", Some("X_light")),
        (9003, "m", Some("X_light")),
        (9004, "h", Some("X_heavy")),
        (9005, "o", None),
    ] {
        let mut particle = json!({
            "pdg_code": pdg, "name": name, "antiname": name, "spin": 1, "color": 1,
            "mass": "ZERO", "width": "ZERO", "texname": name, "antitexname": name,
            "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0,
            "propagating": true
        });
        let denominator = match (declared, parameter) {
            (_, None) => "P(idx(1,1))^2".to_owned(),
            (Declared::Mass, Some(parameter)) => {
                particle["mass"] = json!(parameter);
                format!("P(idx(1,1))^2-{parameter}^2")
            }
            (Declared::MassSquared, Some(parameter)) => {
                particle["mass_squared"] = json!(parameter);
                format!("P(idx(1,1))^2-{parameter}")
            }
        };
        particles.push(particle);
        propagators.push(json!({"name": format!("{name}_prop"), "particle": name,
            "numerator": "1𝑖", "denominator": denominator}));
    }
    let mut parameters = vec![
        json!({"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
        "parameter_type": "real", "value": [0.0, 0.0], "expression": null}),
    ];
    for (code, (name, value)) in [("g", 0.5), ("X_light", 4.0), ("X_heavy", 9.0)]
        .into_iter()
        .enumerate()
    {
        parameters.push(json!({"name": name, "lhablock": "TOY", "lhacode": [code + 1],
            "nature": "external", "parameter_type": "real", "value": [value, 0.0],
            "expression": null}));
    }
    let rules = LINES
        .map(|[first, second]| {
            json!({"name": format!("V_{first}{second}"), "particles": ["phi", first, second],
                "color_structures": ["1"], "lorentz_structures": ["SSS"],
                "couplings": [["GC_g"]]})
        })
        .to_vec();
    let definition = json!({
        "schema_version": 2,
        "name": "squared_masses",
        "restriction": null,
        "orders": [{"name": "TOY", "expansion_order": 99, "hierarchy": 1}],
        "parameters": parameters,
        "particles": particles,
        "propagators": propagators,
        "lorentz_structures": [{"name": "SSS", "spins": [1, 1, 1], "structure": "1"}],
        "couplings": [{"name": "GC_g", "expression": "1𝑖*g", "orders": [["TOY", 1]],
            "value": null}],
        "vertex_rules": rules
    });
    Arc::new(Model::from_json(&definition.to_string()).unwrap())
}

/// The pairs of scalars that `phi` couples to, and so the two lines of every
/// self-energy diagram of `phi` at one loop.
const LINES: [[&str; 2]; 6] = [
    ["l", "l"],
    ["m", "m"],
    ["h", "h"],
    ["o", "o"],
    ["l", "h"],
    ["m", "h"],
];

fn generate(model: &Arc<Model>, grouping: NumeratorGrouping) -> GenerationResult {
    let options = GenerationOptions::default()
        .with_loop_count(1, 1)
        .unwrap()
        .threads(1)
        .numerator_grouping(grouping);
    Process::new(["phi"], ["phi"])
        .generate_diagrams(Arc::clone(model), &options)
        .unwrap()
}

/// The particles of the internal lines, by name.
fn lines(model: &Model, diagram: &FeynmanDiagram) -> String {
    let mut names = diagram
        .edges()
        .filter(|(_, _, edge)| edge.external.is_none())
        .map(|(_, _, edge)| model.particle_by_id(edge.particle).unwrap().name.to_string())
        .collect::<Vec<_>>();
    names.sort();
    names.concat()
}

/// The groups, each by the lines of its diagrams, with the sum of the weights
/// of its diagrams.
fn groups(
    model: &Arc<Model>,
    grouping: fn(GraphGroupingOptions) -> NumeratorGrouping,
    options: GraphGroupingOptions,
) -> BTreeSet<(BTreeSet<String>, String)> {
    let single = generate(model, NumeratorGrouping::None).diagrams;
    assert_eq!(single.len(), LINES.len());
    let grouped = generate(model, grouping(options));
    assert_eq!(grouped.groups.len(), grouped.diagrams.len());
    let groups = grouped
        .groups
        .iter()
        .zip(&grouped.diagrams)
        .map(|(group, diagram)| {
            let members = group
                .members
                .iter()
                .map(|member| {
                    assert_eq!(member.ratio, Atom::num(1));
                    lines(model, &single[member.source_diagram])
                })
                .collect::<BTreeSet<_>>();
            assert_eq!(members.len(), group.members.len());
            let weight = evaluate_overall_factor(diagram.overall_factor().as_view());
            (members, weight.to_string())
        })
        .collect::<BTreeSet<_>>();
    assert_eq!(groups.len(), grouped.groups.len());
    groups
}

fn expected(groups: &[(&[&str], &str)]) -> BTreeSet<(BTreeSet<String>, String)> {
    groups
        .iter()
        .map(|(members, weight)| {
            let members = members.iter().map(|member| (*member).to_owned()).collect();
            (members, (*weight).to_owned())
        })
        .collect()
}

const GROUPINGS: [(&str, fn(GraphGroupingOptions) -> NumeratorGrouping); 3] = [
    ("identical", NumeratorGrouping::Identical),
    ("up to sign", NumeratorGrouping::UpToSign),
    ("up to scalar", NumeratorGrouping::UpToScalar),
];

/// All six diagrams have the numerator `g^2`. The three with other denominators
/// stay apart, and `l` and `m` are taken together, however the file writes the
/// masses.
#[test]
fn lines_of_different_squared_masses_are_not_grouped() {
    let expected = expected(&[
        (&["ll", "mm"], "1"),
        (&["hh"], "1/2"),
        (&["oo"], "1/2"),
        (&["hl", "hm"], "2"),
    ]);
    for declared in [Declared::Mass, Declared::MassSquared] {
        let model = model(declared);
        for (name, grouping) in GROUPINGS {
            assert_eq!(
                groups(&model, grouping, GraphGroupingOptions::default()),
                expected,
                "{declared:?}, {name}"
            );
        }
    }
}

/// With the particles themselves compared nothing is taken together.
#[test]
fn particles_of_the_same_squared_mass_stay_apart_on_request() {
    let expected = expected(&[
        (&["ll"], "1/2"),
        (&["mm"], "1/2"),
        (&["hh"], "1/2"),
        (&["oo"], "1/2"),
        (&["hl"], "1"),
        (&["hm"], "1"),
    ]);
    for declared in [Declared::Mass, Declared::MassSquared] {
        let model = model(declared);
        for (name, grouping) in GROUPINGS {
            let options = GraphGroupingOptions {
                differentiate_particle_masses_only: false,
                ..GraphGroupingOptions::default()
            };
            assert_eq!(groups(&model, grouping, options), expected, "{declared:?}, {name}");
        }
    }
}
