//! A vertex rule may state its coefficient for either order of its anticommuting legs.
//!
//! Most tests compare one interaction written both ways: with the antiparticle first, as a
//! version 1 model file is read, and with the particle first and the opposite coupling, as a
//! version 2 file can state it. The tests of the rule with four fermions and of the Standard
//! Model file say themselves what they compare.

use std::collections::BTreeSet;
use std::sync::Arc;

use feynkit_generator::{
    Classes, Cuts, FeynmanDiagramRulesExt, GenerationError, GraphGroupingOptions, Grouping, Loops,
    NumeratorOptions, Orders, Process, Request, Restrict, Run, Symmetrize, TopologyRules,
};
use feynkit_graph::{DotDiagram, FeynmanDiagram, expressions};
use feynkit_model::Model;
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};

/// How a version 2 file states a rule whose version 1 form has the antiparticle first.
#[derive(Clone, Copy, Debug)]
enum Writing {
    /// The particle is the first leg, and the order follows the legs.
    Legs,
    /// The legs stay as they are, and the order names the particle first.
    Order,
}

const WRITINGS: [Writing; 2] = [Writing::Legs, Writing::Order];

/// Two charged leptons of equal mass, their neutrino and a ghost, with three neutral bosons
/// and one charged boson. The rules have the antiparticle at position 0 and the particle at 1.
fn definition() -> Value {
    let particle = |pdg: i64, name: &str, antiname: &str, spin: i64, mass: &str, ghost: i64| {
        json!({
            "pdg_code": pdg, "name": name, "antiname": antiname, "spin": spin, "color": 1,
            "mass": mass, "width": "ZERO", "texname": name, "antitexname": antiname,
            "charge": 0.0, "ghost_number": ghost, "lepton_number": 0, "y_charge": 0
        })
    };
    let rule = |name: &str, particles: [&str; 3], lorentz: &str, coupling: &str| {
        json!({
            "name": name, "particles": particles, "color_structures": ["1"],
            "lorentz_structures": [lorentz], "couplings": [[coupling]]
        })
    };
    let coupling = |name: &str, expression: &str| {
        json!({
            "name": name, "expression": expression, "orders": [["QED", 1]], "value": null
        })
    };
    let strength = |name: &str, code: i64| {
        json!({
            "name": name, "lhablock": "COUPLINGS", "lhacode": [code], "nature": "external",
            "parameter_type": "real", "value": [0.5, 0.0], "expression": null
        })
    };
    let propagator = |particle: &str, numerator: &str, denominator: &str| {
        json!({
            "name": format!("{particle}_propagator"), "particle": particle,
            "numerator": numerator, "denominator": denominator
        })
    };
    let vector = "-1𝑖*Metric(1,2)";
    let fermion = "1𝑖*(PSlash(2,1)+M*Identity(2,1))";
    json!({
        "name": "two_leptons",
        "restriction": null,
        "orders": [{"name": "QED", "expansion_order": 99, "hierarchy": 1}],
        "parameters": [
            {"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
             "parameter_type": "real", "value": [0.0, 0.0], "expression": null},
            {"name": "M", "lhablock": "MASS", "lhacode": [11], "nature": "external",
             "parameter_type": "real", "value": [1.0, 0.0], "expression": null},
            strength("ea", 1),
            strength("eb", 2)
        ],
        "particles": [
            particle(11, "e-", "e+", 2, "M", 0),
            particle(-11, "e+", "e-", 2, "M", 0),
            particle(12, "ve", "ve~", 2, "ZERO", 0),
            particle(-12, "ve~", "ve", 2, "ZERO", 0),
            particle(13, "mu-", "mu+", 2, "M", 0),
            particle(-13, "mu+", "mu-", 2, "M", 0),
            particle(22, "a", "a", 3, "ZERO", 0),
            particle(23, "b", "b", 3, "ZERO", 0),
            particle(25, "h", "h", 1, "ZERO", 0),
            particle(24, "W+", "W-", 3, "ZERO", 0),
            particle(-24, "W-", "W+", 3, "ZERO", 0),
            particle(9000001, "c", "c~", -1, "ZERO", 1),
            particle(-9000001, "c~", "c", -1, "ZERO", -1)
        ],
        "propagators": [
            propagator("e-", fermion, "P(-1)**2-M**2"),
            propagator("mu-", fermion, "P(-1)**2-M**2"),
            propagator("ve", "1𝑖*PSlash(2,1)", "P(-1)**2"),
            propagator("a", vector, "P(-1)**2"),
            propagator("b", vector, "P(-1)**2"),
            propagator("W+", vector, "P(-1)**2"),
            propagator("h", "1𝑖", "P(-1)**2"),
            propagator("c", "1𝑖", "P(-1)**2")
        ],
        "lorentz_structures": [
            {"name": "FFV", "spins": [2, 2, 3], "structure": "Gamma(3,1,2)"},
            {"name": "FFL", "spins": [2, 2, 3], "structure": "Gamma(3,1,-3)*ProjM(-3,2)"},
            {"name": "FFS", "spins": [2, 2, 1], "structure": "Identity(1,2)"},
            {"name": "UUV", "spins": [-1, -1, 3], "structure": "P(3,1)"}
        ],
        "couplings": [
            coupling("GC_A", "ea"),
            coupling("GC_B", "eb"),
            coupling("GC_H", "yh"),
            coupling("GC_W", "gw")
        ],
        "vertex_rules": [
            rule("EA", ["e+", "e-", "a"], "FFV", "GC_A"),
            rule("EB", ["e+", "e-", "b"], "FFV", "GC_B"),
            rule("EH", ["e+", "e-", "h"], "FFS", "GC_H"),
            rule("MA", ["mu+", "mu-", "a"], "FFV", "GC_A"),
            rule("MB", ["mu+", "mu-", "b"], "FFV", "GC_B"),
            rule("NB", ["ve~", "ve", "b"], "FFL", "GC_B"),
            rule("WP", ["ve~", "e-", "W+"], "FFL", "GC_W"),
            rule("WM", ["e+", "ve", "W-"], "FFL", "GC_W"),
            rule("CA", ["c~", "c", "a"], "UUV", "GC_A"),
            rule("CB", ["c~", "c", "b"], "UUV", "GC_B")
        ]
    })
}

fn read(definition: &Value) -> Arc<Model> {
    Arc::new(Model::from_json(&definition.to_string()).unwrap())
}

fn version_1() -> Arc<Model> {
    read(&definition())
}

/// `structure` with its first two legs in exchanged places.
fn exchanged(structure: &str) -> String {
    (structure.chars())
        .map(|character| match character {
            '1' => '2',
            '2' => '1',
            other => other,
        })
        .collect()
}

/// What a rule that is written the other way states.
#[derive(Clone, Copy, PartialEq)]
enum Interaction {
    /// The same interaction. Its coupling makes up for the sign of the exchanged fields.
    Same,
    /// The opposite interaction, with the coupling unchanged.
    Opposite,
}

/// The model in version 2, with the rules `particle_first` written the other way.
fn version_2(particle_first: &[&str], writing: Writing, interaction: Interaction) -> Arc<Model> {
    let mut definition = definition();
    definition["schema_version"] = json!(2);
    let mut rules = definition["vertex_rules"].take();
    for rule in rules.as_array_mut().unwrap() {
        rule["grassmann_order"] = json!([0, 1]);
    }
    // A changed rule gets a copy of its entry in `list` with the changed text at `key`.
    let mut change = |list: &str, name: &mut Value, key: &str, text: &dyn Fn(&str) -> String| {
        let entries = definition[list].as_array_mut().unwrap();
        let mut entry = (entries.iter())
            .find(|entry| entry["name"] == *name)
            .unwrap()
            .clone();
        entry["name"] = json!(format!("CHANGED_{}", entries.len()));
        entry[key] = json!(text(entry[key].as_str().unwrap()));
        *name = entry["name"].clone();
        entries.push(entry);
    };
    let negative = |text: &str| format!("-({text})");
    for name in particle_first {
        let rule = (rules.as_array_mut().unwrap().iter_mut())
            .find(|rule| rule["name"] == *name)
            .unwrap();
        match writing {
            Writing::Legs => {
                rule["particles"].as_array_mut().unwrap().swap(0, 1);
                let structure = &mut rule["lorentz_structures"][0];
                change("lorentz_structures", structure, "structure", &exchanged);
            }
            Writing::Order => rule["grassmann_order"] = json!([1, 0]),
        }
        if interaction == Interaction::Same {
            let coupling = &mut rule["couplings"][0][0];
            change("couplings", coupling, "expression", &negative);
        }
    }
    definition["vertex_rules"] = rules;
    read(&definition)
}

/// The same interactions as [`version_1`].
fn same_model(particle_first: &[&str], writing: Writing) -> Arc<Model> {
    version_2(particle_first, writing, Interaction::Same)
}

/// The interactions of [`version_1`] and rules whose anticommuting legs are not one
/// antiparticle and one particle.
fn with_other_rules(version: u32) -> Arc<Model> {
    let mut definition = definition();
    // A fermion and a ghost that are their own antiparticles.
    for (index, name, pdg_code) in [(2, "x", 9000012), (11, "k", 9000013)] {
        let mut particle = definition["particles"][index].clone();
        for (key, value) in [("name", name), ("antiname", name)] {
            particle[key] = json!(value);
        }
        particle["pdg_code"] = json!(pdg_code);
        (definition["particles"].as_array_mut().unwrap()).push(particle);
    }
    let structures = definition["lorentz_structures"].as_array_mut().unwrap();
    for (name, spins, structure) in [
        ("FSV", vec![2, 1, 3], "1"),
        ("FFF", vec![2, 2, 2], "1"),
        ("FFFF", vec![2, 2, 2, 2], "Identity(1,2)*Identity(3,4)"),
        ("UUS", vec![-1, -1, 1], "1"),
        ("FFP", vec![2, 2, 1], "C(1,2)"),
    ] {
        structures.push(json!({"name": name, "spins": spins, "structure": structure}));
    }
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    for (name, particles, lorentz) in [
        // One leg.
        ("ONE_BAR", vec!["e+", "h", "a"], "FSV"),
        ("ONE", vec!["e-", "h", "a"], "FSV"),
        // One of the two legs is self-conjugate.
        ("BAR_CHI", vec!["e+", "x", "h"], "FFS"),
        ("CHI", vec!["x", "e-", "h"], "FFS"),
        // Both legs are self-conjugate, and version 2 states both orders.
        ("CHI_CHI", vec!["x", "x", "h"], "FFS"),
        ("CHI_CHI_TURNED", vec!["x", "x", "h"], "FFS"),
        // Two antiparticles, and two particles.
        ("TWO_BAR", vec!["e+", "e+", "h"], "FFS"),
        ("TWO", vec!["e-", "e-", "h"], "FFS"),
        // Three legs.
        ("THREE", vec!["e+", "e-", "x"], "FFF"),
        ("BAR_K", vec!["c~", "k", "h"], "UUS"),
        ("K", vec!["k", "c", "h"], "UUS"),
        // Two lines.
        ("FOUR", vec!["e+", "e-", "mu+", "mu-"], "FFFF"),
        // Two different particles, and two equal ones with a structure whose sign changes if the
        // fields are exchanged. That of FFS does not change.
        ("HEAD_ON", vec!["e-", "mu-", "h"], "FFP"),
        ("ANTISYMMETRIC", vec!["mu-", "mu-", "h"], "FFP"),
    ] {
        rules.push(json!({
            "name": name, "particles": particles, "color_structures": ["1"],
            "lorentz_structures": [lorentz], "couplings": [["GC_H"]]
        }));
    }
    if version > 1 {
        definition["schema_version"] = json!(version);
        for rule in definition["vertex_rules"].as_array_mut().unwrap() {
            let legs = rule["particles"].as_array().unwrap().iter();
            let bosons = ["a", "b", "h", "W+", "W-"];
            let legs = legs.filter(|leg| !bosons.contains(&leg.as_str().unwrap()));
            let mut order = (0..legs.count()).collect::<Vec<_>>();
            if rule["name"] == "CHI_CHI_TURNED" {
                order.reverse();
            }
            rule["grassmann_order"] = json!(order);
        }
    }
    read(&definition)
}

/// [`version_1`] with two ghosts that are their own antiparticles. The PDG code of `k` is positive
/// and that of `l` negative, so a line of version 1 can join them.
fn self_conjugate_ghosts() -> Arc<Model> {
    let mut definition = definition();
    for (index, name, pdg_code) in [(11, "k", 9000013), (12, "l", -9000014)] {
        let mut particle = definition["particles"][index].clone();
        for key in ["name", "antiname"] {
            particle[key] = json!(name);
        }
        particle["pdg_code"] = json!(pdg_code);
        (definition["particles"].as_array_mut().unwrap()).push(particle);
    }
    (definition["lorentz_structures"].as_array_mut().unwrap())
        .push(json!({"name": "UUS", "spins": [-1, -1, 1], "structure": "1"}));
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    for (name, particles) in [
        ("K", ["k", "c~", "h"]),
        ("L", ["l", "c", "h"]),
        ("KL", ["k", "l", "h"]),
    ] {
        rules.push(json!({
            "name": name, "particles": particles, "color_structures": ["1"],
            "lorentz_structures": ["UUS"], "couplings": [["GC_H"]]
        }));
    }
    read(&definition)
}

/// The weight of the only graph of `request`, which is also that of its count.
fn weight(model: &Arc<Model>, request: &Request) -> Atom {
    let run = Run::default().threads(1);
    let [diagram] = &build(model, request, &run)[..] else {
        panic!("one graph: {request:?}")
    };
    let weight = expressions::evaluate_overall_factor(diagram.overall_factor().as_view()).expand();
    let counts = request.count(Arc::clone(model), &run).unwrap();
    assert_eq!(counts.diagrams, 1_u32.into());
    assert_eq!(counts.physical_weight.to_string(), weight.to_string());
    weight
}

fn build(model: &Arc<Model>, request: &Request, run: &Run) -> Vec<FeynmanDiagram> {
    let built = request
        .generate(Arc::clone(model), run)
        .unwrap()
        .build(&NumeratorOptions::default(), run)
        .unwrap();
    assert!(!built.is_empty());
    built.diagrams().to_vec()
}

/// Everything that multiplies the denominators, in terms of the parameters of the model.
fn value(diagram: &FeynmanDiagram) -> Atom {
    let value = diagram.numerator().unwrap().expression()
        * diagram.numerator_prefactor().expression()
        * diagram.projector().expression()
        * expressions::evaluate_overall_factor(diagram.overall_factor().as_view());
    diagram.model().expand_couplings(&value).expand()
}

fn values(diagrams: &[FeynmanDiagram]) -> Vec<Atom> {
    let values = diagrams.iter().map(value).collect::<Vec<_>>();
    assert!(values.iter().all(|value| !value.is_zero()));
    values
}

/// Generate `request` with both ways to write the rules `particle_first`, and compare every
/// diagram. `check` receives the diagrams of each version 2 model.
fn assert_same_values(
    request: &Request,
    particle_first: &[&str],
    mut check: impl FnMut(&Arc<Model>, &[FeynmanDiagram]),
) {
    let run = Run::default().threads(1);
    let expected = values(&build(&version_1(), request, &run));
    for writing in WRITINGS {
        let model = same_model(particle_first, writing);
        let diagrams = build(&model, request, &run);
        assert_eq!(values(&diagrams), expected, "{writing:?}");
        check(&model, &diagrams);
    }
}

fn amplitude<const I: usize, const F: usize>(
    initial: [&'static str; I],
    finals: [&'static str; F],
    loops: usize,
    rules: &[&'static str],
) -> Request {
    Process::new(initial, finals)
        .amplitude(Loops::total(loops..=loops))
        .with_topology(TopologyRules::new().with_self_loops(false))
        .with_restrict(Restrict::new().only_vertices(rules.iter().copied()))
}

fn cross_section<const I: usize, const F: usize>(
    initial: [&'static str; I],
    finals: [&'static str; F],
    loops: usize,
    rules: &[&'static str],
) -> Request {
    Process::new(initial, finals)
        .cross_section(Loops::forward(loops..=loops))
        .with_topology(TopologyRules::new().with_self_loops(false))
        .with_restrict(Restrict::new().only_vertices(rules.iter().copied()))
        .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0))
}

#[test]
fn tree_amplitude() {
    let request = amplitude(["e-", "e+"], ["mu-", "mu+"], 0, &["EA", "MA"]);
    assert_same_values(&request, &["MA"], |_, diagrams| {
        assert_eq!(diagrams.len(), 1);
    });
}

#[test]
fn closed_fermion_loop_with_one_rule_written_the_other_way() {
    let request = amplitude(["a"], ["b"], 1, &["EA", "EB"]);
    // One factor changes for the one rule, and none for the loop.
    assert_same_values(&request, &["EB"], |_, diagrams| {
        assert_eq!(diagrams.len(), 1);
    });
}

#[test]
fn closed_ghost_loop_with_one_rule_written_the_other_way() {
    let request = amplitude(["a"], ["b"], 1, &["CA", "CB"]);
    assert_same_values(&request, &["CB"], |_, diagrams| {
        assert_eq!(diagrams.len(), 1);
    });
}

#[test]
fn cross_section_with_an_interference() {
    let request = cross_section(["e-", "e+"], ["mu-", "mu+"], 1, &["EA", "EB", "MA", "MB"]);
    // The squares contain MB twice or not at all, the interferences once.
    assert_same_values(&request, &["MB"], |model, diagrams| {
        let mb = model.vertex_rule_id("MB").unwrap();
        let interferences = (diagrams.iter())
            .filter(|diagram| {
                let count = (diagram.vertices())
                    .filter(|(_, vertex)| vertex.interaction == Some(mb))
                    .count();
                count == 1
            })
            .count();
        assert_eq!((diagrams.len(), interferences), (4, 2));
    });
}

#[test]
fn symmetrized_external_fermions() {
    let request = amplitude(["e-", "e-"], ["e-", "e-", "h"], 0, &["EA", "EH"]);
    let symmetrized = request
        .clone()
        .with_symmetrize(Symmetrize::INITIAL | Symmetrize::FINAL | Symmetrize::EXTERNAL_FERMIONS);
    let mut counts = Vec::new();
    for request in [&request, &symmetrized] {
        assert_same_values(request, &["EH"], |_, diagrams| counts.push(diagrams.len()));
    }
    // The electrons exchange a photon or a scalar, so EH occurs once or three times.
    assert_eq!(counts, [16, 16, 4, 4]);
}

#[test]
fn left_right_symmetrization_with_conjugate_rules_in_different_writings() {
    let rules = ["WP", "WM", "EB", "NB"];
    let request = cross_section(["ve", "e+"], ["ve", "e+"], 1, &rules);
    let symmetrized = request.clone().with_cuts(
        Cuts::new()
            .with_blobs(1..=1)
            .with_spectators(0..=0)
            .with_symmetrize_left_right(true),
    );
    let mut counts = Vec::new();
    for request in [&request, &symmetrized] {
        for particle_first in ["WP", "WM"] {
            assert_same_values(request, &[particle_first], |_, diagrams| {
                counts.push(diagrams.len())
            });
        }
    }
    assert_eq!(counts, [4, 4, 4, 4, 3, 3, 3, 3]);
}

#[test]
fn the_plan_names_the_condition_for_mirror_images_in_version_2() {
    let request = cross_section(["e-", "e+"], ["mu-", "mu+"], 1, &["EA", "MA"])
        .with_cuts(Cuts::new().with_symmetrize_left_right(true));
    let always = "one global exchange of every sewn initial pair; canonical representatives merge \
                  with summed multiplicities";
    let condition = "; an image is used only if it is a graph of the same request";
    for (version, expected) in [(1, always.to_owned()), (2, format!("{always}{condition}"))] {
        let plan = request.explain(&with_other_rules(version)).unwrap();
        let quotient = (plan.criteria.iter())
            .filter(|criterion| criterion.criterion == "left/right quotient")
            .map(|criterion| criterion.effective.as_str())
            .collect::<Vec<_>>();
        assert_eq!(quotient, [expected], "version {version}");
    }
}

#[test]
fn flavour_classes_with_one_flavour_written_the_other_way() {
    let request = amplitude(["a"], ["b"], 1, &["EA", "EB", "MA", "MB"]);
    let run = |classes| Run::default().threads(1).classes(classes);
    let expected = values(&build(&version_1(), &request, &run(Classes::None)));
    assert_eq!(expected.len(), 2);
    for writing in WRITINGS {
        let model = same_model(&["MB"], writing);
        for classes in [Classes::None, Classes::Auto] {
            let found = values(&build(&model, &request, &run(classes)));
            assert_eq!(found, expected, "{writing:?} {classes:?}");
        }
    }
}

#[test]
fn counts_do_not_depend_on_the_writing() {
    let requests = [
        amplitude(["a"], ["b"], 2, &["EA", "EB", "MA", "MB"]),
        amplitude(["a"], ["b"], 2, &["CA", "CB"]),
        amplitude(["e-", "e-"], ["e-", "e-"], 1, &["EA", "EB"]).with_symmetrize(
            Symmetrize::INITIAL | Symmetrize::FINAL | Symmetrize::EXTERNAL_FERMIONS,
        ),
        cross_section(["e-", "e+"], ["mu-", "mu+"], 1, &["EA", "EB", "MA", "MB"]),
    ];
    let run = Run::default().threads(1);
    for request in requests {
        let expected = request.count(version_1(), &run).unwrap();
        for writing in WRITINGS {
            let model = same_model(&["EB", "MB", "CB"], writing);
            let counts = request.count(Arc::clone(&model), &run).unwrap();
            let prepared = request.generate(model, &run).unwrap();
            assert_eq!(counts.diagrams, prepared.len().into(), "{writing:?}");
            // The weight is the sum of the factors of the built graphs.
            let built = prepared.build(&NumeratorOptions::default(), &run).unwrap();
            let weight = (built.iter())
                .map(|diagram| {
                    expressions::evaluate_overall_factor(diagram.overall_factor().as_view())
                })
                .fold(Atom::Zero, |sum, factor| sum + factor);
            assert_eq!(
                counts.physical_weight.to_string(),
                weight.expand().to_string()
            );
            assert_eq!(counts.diagrams, expected.diagrams, "{writing:?}");
            assert_eq!(counts.sum_inv_aut, expected.sum_inv_aut, "{writing:?}");
            assert_eq!(counts.physical_weight, expected.physical_weight);
        }
    }
}

#[test]
fn grouping_sees_the_sign_of_the_other_writing() {
    let request = amplitude(["a"], ["b"], 1, &["EA", "EB", "MA", "MB"]);
    let run = Run::default().threads(1);
    let options = GraphGroupingOptions::default;
    let ratios = |model: &Arc<Model>, grouping: &Grouping| {
        let built = request
            .generate(Arc::clone(model), &run)
            .unwrap()
            .build(&NumeratorOptions::default(), &run)
            .unwrap()
            .group(grouping, &run)
            .unwrap();
        (built.groups().iter())
            .map(|group| {
                (group.members.iter())
                    .map(|member| member.ratio.clone())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let one = || Atom::num(1);
    for writing in WRITINGS {
        let same = same_model(&["MB"], writing);
        let opposite = version_2(&["MB"], writing, Interaction::Opposite);
        let identical = Grouping::Identical(options());
        assert_eq!(ratios(&same, &identical), [[one(), one()]], "{writing:?}");
        assert_eq!(
            ratios(&opposite, &identical),
            [[one()], [one()]],
            "{writing:?}"
        );
        // Up to a sign, the two loops of the opposite interaction are one group, whose sum is
        // zero and which is therefore left out.
        let up_to_sign = Grouping::UpToSign(options());
        assert_eq!(ratios(&same, &up_to_sign), [[one(), one()]], "{writing:?}");
        assert!(ratios(&opposite, &up_to_sign).is_empty(), "{writing:?}");
    }
    assert_eq!(
        ratios(&version_1(), &Grouping::Identical(options())),
        [[one(), one()]]
    );
}

/// Up to a scalar, the exchanges of `a` and of `b` are one group. Its factor contains the ratio
/// of the two numerators, and with it the couplings and the signs of their rules.
#[test]
fn the_factor_of_a_group_contains_couplings_and_their_signs() {
    let request = amplitude(["e-", "e+"], ["mu-", "mu+"], 0, &["EA", "EB", "MA", "MB"]);
    let run = Run::default().threads(1);
    let grouping = Grouping::UpToScalar(GraphGroupingOptions::default());
    // The factor of the one group, and its value with the numerator that it keeps.
    let grouped = |model: &Arc<Model>| {
        let built = request
            .generate(Arc::clone(model), &run)
            .unwrap()
            .build(&NumeratorOptions::default(), &run)
            .unwrap()
            .group(&grouping, &run)
            .unwrap();
        let [diagram] = built.diagrams() else {
            panic!("{} groups", built.diagrams().len())
        };
        let factor = expressions::evaluate_overall_factor(diagram.overall_factor().as_view());
        (factor.expand(), value(diagram))
    };
    let model = version_1();
    let [with_a, with_b]: [Atom; 2] = values(&build(&model, &request, &run)).try_into().unwrap();
    let coupling = |name: &str| model.coupling(name).unwrap().expression.clone();
    let [a, b] = ["GC_A", "GC_B"].map(coupling);
    let ratio = &b * &b / &a / &a;
    let expected = (Atom::num(-1) - &ratio, (&with_a + &with_b).expand());
    assert_eq!(grouped(&model), expected);
    for writing in WRITINGS {
        assert_eq!(
            grouped(&same_model(&["MA"], writing)),
            expected,
            "{writing:?}"
        );
        // The opposite interaction with `a` turns the numerator that is kept and the ratio, so
        // only the graph with `a` changes its sign.
        let opposite = version_2(&["MA"], writing, Interaction::Opposite);
        let turned = (Atom::num(-1) + &ratio, (&with_b - &with_a).expand());
        assert_eq!(grouped(&opposite), turned, "{writing:?}");
    }
}

#[test]
fn dot_round_trips_keep_the_values() {
    let run = Run::default().threads(1);
    for (request, particle_first) in [
        (
            amplitude(["e-", "e+"], ["mu-", "mu+"], 0, &["EA", "MA"]),
            "MA",
        ),
        (amplitude(["a"], ["b"], 1, &["EA", "EB"]), "EB"),
        (amplitude(["a"], ["b"], 1, &["CA", "CB"]), "CB"),
        (
            cross_section(["e-", "e+"], ["mu-", "mu+"], 1, &["EA", "EB", "MA", "MB"]),
            "MB",
        ),
    ] {
        let expected = values(&build(&version_1(), &request, &run));
        for writing in WRITINGS {
            let model = same_model(&[particle_first], writing);
            for (diagram, expected) in build(&model, &request, &run).iter().zip(&expected) {
                let annotated = diagram.to_dot().unwrap();
                let short = diagram
                    .to_compact_dot_graph(&diagram.explicit_factors().unwrap())
                    .unwrap()
                    .debug_dot();
                assert!(!short.contains("num="), "{short}");
                for dot in [annotated, short] {
                    let read = DotDiagram::from_dot(Arc::clone(&model), &dot)
                        .unwrap()
                        .apply_feynman_rules()
                        .unwrap();
                    assert_eq!(value(&read), *expected, "{writing:?}\n{dot}");
                    // Nothing explicit is left once the rules are applied again.
                    let read = read.apply_feynman_rules().unwrap();
                    assert_eq!(value(&read), *expected, "{writing:?}\n{dot}");
                }
            }
        }
    }
}

#[test]
fn hand_written_graph() {
    let dot = r#"digraph mixing {
        ext [style=invis];
        ext -> v1 [particle="a"];
        v1 -> v2 [particle="e-"];
        v2 -> v1 [particle="e-"];
        v2 -> ext [particle="b"];
    }"#;
    let ruled = |model: Arc<Model>| {
        value(
            &DotDiagram::from_dot(model, dot)
                .unwrap()
                .apply_feynman_rules()
                .unwrap(),
        )
    };
    let expected = ruled(version_1());
    assert!(!expected.is_zero());
    for writing in WRITINGS {
        assert_eq!(ruled(same_model(&["EB"], writing)), expected, "{writing:?}");
    }
}

/// Both ends of a beam of `k` or `l` are of one kind, so its spin sum has no order. The sign is
/// that of the cycles to which the beams close the lines.
#[test]
fn beams_of_two_ghosts_that_are_their_own_antiparticles() {
    let model = self_conjugate_ghosts();
    for beams in [["k", "l"], ["l", "k"]] {
        // The two lines of c go from each beam to the other one: one cycle, one exchange.
        let request = cross_section(beams, ["c", "c~"], 1, &["K", "L"]);
        assert_eq!(weight(&model, &request), Atom::num(-1), "{beams:?}");
    }
}

/// The line between two external legs gives a factor of its own, which a request with symmetrized
/// external fermions leaves out.
#[test]
fn external_ghosts_that_are_their_own_antiparticles() {
    let model = self_conjugate_ghosts();
    let request = amplitude(["k", "l"], ["h"], 0, &["KL"]);
    assert_eq!(weight(&model, &request), Atom::num(-1));
    let symmetrized = request.with_symmetrize(Symmetrize::INITIAL | Symmetrize::EXTERNAL_FERMIONS);
    assert_eq!(weight(&model, &symmetrized), Atom::num(1));
}

#[test]
fn a_limit_of_fermion_loops_refuses_only_graphs_with_a_vertex_of_two_lines() {
    let model = with_other_rules(2);
    let run = Run::default().threads(1);
    let limited = |request: Request, loops: usize| {
        let topology = TopologyRules::new().with_self_loops(false);
        request.with_topology(topology.with_fermion_loops(loops..=loops))
    };
    // No graph of the first four requests can contain FOUR.
    for (request, graphs) in [
        (
            limited(amplitude(["e-", "e+"], ["a"], 0, &["EA", "FOUR"]), 0)
                .with_orders(Orders::new().exact("QED", 1)),
            Some(1),
        ),
        (
            limited(amplitude(["e-", "e+"], ["a", "a"], 0, &["EA", "FOUR"]), 0),
            Some(2),
        ),
        (
            limited(amplitude(["a"], ["a"], 1, &["EA", "MA", "FOUR"]), 1),
            Some(2),
        ),
        (
            limited(amplitude(["a"], ["a"], 1, &["EA", "MA", "FOUR"]), 0),
            Some(0),
        ),
        // The line of e and that of m meet at FOUR.
        (
            limited(amplitude(["a"], ["a"], 2, &["EA", "MA", "FOUR"]), 2),
            None,
        ),
        (
            limited(amplitude(["e-", "e+"], ["mu-", "mu+"], 0, &["FOUR"]), 0),
            None,
        ),
    ] {
        // A hook without an effect changes nothing.
        for request in [request.clone(), request.select(|_| true)] {
            assert!(request.explain(&model).is_ok(), "{request:?}");
            let counted = (request.count(Arc::clone(&model), &run))
                .map(|counts| counts.diagrams.to_string())
                .map_err(|error| error.to_string());
            let generated = (request.generate(Arc::clone(&model), &run))
                .map(|set| set.len().to_string())
                .map_err(|error| error.to_string());
            assert_eq!(generated, counted, "{request:?}");
            match (counted, graphs) {
                (Ok(counted), Some(graphs)) => assert_eq!(counted, graphs.to_string()),
                (Err(error), None) => {
                    for part in ["'FOUR'", "fermion loops", "more than two fermion legs"] {
                        assert!(error.contains(part), "{part}: {error}");
                    }
                }
                (counted, _) => panic!("{request:?}: {counted:?}"),
            }
        }
    }
}

#[test]
fn version_2_refuses_a_graph_whose_sign_is_not_defined() {
    let run = Run::default().threads(1);
    let version_1 = with_other_rules(1);
    let version_2 = with_other_rules(2);
    let four = amplitude(["e-", "mu-"], ["e-", "mu-"], 0, &["FOUR"]);
    let several = [r#""ONE_BAR""#, r#""ONE""#, "cross section always has"];
    let own = ["its own antiparticle", "'k'", "propagates or is a beam"];
    for (request, parts) in [
        // Two vertices with one leg, joined by a line, and on the two sides of a cut.
        (
            amplitude(["h", "a"], ["h", "a"], 0, &["ONE_BAR", "ONE"]),
            several,
        ),
        (
            cross_section(["e-"], ["h", "a"], 1, &["ONE_BAR", "ONE"]),
            several,
        ),
        // A fermion that is its own antiparticle, inside an open line, in a loop and outside.
        (
            amplitude(["e-", "h"], ["e-", "h"], 0, &["BAR_CHI", "CHI"]),
            ["vertex rule", "\"x\"", "its own antiparticle"],
        ),
        (
            amplitude(["h"], ["h"], 1, &["BAR_CHI", "CHI"]),
            ["vertex rule", "\"x\"", "its own antiparticle"],
        ),
        // The order of two self-conjugate legs does not matter for the refusal.
        (
            amplitude(["h"], ["h"], 1, &["CHI_CHI"]),
            [
                "vertex rule 'CHI_CHI'",
                r#"["x", "x"]"#,
                "its own antiparticle",
            ],
        ),
        (
            amplitude(["h"], ["h"], 1, &["CHI_CHI_TURNED"]),
            [
                "vertex rule 'CHI_CHI_TURNED'",
                r#"["x", "x"]"#,
                "its own antiparticle",
            ],
        ),
        // Two equal legs, whatever their coefficient, each rule in a graph of its own.
        (
            amplitude(["e-", "e-"], ["h"], 0, &["TWO"]),
            ["vertex rule 'TWO'", r#"["e-", "e-"]"#, "two equal legs"],
        ),
        (
            amplitude(["h"], ["e-", "e-"], 0, &["TWO_BAR"]),
            ["vertex rule 'TWO_BAR'", r#"["e+", "e+"]"#, "two equal legs"],
        ),
        (
            amplitude(["mu-", "mu-"], ["h"], 0, &["ANTISYMMETRIC"]),
            [
                "vertex rule 'ANTISYMMETRIC'",
                r#"["mu-", "mu-"]"#,
                "two equal legs",
            ],
        ),
        (
            amplitude(["e-", "e+"], ["e-", "e+"], 0, &["THREE"]),
            [
                "vertex rule 'THREE'",
                r#"["e+", "e-", "x"]"#,
                "its own antiparticle",
            ],
        ),
        (
            amplitude(["x"], ["e-", "h"], 0, &["BAR_CHI"]),
            [
                "vertex rule 'BAR_CHI'",
                r#"["e+", "x"]"#,
                "its own antiparticle",
            ],
        ),
        // A ghost that is its own antiparticle, as an internal line and as a beam.
        (amplitude(["c", "h"], ["c", "h"], 0, &["BAR_K", "K"]), own),
        (cross_section(["k"], ["c", "h"], 1, &["BAR_K", "K"]), own),
        // The factor of a graph with symmetrized external fermions does not order them.
        (
            (four.clone()).with_symmetrize(Symmetrize::INITIAL | Symmetrize::EXTERNAL_FERMIONS),
            [
                "vertex rule 'FOUR'",
                r#"["e+", "e-", "mu+", "mu-"]"#,
                "symmetrized",
            ],
        ),
        // The number of loops through a vertex with two lines is not limited.
        (
            (four.clone()).with_topology(TopologyRules::new().with_fermion_loops(0..=0)),
            [
                "vertex rule 'FOUR'",
                "fermion loops",
                "more than two fermion legs",
            ],
        ),
    ] {
        let refused = |what: &str, error: Option<GenerationError>| {
            let error = error.unwrap_or_else(|| panic!("{what} accepts {parts:?}"));
            let text = error.to_string();
            for part in parts {
                assert!(text.contains(part), "{what}, {part}: {text}");
            }
            matches!(
                error,
                GenerationError::UnsupportedAnticommutingLegs { .. }
                    | GenerationError::SeveralOddVertices { .. }
                    | GenerationError::UnsupportedSelfConjugateLine { .. }
                    | GenerationError::UnsupportedFermionLoopLimit { .. }
            )
        };
        // No numerator is built here. `route` needs the diagrams of `generate`, which refuses first.
        assert!(refused(
            "count",
            request.count(Arc::clone(&version_2), &run).err()
        ));
        assert!(refused(
            "generate",
            request.generate(Arc::clone(&version_2), &run).err(),
        ));
        let routed = (request.generate(Arc::clone(&version_2), &run))
            .and_then(|set| set.route(&NumeratorOptions::default(), &run));
        assert!(refused("route", routed.err()));

        // Version 1 keeps its behaviour, which never has these errors.
        for error in [
            request.count(Arc::clone(&version_1), &run).err(),
            request.generate(Arc::clone(&version_1), &run).err(),
        ] {
            assert!(!matches!(
                error,
                Some(
                    GenerationError::UnsupportedAnticommutingLegs { .. }
                        | GenerationError::SeveralOddVertices { .. }
                        | GenerationError::UnsupportedSelfConjugateLine { .. }
                        | GenerationError::UnsupportedFermionLoopLimit { .. }
                )
            ));
        }
    }
    // The order of a contact is not stated in version 1.
    assert!(matches!(
        four.generate(Arc::clone(&version_1), &run),
        Err(GenerationError::UnsupportedFermionBranching { .. })
    ));
    // The same model generates the graphs without these properties.
    for request in [
        four,
        // One vertex with one leg, and an external ghost that is its own antiparticle.
        amplitude(["e-"], ["h", "a"], 0, &["ONE"]),
        amplitude(["k"], ["c", "h"], 0, &["BAR_K"]),
        amplitude(["e-", "mu-"], ["h"], 0, &["HEAD_ON"]),
        // A limit of loops does not matter for rules with two fermion legs.
        amplitude(["e-", "mu-"], ["h"], 0, &["HEAD_ON", "MA"])
            .with_topology(TopologyRules::new().with_fermion_loops(0..=0)),
    ] {
        let counts = request.count(Arc::clone(&version_2), &run).unwrap();
        assert_eq!(counts.diagrams, 1_u32.into());
        assert_eq!(values(&build(&version_2, &request, &run)).len(), 1);
    }
    let request = amplitude(["e-", "e+"], ["mu-", "mu+"], 0, &["EA", "MA"]);
    assert_eq!(
        values(&build(&version_2, &request, &run)),
        values(&build(&version_1, &request, &run))
    );
}

/// The sign of a hand-written graph is the overall factor that its author states, so its
/// rules need no supported order.
#[test]
fn hand_written_graph_with_a_contact() {
    let dot = r#"digraph contact {
        overall_factor="-1";
        ext [style=invis];
        ext -> v1 [particle="e-"];
        ext -> v1 [particle="mu-"];
        v1 -> ext [particle="e-"];
        v1 -> ext [particle="mu-"];
        v1 [int_id="FOUR"];
    }"#;
    let ruled = |model: &Arc<Model>, dot: &str| {
        DotDiagram::from_dot(Arc::clone(model), dot)
            .unwrap()
            .apply_feynman_rules()
            .unwrap()
    };
    let version_1 = with_other_rules(1);
    let expected = value(&ruled(&version_1, dot));
    assert!(!expected.is_zero());
    let definition: Value = serde_json::from_str(&with_other_rules(2).to_json().unwrap()).unwrap();
    // Antiparticles, then particles, each kind as it stands in `particles`: e+ mu+ e- mu-.
    // This order keeps the value that a graph written by hand has in version 1.
    for (order, sign) in [([0, 2, 1, 3], 1), ([0, 1, 2, 3], -1), ([1, 0, 2, 3], 1)] {
        let mut definition = definition.clone();
        let rules = definition["vertex_rules"].as_array_mut().unwrap();
        let rule = (rules.iter_mut()).find(|rule| rule["name"] == "FOUR");
        rule.unwrap()["grassmann_order"] = json!(order);
        let model = read(&definition);
        let diagram = ruled(&model, dot);
        assert_eq!(value(&diagram), &expected * sign, "{order:?}");
        let short = diagram
            .to_compact_dot_graph(&diagram.explicit_factors().unwrap())
            .unwrap()
            .debug_dot();
        assert!(!short.contains("num="), "{short}");
        for text in [diagram.to_dot().unwrap(), short] {
            assert_eq!(value(&ruled(&model, &text)), value(&diagram), "{text}");
        }
    }
}

/// The order in which the Standard Model file is written in version 2.
#[derive(Clone, Copy)]
enum LegOrder {
    /// The antiparticle first, as version 1 reads it.
    ByKind,
    /// By the position in `particles`.
    Ascending,
}

/// The Standard Model file in version 2.
fn standard_model_version_2(definition: &Value, leg_order: LegOrder) -> Arc<Model> {
    let mut definition = definition.clone();
    definition["schema_version"] = json!(2);
    let particles = definition["particles"].take();
    let is_particle = |name: &Value| {
        let mut particles = particles.as_array().unwrap().iter();
        let particle = particles.find(|p| p["name"] == *name).unwrap();
        let anticommuting =
            particle["ghost_number"] != 0 || particle["spin"].as_i64().unwrap() % 2 == 0;
        anticommuting.then(|| particle["pdg_code"].as_i64().unwrap() > 0)
    };
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    let mut stated = 0;
    for rule in rules.iter_mut() {
        let mut legs = (rule["particles"].as_array().unwrap().iter())
            .enumerate()
            .filter_map(|(position, name)| Some((is_particle(name)?, position)))
            .collect::<Vec<_>>();
        if matches!(leg_order, LegOrder::ByKind) {
            legs.sort_unstable();
        }
        if !legs.is_empty() {
            assert_eq!(legs.len(), 2, "{rule}");
            rule["grassmann_order"] = json!([legs[0].1, legs[1].1]);
            stated += 1;
        }
    }
    assert_eq!((stated, rules.len()), (117, 163));
    definition["particles"] = particles;
    read(&definition)
}

/// The file has the same graphs in version 2 with the antiparticles first. With the order of the
/// positions, the rules in which the particle stands first get the opposite sign.
#[test]
fn standard_model_with_the_order_of_version_1() {
    let definition: Value =
        serde_json::from_str(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
    let old = read(&definition);
    let new = standard_model_version_2(&definition, LegOrder::ByKind);
    let negative = |model: &Arc<Model>| {
        (model.vertex_rules().iter())
            .filter(|rule| rule.coupling_sign(model).unwrap() < 0)
            .map(|rule| {
                let mut particles = rule.particles.iter();
                particles.any(|&id| model.particle_by_id(id).unwrap().is_ghost())
            })
            .collect::<Vec<_>>()
    };
    assert!(negative(&new).is_empty());
    // In 24 rules, all of ghosts, the particle stands first. The order of the positions is
    // therefore another model.
    let ascending = standard_model_version_2(&definition, LegOrder::Ascending);
    assert_eq!(negative(&ascending), [true; 24]);

    let run = Run::default().threads(1);
    let topology = TopologyRules::new().with_self_loops(false);
    let described = |model: &Arc<Model>, request: &Request| {
        (build(model, request, &run).iter())
            .map(|diagram| {
                (
                    diagram.numerator().unwrap().expression().clone(),
                    diagram.projector().expression().clone(),
                    diagram.overall_factor().clone(),
                    diagram
                        .to_compact_dot_graph(&diagram.explicit_factors().unwrap())
                        .unwrap()
                        .debug_dot(),
                )
            })
            .collect::<Vec<_>>()
    };
    for (request, count) in [
        (
            Process::new(["e-", "e+"], ["ve", "ve~"]).amplitude(Loops::total(0..=0)),
            3,
        ),
        (
            Process::new(["a"], ["Z"]).amplitude(Loops::total(1..=1)),
            15,
        ),
        (
            Process::new(["ta-"], ["vt", "W-"]).cross_section(Loops::forward(1..=1)),
            2,
        ),
        // Any massless particle of a QCD vertex may be in the cut, with a ghost also its
        // antiparticle. So the two graphs with a photon and a Z boson are one here, too.
        (
            (Process::new(["e-", "e+"], ["mu-", "mu+"]).cross_section(Loops::forward(1..=1)))
                .with_restrict(Restrict::new().only_particles(["e-", "mu-", "a", "Z"]))
                .with_orders(Orders::new().perturbative("QCD", 1))
                .with_cuts(Cuts::new().with_symmetrize_left_right(true)),
            3,
        ),
    ] {
        let request = request.with_topology(topology.clone());
        let expected = described(&old, &request);
        assert_eq!(expected.len(), count);
        assert_eq!(described(&new, &request), expected);
    }

    // A graph with one such rule, V_35 with the legs ghG, ghG~ and g.
    let request = Process::new(["ghG"], ["ghG", "g"]).amplitude(Loops::total(0..=0));
    let [expected, same, opposite] =
        [&old, &new, &ascending].map(|model| values(&build(model, &request, &run)));
    assert_eq!(expected.len(), 1);
    assert_eq!(same, expected);
    assert_eq!(opposite, [-&expected[0]]);

    // The mirror image of a loop of ghWp is a loop of ghWm, which the request excludes here.
    let request = (Process::new(["e-", "e+"], ["mu-", "mu+"]).cross_section(Loops::forward(2..=2)))
        .with_topology(topology)
        .with_restrict(Restrict::new().only_particles(["a", "e-", "mu-", "ghWp"]));
    let mirrored = (request.clone()).with_cuts(Cuts::new().with_symmetrize_left_right(true));
    let total = |request: &Request| {
        let counts = request.count(Arc::clone(&new), &run).unwrap();
        counts.physical_weight
    };
    assert_eq!(total(&mirrored), total(&request));
    let mut loops = 0;
    for diagram in build(&new, &mirrored, &run) {
        let names = (diagram.edges())
            .map(|(_, _, data)| new.particle_by_id(data.particle).unwrap().name.as_str())
            .collect::<BTreeSet<_>>();
        assert!(
            !names.contains("ghWm") && !names.contains("ghWm~"),
            "{names:?}"
        );
        loops += usize::from(names.contains("ghWp") || names.contains("ghWp~"));
    }
    // On either side of the cut.
    assert_eq!(loops, 2);
}
