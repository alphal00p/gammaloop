//! Counterterm rules in a request.
//!
//! The model has the kind of a coupling order for the loops of its counterterms, and leaves them
//! out unless a request names this order. Each test compares it with the same model without the
//! counterterm rules, or with a version 1 copy that has the rules without `role`, `loop_order` and
//! `kind`, where the order is a coupling order like every other.

use std::collections::BTreeMap;
use std::sync::Arc;

use feynkit_generator::{
    Classes, CutAmplitude, Cuts, GenerationError, GenerationReport, GenerationType,
    GraphGroupingOptions, Grouping, Loops, Naming, NumeratorOptions, OmittedCounterterms, Orders,
    Process, Request, Restrict, Run, TopologyRules, unresolved_cut_content,
};
use feynkit_graph::{DiagramCut, DotDiagram, DotSetWriter, ExplicitFactors};
use feynkit_model::{Model, ModelError, ModelValidationError};
use serde_json::{Value, json};

const COUNTERTERMS: [&str; 4] = ["LINE", "PHOTON", "ONE", "TWO"];

/// The place of the counterterm rules among the vertex rules.
#[derive(Clone, Copy, Debug)]
enum Place {
    First,
    Last,
}

/// QED with electron and muon, and the counterterms of the electron line, the photon line and
/// the electron vertex. `TWO` has loop order 2 and the others 1, and only `PHOTON` carries `XI`.
fn definition(place: Place) -> Value {
    let sm = Model::standard_model();
    let leptons = ["e-", "mu-"].map(|name| sm.particle_id(name).unwrap());
    let qed = sm.qed_sector(leptons).unwrap();
    let mut definition: Value = serde_json::from_str(&qed.to_json().unwrap()).unwrap();
    definition["schema_version"] = json!(2);
    let mut rules = definition["vertex_rules"].take();
    let trees = rules.as_array_mut().unwrap();
    assert_eq!(trees.len(), 2);
    for rule in trees.iter_mut() {
        let electron = (rule["particles"].as_array().unwrap()).contains(&json!("e-"));
        rule["name"] = json!(if electron { "E" } else { "M" });
        rule["grassmann_order"] = json!([0, 1]);
    }
    let vector = trees[0]["lorentz_structures"][0].clone();
    let mut push = |list: &str, entry: Value| {
        definition[list].as_array_mut().unwrap().push(entry);
    };
    push(
        "orders",
        json!({"name": "XI", "expansion_order": 99, "hierarchy": 1}),
    );
    push(
        "orders",
        json!({"name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"}),
    );
    for (name, spins, structure) in [
        ("FF", [2, 2], "Identity(1,2)"),
        ("VV", [3, 3], "P(-1,1)*P(-1,1)*Metric(1,2) - P(1,1)*P(2,1)"),
    ] {
        let lorentz = json!({"name": name, "spins": spins, "structure": structure});
        push("lorentz_structures", lorentz);
    }
    let mut counterterms = Vec::new();
    for (name, particles, lorentz, qed, xi, loop_order) in [
        ("LINE", vec!["e+", "e-"], json!("FF"), 2, 0, 1),
        ("PHOTON", vec!["a", "a"], json!("VV"), 2, 1, 1),
        ("ONE", vec!["e+", "e-", "a"], vector.clone(), 3, 0, 1),
        ("TWO", vec!["e+", "e-", "a"], vector, 5, 0, 2),
    ] {
        let coupling = format!("GC_{name}");
        push(
            "couplings",
            json!({
                "name": coupling, "expression": format!("1𝑖*ee^{qed}"), "value": null,
                "orders": [["QED", qed], ["XI", xi], ["CT", loop_order]]
            }),
        );
        let mut rule = json!({
            "name": name, "particles": particles, "color_structures": ["1"],
            "lorentz_structures": [lorentz], "couplings": [[coupling]],
            "role": "ct_finite", "loop_order": loop_order
        });
        if name != "PHOTON" {
            rule["grassmann_order"] = json!([0, 1]);
        }
        counterterms.push(rule);
    }
    match place {
        Place::First => drop(trees.splice(0..0, counterterms)),
        Place::Last => trees.extend(counterterms),
    }
    definition["vertex_rules"] = rules;
    definition
}

fn read(definition: &Value) -> Arc<Model> {
    Arc::new(Model::from_json(&definition.to_string()).unwrap())
}

fn model() -> Arc<Model> {
    read(&definition(Place::Last))
}

/// [`model`] without its counterterm rules.
fn without_counterterms() -> Arc<Model> {
    let mut definition = definition(Place::Last);
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    rules.retain(|rule| rule["role"].is_null());
    read(&definition)
}

/// [`model`] in version 1, where nothing distinguishes the counterterm rules.
fn version_1() -> Arc<Model> {
    read(&in_version_1(definition(Place::Last)))
}

fn in_version_1(mut definition: Value) -> Value {
    definition["schema_version"] = json!(1);
    for list in ["orders", "vertex_rules"] {
        for entry in definition[list].as_array_mut().unwrap() {
            for key in ["kind", "role", "loop_order", "grassmann_order"] {
                entry.as_object_mut().unwrap().remove(key);
            }
        }
    }
    definition
}

/// The scattering of an electron and a muon, with corrections of the outer lines.
fn amplitude(loops: usize) -> Request {
    Process::new(["e-", "mu-"], ["e-", "mu-"])
        .amplitude(Loops::total(loops..=loops))
        .with_topology(TopologyRules::new().with_self_loops(false))
}

/// Muon pair production, with each side of the cut connected.
fn cross_section(forward: usize) -> Request {
    Process::new(["e-", "e+"], ["mu-", "mu+"])
        .cross_section(Loops::forward(forward..=forward))
        .with_topology(TopologyRules::new().with_self_loops(false))
        .with_cuts(cuts())
}

fn cuts() -> Cuts {
    Cuts::new().with_blobs(1..=1).with_spectators(0..=0)
}

/// `request` with bounds on the counterterms of each side of the cut.
fn per_side(request: Request, orders: Orders) -> Request {
    let amplitude = CutAmplitude {
        orders,
        ..CutAmplitude::default()
    };
    request.with_cuts(cuts().with_cut_amplitude(amplitude))
}

/// `request` with a bound on the vertices for two insertions into its graphs without a counterterm:
/// 2 vertices of an amplitude without a loop, and 4 of a cross section with one.
fn with_vertex_bound(request: Request) -> Request {
    let trees = match request.kind() {
        GenerationType::Amplitude => 2,
        GenerationType::CrossSection => 4,
    };
    let topology = request.topology().clone().with_max_vertices(trees + 2);
    request.with_topology(topology)
}

fn single_threaded() -> Run {
    Run::default().threads(1)
}

/// A diagram by its vertex rules, in the order of the vertices, and by its factors.
#[derive(Debug, PartialEq)]
struct Described {
    rules: Vec<String>,
    numerator: String,
    factor: String,
    cuts: Vec<DiagramCut>,
}

fn described(model: &Arc<Model>, request: &Request, run: &Run) -> Vec<Described> {
    let prepared = request.generate(Arc::clone(model), run).unwrap();
    let cuts: Vec<_> = prepared
        .iter()
        .map(|diagram| diagram.cuts().to_vec())
        .collect();
    let built = prepared.build(&NumeratorOptions::default(), run).unwrap();
    (built.iter().zip(cuts))
        .map(|(diagram, cuts)| Described {
            rules: (diagram.vertices())
                .map(|(_, vertex)| {
                    let rule = vertex.interaction.unwrap();
                    model.vertex_rule_by_id(rule).unwrap().name.clone()
                })
                .collect(),
            numerator: diagram.numerator().unwrap().expression().to_string(),
            factor: format!(
                "{} {} {}",
                diagram.numerator_prefactor().expression(),
                diagram.projector().expression(),
                diagram.overall_factor()
            ),
            cuts,
        })
        .collect()
}

/// How many diagrams have which counterterm rules.
fn contents(diagrams: &[Described]) -> BTreeMap<String, usize> {
    let mut contents = BTreeMap::new();
    for diagram in diagrams {
        let mut rules: Vec<_> = (diagram.rules.iter().map(String::as_str))
            .filter(|rule| COUNTERTERMS.contains(rule))
            .collect();
        rules.sort_unstable();
        *contents.entry(rules.join(" ")).or_default() += 1;
    }
    contents
}

fn orders(name: &str, power: usize) -> Orders {
    Orders::new().exact(name, power)
}

/// The rules in the report of the generation, which the counts and `explain` have too.
fn omitted(model: &Arc<Model>, request: &Request) -> Vec<String> {
    let run = single_threaded();
    let set = request.generate(Arc::clone(model), &run).unwrap();
    let omitted = set.report().omitted_counterterms.clone();
    let counts = request.count(Arc::clone(model), &run).unwrap();
    assert_eq!(counts.omitted_counterterms, omitted);
    let explained = request.explain(model).unwrap();
    let explained: Vec<_> = (explained.criteria.iter())
        .filter(|criterion| criterion.criterion == "counterterm rules")
        .map(|criterion| criterion.effective.clone())
        .collect();
    let expected: Vec<_> = omitted.iter().map(ToString::to_string).collect();
    assert_eq!(explained, expected);
    omitted.map_or_else(Vec::new, |omitted| {
        assert_eq!(omitted.order, "CT");
        omitted.rules
    })
}

#[test]
fn a_request_without_the_order_has_no_counterterms() {
    let without = without_counterterms();
    let select = |request: Request| request.select(|_| true);
    let hook = |request: Request| request.prune_dressings(|_| true);
    for place in [Place::First, Place::Last] {
        let model = read(&definition(place));
        for request in [
            amplitude(0),
            amplitude(1),
            cross_section(1),
            cross_section(2),
        ] {
            let runs = [Classes::None, Classes::Auto].map(|classes| {
                let run = single_threaded().classes(classes);
                let expected = described(&without, &request, &run);
                assert!(!expected.is_empty());
                assert_eq!(described(&model, &request, &run), expected, "{place:?}");
                let counts = |model| request.count(Arc::clone(model), &run).unwrap();
                let mut found = counts(&model);
                assert_eq!(found.omitted_counterterms.take().unwrap().rules.len(), 4);
                assert_eq!(found, counts(&without), "{place:?}");
                expected.len()
            });
            assert_eq!(runs[0], runs[1]);
            for request in [select(request.clone()), hook(request.clone())] {
                let run = single_threaded();
                assert_eq!(
                    described(&model, &request, &run),
                    described(&without, &request, &run)
                );
            }
            // The report differs by the counterterms alone, and no vertex bound is needed.
            let report = |model: &Arc<Model>| {
                let set = request.generate(Arc::clone(model), &single_threaded());
                set.unwrap().report().clone()
            };
            let mut found = report(&model);
            assert_eq!(found.omitted_counterterms.take().unwrap().rules.len(), 4);
            assert_eq!(found, report(&without));
            // Nor does the search follow the power of the order.
            let explained = |model: &Arc<Model>| {
                let mut plan = request.explain(model).unwrap();
                (plan.criteria).retain(|criterion| criterion.criterion != "counterterm rules");
                plan
            };
            let plan = explained(&model);
            assert_eq!(plan, explained(&without));
            let weight =
                (plan.criteria.iter()).find(|criterion| criterion.criterion.starts_with("weight"));
            assert_eq!(weight, None);
        }
    }
}

#[test]
fn grouping_does_not_see_the_counterterms() {
    let run = single_threaded();
    let groups = |model: &Arc<Model>| {
        let built = (cross_section(2).generate(Arc::clone(model), &run).unwrap())
            .build(&NumeratorOptions::default(), &run)
            .unwrap()
            .group(&Grouping::Identical(GraphGroupingOptions::default()), &run)
            .unwrap();
        (built.groups().iter())
            .map(|group| {
                (group.members.iter())
                    .map(|member| (member.source_diagram, member.ratio.to_string()))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let expected = groups(&without_counterterms());
    assert!(!expected.is_empty());
    assert_eq!(groups(&model()), expected);
}

/// A diagram with a counterterm is not grouped with one without it. The vertices `ONE` and `TWO`
/// are multiples of the tree vertex, so that one of the two diagrams would be left, with the factor
/// 1 + ... or its inverse. If it is the one of the tree rules, as with these rules at the end of
/// the model, nothing shows that a counterterm is in it.
#[test]
fn a_counterterm_does_not_become_a_factor() {
    let run = single_threaded();
    // The powers of `CT` in the diagrams of each group.
    let groups = |model: &Arc<Model>, request: &Request| {
        let prepared = request.generate(Arc::clone(model), &run).unwrap();
        let powers: Vec<_> = (prepared.iter())
            .map(|diagram| diagram.orders().get("CT").copied().unwrap_or(0))
            .collect();
        let grouping = Grouping::UpToScalar(GraphGroupingOptions::default());
        let grouped = (prepared.build(&NumeratorOptions::default(), &run).unwrap())
            .group(&grouping, &run)
            .unwrap();
        let mut groups = (grouped.groups().iter())
            .map(|group| {
                (group.members.iter())
                    .map(|member| powers[member.source_diagram])
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        groups.sort_unstable();
        groups
    };
    // Every order of the rules, and with a relation between the orders of two amplitudes too.
    let one = Orders::new().max("CT", 1);
    let requests = [one.clone(), one.squared_max("CT", 2)];
    let requests = requests.map(|orders| amplitude(0).with_orders(orders));
    // Counterterms of one power still form a group, here the vertex `ONE` on either side of the cut.
    // The groups are those of version 1, where nothing keeps two diagrams apart.
    let cut = cross_section(1).with_restrict(Restrict::new().exclude_vertices(["LINE"]));
    let alone = (cut.clone()).with_orders(Orders::new().squared_exact("CT", 1));
    assert_eq!(groups(&version_1(), &alone), [vec![1], vec![1], vec![1, 1]]);
    let sides = cut.with_orders(Orders::new().squared_max("CT", 1));
    let found = [Place::First, Place::Last].map(|place| {
        let model = read(&definition(place));
        let amplitudes = requests.each_ref().map(|request| groups(&model, request));
        (amplitudes, groups(&model, &sides))
    });
    let single = vec![vec![0], vec![1], vec![1], vec![1], vec![1]];
    let sides = vec![vec![0], vec![1], vec![1], vec![1, 1]];
    let expected = ([single.clone(), single], sides);
    assert_eq!(found, [expected.clone(), expected]);
    // With a loop, the numerators can agree after a change of the loop momentum too.
    let request = amplitude(1)
        .with_restrict(Restrict::new().exclude_vertices(["LINE", "PHOTON"]))
        .with_orders(Orders::new().max("CT", 1));
    let found = groups(&model(), &request);
    assert!(found.iter().any(|powers| powers[0] == 1));
    let one_power = |powers: &Vec<usize>| powers.iter().all(|power| *power == powers[0]);
    assert!(found.iter().all(one_power), "{found:?}");
}

/// A pole and a finite counterterm of one loop order stay two diagrams, and a factor between two
/// poles is the quotient of their coefficients.
#[test]
fn a_pole_does_not_become_a_factor() {
    let mut definition = definition(Place::Last);
    definition["regularization"] = json!({"epsilon": "eps"});
    let mut take = |list: &str, name: &str| {
        let entries = definition[list].as_array_mut().unwrap();
        let index = entries.iter().position(|entry| entry["name"] == name);
        entries.remove(index.unwrap())
    };
    let (coupling, rule) = (take("couplings", "GC_ONE"), take("vertex_rules", "ONE"));
    let counterterm = |rule: &Value| !rule["role"].is_null();
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    rules.retain(|rule| !counterterm(rule));
    for (name, pole, coefficient) in [
        ("FINITE", false, "3𝑖*ee^3"),
        ("POLE", true, "1𝑖*ee^3"),
        ("HALF", true, "1𝑖/2*ee^3"),
    ] {
        let (mut coupling, mut rule) = (coupling.clone(), rule.clone());
        coupling["name"] = json!(name);
        coupling["expression"] = json!(coefficient);
        if pole {
            coupling["expression"] = json!(format!("{coefficient}/eps"));
            coupling["laurent"] = json!({"variable": "eps", "terms": {"-1": coefficient}});
            rule["role"] = json!("ct_singular");
        }
        rule["name"] = json!(name);
        rule["couplings"] = json!([[name]]);
        for (list, entry) in [("couplings", coupling), ("vertex_rules", rule)] {
            definition[list].as_array_mut().unwrap().push(entry);
        }
    }
    let run = single_threaded();
    for fully_numerical_substitution in [false, true] {
        let grouped = |request: Request, diagrams: usize| {
            let built = (request.with_orders(orders("CT", 1)))
                .generate(read(&definition), &run)
                .unwrap()
                .build(&NumeratorOptions::default(), &run)
                .unwrap();
            assert_eq!(built.len(), diagrams);
            let grouping = Grouping::UpToScalar(GraphGroupingOptions {
                fully_numerical_substitution,
                ..Default::default()
            });
            let grouped = built.group(&grouping, &run).unwrap();
            let mut ratios: Vec<Vec<_>> = (grouped.groups().iter())
                .map(|group| {
                    (group.members.iter())
                        .map(|member| member.ratio.to_string())
                        .collect()
                })
                .collect();
            for group in &mut ratios {
                group.sort_unstable();
            }
            ratios.sort_unstable_by_key(Vec::len);
            ratios
        };
        let ratios = grouped(amplitude(0), 3);
        assert_eq!(ratios[0], ["1"]);
        assert!(
            ratios[1] == ["1", "2"] || ratios[1] == ["1", "1/2"],
            "{ratios:?}"
        );
        assert_eq!(ratios.len(), 2);
        // The counterterm is on one of the two sides of the cut: two finite ones, four poles.
        let ratios = grouped(cross_section(1), 6);
        assert!(ratios.iter().flatten().all(|ratio| !ratio.contains("eps")));
        assert_eq!(ratios.iter().map(Vec::len).collect::<Vec<_>>(), [2, 4]);
    }
}

#[test]
fn an_amplitude_with_counterterms() {
    let run = single_threaded();
    let (model, version_1) = (model(), version_1());
    // One vertex, one photon and two outer electron lines take the counterterms of loop order 1.
    let one = [("LINE", 2), ("ONE", 1), ("PHOTON", 1)];
    let two = [
        ("LINE LINE", 3),
        ("LINE ONE", 2),
        ("LINE PHOTON", 2),
        ("ONE PHOTON", 1),
        ("PHOTON PHOTON", 1),
        ("TWO", 1),
    ];
    let map = |entries: &[(&str, usize)]| -> BTreeMap<String, usize> {
        (entries.iter())
            .map(|(rules, count)| ((*rules).to_owned(), *count))
            .collect()
    };
    let up_to_one = map(&[&[("", 1)], &one[..]].concat());
    for (requested, expected) in [
        (orders("CT", 1), map(&one)),
        (orders("CT", 2), map(&two)),
        (Orders::new().max("CT", 1), up_to_one.clone()),
        // The sum of two amplitudes is 1 for a diagram without a counterterm and one with it.
        (Orders::new().squared_exact("CT", 1), up_to_one),
    ] {
        let request = amplitude(0).with_orders(requested.clone());
        for classes in [Classes::None, Classes::Auto] {
            let run = run.clone().classes(classes);
            let found = described(&model, &request, &run);
            assert_eq!(contents(&found), expected, "{requested:?}");
            let bounded = with_vertex_bound(request.clone());
            assert_eq!(
                found,
                described(&version_1, &bounded, &run),
                "{requested:?}"
            );
            assert_eq!(found, described(&model, &bounded, &run), "{requested:?}");
            let counted = request.count(Arc::clone(&model), &run).unwrap().diagrams;
            assert_eq!(counted, found.len().into());
        }
        assert_eq!(omitted(&model, &request), Vec::<String>::new());
    }

    // Without a maximum, a rule with two legs needs a bound on the vertices, as in version 1.
    let request = amplitude(0).with_orders(Orders::new().min("CT", 1));
    for model in [&model, &version_1] {
        assert!(matches!(
            request.generate(Arc::clone(model), &run),
            Err(GenerationError::Enumeration(_))
        ));
        let topology = request.topology().clone().with_max_vertices(3);
        let bounded = request.clone().with_topology(topology);
        assert_eq!(contents(&described(model, &bounded, &run)), {
            let mut expected = map(&one);
            expected.insert("TWO".to_owned(), 1);
            expected.extend(map(&[("LINE ONE", 2), ("ONE PHOTON", 1)]));
            expected.extend(map(&[("LINE TWO", 2), ("PHOTON TWO", 1)]));
            expected
        });
    }
}

#[test]
fn a_cross_section_with_counterterms() {
    let run = single_threaded();
    let (model, version_1) = (model(), version_1());
    // Each side has four places for a counterterm of loop order 1, as the amplitude above.
    let squared = Orders::new().squared_exact("CT", 1);
    for (request, expected) in [
        // The order of the forward graph, written in either table.
        (cross_section(1).with_orders(squared), 8),
        (cross_section(1).with_orders(orders("CT", 1)), 8),
        // The order of each side of the cut.
        (per_side(cross_section(1), orders("CT", 0)), 1),
        (per_side(cross_section(1), orders("CT", 1)), 4 * 4),
        (
            per_side(cross_section(1), Orders::new().max("CT", 1)),
            (1 + 4) * (1 + 4),
        ),
    ] {
        let found = described(&model, &request, &run);
        assert_eq!(found.len(), expected);
        assert!(found.iter().all(|diagram| diagram.cuts.len() == 1));
        let bounded = with_vertex_bound(request.clone());
        assert_eq!(found, described(&version_1, &bounded, &run));
        assert_eq!(omitted(&model, &request), Vec::<String>::new());
    }
}

/// Short DOT names the counterterms of a diagram and none of its tree rules, and gives the diagram
/// back. `LINE` and `PHOTON` are the only rules with their legs, and `ONE` and `TWO` have the legs
/// of a tree rule.
#[test]
fn short_dot_keeps_the_counterterms() {
    let run = single_threaded();
    let options = NumeratorOptions::default().with_naming(Naming::prefix("D"));
    for place in [Place::First, Place::Last] {
        let model = read(&definition(place));
        for (request, expected) in [
            (amplitude(0).with_orders(Orders::new().max("CT", 2)), 15),
            (cross_section(1).with_orders(orders("CT", 1)), 8),
        ] {
            let prepared = request.generate(Arc::clone(&model), &run).unwrap();
            let built = prepared.build(&options, &run).unwrap();
            assert_eq!(built.len(), expected);
            let rules = prepared.feynman_rules();
            let mut text = Vec::new();
            let mut writer = DotSetWriter::new(&mut text);
            for diagram in built.iter() {
                let explicit = rules.explicit_factors(diagram).unwrap();
                assert_eq!(explicit, ExplicitFactors::default());
                writer.write_compact(diagram, &explicit).unwrap();
            }
            writer.finish().unwrap();
            let text = String::from_utf8(text).unwrap();
            let imported = DotDiagram::from_dot_set(Arc::clone(&model), &text).unwrap();
            assert_eq!(imported.len(), expected);
            for (dot, diagram) in imported.iter().zip(built.iter()) {
                let short = diagram.to_compact_dot_graph(&ExplicitFactors::default());
                let short = short.unwrap().debug_dot();
                let names = (diagram.vertices())
                    .map(|(_, vertex)| {
                        let rule = model.vertex_rule_by_id(vertex.interaction.unwrap());
                        rule.unwrap().name.as_str()
                    })
                    .filter(|name| COUNTERTERMS.contains(name));
                assert_eq!(short.matches("int_id").count(), names.count(), "{short}");
                let read = rules.apply_feynman_rules_to_dot(dot).unwrap();
                assert_eq!(read.to_dot().unwrap(), diagram.to_dot().unwrap(), "{short}");
            }
        }
    }
}

/// The tree rules of [`definition`], and a massless scalar `chi` that couples to the electron in
/// two rules. Of these two, only the counterterm `CHI_TWO` of loop order 2, the last rule of the
/// model, has a power of `QED`, and no other rule has a power of `X`.
fn definition_with_chi() -> Value {
    let mut definition = definition(Place::Last);
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    rules.retain(|rule| rule["role"].is_null());
    let mut push = |list: &str, entry: Value| {
        definition[list].as_array_mut().unwrap().push(entry);
    };
    push(
        "particles",
        json!({
            "pdg_code": 9_000_001, "name": "chi", "antiname": "chi", "spin": 1, "color": 1,
            "mass": "ZERO", "width": "ZERO", "texname": "chi", "antitexname": "chi",
            "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0
        }),
    );
    push(
        "lorentz_structures",
        json!({"name": "FF_CHI", "spins": [2, 2, 1], "structure": "Identity(1,2)"}),
    );
    push(
        "orders",
        json!({"name": "X", "expansion_order": 99, "hierarchy": 1}),
    );
    for (name, orders) in [
        ("CHI", json!([["XI", 1]])),
        ("CHI_TWO", json!([["QED", 1], ["CT", 2], ["X", 1]])),
    ] {
        let coupling = format!("GC_{name}");
        push(
            "couplings",
            json!({"name": coupling, "expression": "1𝑖*ee", "value": null, "orders": orders}),
        );
        let mut rule = json!({
            "name": name, "particles": ["e+", "e-", "chi"], "color_structures": ["1"],
            "lorentz_structures": ["FF_CHI"], "couplings": [[coupling]], "grassmann_order": [0, 1]
        });
        if name == "CHI_TWO" {
            rule["role"] = json!("ct_finite");
            rule["loop_order"] = json!(2);
        }
        push("vertex_rules", rule);
    }
    definition
}

/// [`definition_with_chi`] without `CHI_TWO`.
fn without_chi_two() -> Arc<Model> {
    let mut definition = definition_with_chi();
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    assert_eq!(rules.pop().unwrap()["name"], "CHI_TWO");
    read(&definition)
}

/// A counterterm above the maximum of one side of a cut is in no diagram and changes no report,
/// although the forward graph may hold twice this maximum.
#[test]
fn a_rule_above_the_maximum_of_one_side_is_absent() {
    let (model, without) = (read(&definition_with_chi()), without_chi_two());
    let run = single_threaded();
    let unresolved = cross_section(2).with_orders(Orders::new().perturbative("QED", 1));
    let diagrams = |model: &Arc<Model>, power| {
        let request = per_side(unresolved.clone(), Orders::new().max("CT", power));
        assert_eq!(omitted(model, &request), Vec::<String>::new());
        let set = request.generate(Arc::clone(model), &run).unwrap();
        (described(model, &request, &run), set.report().clone())
    };
    let expected = diagrams(&without, 1);
    assert!(!expected.0.is_empty());
    assert_eq!(diagrams(&model, 1), expected);
    assert!(diagrams(&model, 2).0.len() > expected.0.len());
}

/// The unresolved particles are those of the model without counterterms, whether the request leaves
/// a counterterm out, excludes it or asks for it, so that its diagrams are cut like the loop
/// diagrams that it belongs to. Here `chi` couples to the perturbative order in a counterterm alone.
#[test]
fn the_unresolved_particles_do_not_depend_on_the_request_for_counterterms() {
    let (model, without) = (read(&definition_with_chi()), without_chi_two());
    let run = single_threaded();
    let unresolved = cross_section(2).with_orders(Orders::new().perturbative("QED", 1));
    let content = |model: &Arc<Model>, request: &Request| {
        unresolved_cut_content(model, request).unwrap().unwrap()
    };
    let chi = model.particle_id("chi").unwrap();
    // The diagrams without a hook and with two that keep everything, and their count.
    let found = |model: &Arc<Model>, request: &Request| {
        let diagrams = described(model, request, &run);
        for request in [
            request.clone().select(|_| true),
            request.clone().prune_dressings(|_| true),
        ] {
            assert_eq!(described(model, &request, &run), diagrams);
        }
        let counts = request.count(Arc::clone(model), &run).unwrap();
        assert_eq!(counts.diagrams, diagrams.len().into());
        diagrams
    };
    let expected = found(&without, &unresolved);
    let tree = content(&without, &unresolved);
    assert_eq!(expected.len(), 28);
    assert!(!tree.particles.contains(&chi));

    let asked = per_side(unresolved.clone(), Orders::new().max("CT", 2));
    let vetoed = |request: &Request| {
        let restrict = Restrict::new().exclude_vertices(["CHI_TWO"]);
        request.clone().with_restrict(restrict)
    };
    for request in [
        unresolved.clone(),
        per_side(unresolved.clone(), orders("CT", 0)),
        vetoed(&asked),
        (asked.clone()).with_restrict(Restrict::new().only_vertices(["E", "M", "CHI"])),
        (asked.clone()).with_orders(Orders::new().squared_max("X", 0)),
        per_side(unresolved.clone(), Orders::new().max("CT", 2).max("X", 0)),
    ] {
        assert_eq!(found(&model, &request), expected);
        assert_eq!(content(&model, &request), tree);
    }

    // On one side of the cut, `chi` joins `CHI` and the counterterm, in 2 orders: at the vertex of
    // the photon, on one of the two electron legs, or between these legs and an electron loop.
    assert_eq!(found(&model, &asked).len(), 28 + 2 * 2 * 4);
    assert_eq!(content(&model, &asked), tree);
    let prepared = asked.generate(Arc::clone(&model), &run).unwrap();
    let built = prepared.build(&NumeratorOptions::default(), &run).unwrap();
    for diagram in built.iter() {
        assert!(!diagram.cuts().is_empty());
        for cut in diagram.cuts() {
            assert!(!diagram.cut_particles(cut).unwrap().contains(&chi));
        }
    }

    // Every other rule counts, also if the request excludes it. This is the same rule in version 1.
    // `chi` on the cut adds 4 diagrams: on each side of it, one of the two electron legs emits `chi`.
    let ordinary = read(&in_version_1(definition_with_chi()));
    let vetoed = vetoed(&unresolved);
    assert_eq!(found(&ordinary, &vetoed).len(), 28 + 2 * 2);
    assert!(content(&ordinary, &vetoed).particles.contains(&chi));
}

/// The text of a cross section bounds each side of the cut, and its squared form the whole.
#[test]
fn the_text_of_a_request_names_the_order() {
    let model = model();
    let run = single_threaded();
    let found = |kind, text: &str| {
        let request = Request::parse(&model, kind, text, None).unwrap();
        let request = match kind {
            GenerationType::Amplitude => request,
            GenerationType::CrossSection => {
                let amplitude = request.cuts().amplitude.clone();
                request.with_cuts(cuts().with_cut_amplitude(amplitude))
            }
        };
        let topology = TopologyRules::new().with_self_loops(false);
        described(&model, &request.with_topology(topology), &run)
    };
    for (orders, amplitude, cross_section) in [
        ("", 1, 1),
        ("CT==0", 1, 1),
        ("CT==1", 4, 16),
        ("CT^2==1", 5, 8),
    ] {
        let text = format!("e- mu- > e- mu- {orders} [{{0}}]");
        let diagrams = found(GenerationType::Amplitude, &text);
        assert_eq!(diagrams.len(), amplitude, "{text}");
        let text = format!("e- e+ > mu- mu+ {orders} [{{{{1}}}}]");
        let diagrams = found(GenerationType::CrossSection, &text);
        assert_eq!(diagrams.len(), cross_section, "{text}");
    }
    // An order of the request itself is the squared form of the text.
    let plain = cross_section(1).with_orders(orders("CT", 1));
    let text = "e- e+ > mu- mu+ CT^2==1 [{{1}}]";
    assert_eq!(
        described(&model, &plain, &run),
        found(GenerationType::CrossSection, text)
    );
}

/// The text finds an order without regard to case, so that another order would stand for the
/// counterterms, or they for it. Such a model is refused.
#[test]
fn the_text_of_a_request_names_one_order() {
    let model = Model::phi4();
    let mut definition: Value = serde_json::from_str(&model.to_json().unwrap()).unwrap();
    let tree = model.orders()[0].name.clone();
    definition["schema_version"] = json!(2);
    let parse = |text: &str, definition: &Value| {
        let model = Model::from_json(&definition.to_string())?;
        let request = Request::parse(&model, GenerationType::Amplitude, text, None).unwrap();
        Ok::<_, ModelError>(request.orders().clone())
    };
    let text = format!("phi phi > phi phi {tree}==1 [{{0}}]");
    assert_eq!(parse(&text, &definition).unwrap(), orders(&tree, 1));

    let name = tree.to_ascii_lowercase();
    assert_ne!(name, tree);
    for (kind, first) in [
        ("loop_counterterm", true),
        ("loop_counterterm", false),
        ("coupling", true),
        ("coupling", false),
    ] {
        let mut definition = definition.clone();
        let order = json!({"name": name, "expansion_order": 99, "hierarchy": 1, "kind": kind});
        let list = definition["orders"].as_array_mut().unwrap();
        list.insert(if first { 0 } else { list.len() }, order);
        let parsed = parse(&text, &definition);
        if kind == "coupling" {
            // As ever: the text means the first one.
            let expected = if first { &name } else { &tree };
            assert_eq!(parsed.unwrap(), orders(expected, 1));
            continue;
        }
        let Err(ModelError::Validation(error)) = parsed else {
            panic!("{parsed:?}");
        };
        assert_eq!(
            error,
            ModelValidationError::CountertermOrderCase {
                counterterms: name.clone(),
                other: tree.clone(),
            }
        );
    }
}

/// `explain` finds that no diagram has the degrees of a request if a bound names an order that no
/// rule carries, in a model with counterterms as in one without.
#[test]
fn explain_finds_impossible_degrees() {
    let mut definition: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    let list = definition["orders"].as_array_mut().unwrap();
    list.push(json!({"name": "X", "expansion_order": 99, "hierarchy": 1}));
    let version_1 = read(&definition);
    definition["schema_version"] = json!(2);
    definition["orders"][1]["kind"] = json!("loop_counterterm");
    let version_2 = read(&definition);
    // Six legs and no loop take two vertices of four legs.
    let request = Process::new(["phi"; 3], ["phi"; 3])
        .amplitude(Loops::total(0..=0))
        .with_topology(TopologyRules::new().with_max_vertices(1))
        .with_orders(orders("X", 0));
    for model in [&version_1, &version_2] {
        let report = request.explain(model).unwrap();
        assert_eq!(report.empty_partitions.len(), 1, "{report:?}");
        assert!(report.infeasible.is_some());
        let found = request.generate(Arc::clone(model), &single_threaded());
        assert!(found.unwrap().is_empty());
    }
}

/// The exchange of the two sides maps every rule to one of the same loop order.
#[test]
fn left_right_symmetrization_with_counterterms() {
    let run = single_threaded();
    let request = cross_section(1).with_orders(Orders::new().squared_exact("CT", 1));
    let symmetrized = request
        .clone()
        .with_cuts(cuts().with_symmetrize_left_right(true));
    let halves = described(&model(), &symmetrized, &run);
    assert_eq!(halves.len(), 4);
    let bounded = with_vertex_bound(symmetrized);
    assert_eq!(halves, described(&version_1(), &bounded, &run));
}

/// A version 1 definition with a counterterm of loop order 1 for each of its rules, which has the
/// same legs and structures: in version 1, in version 2, and in version 2 without counterterms.
fn with_counterterms(mut version_1: Value) -> [Arc<Model>; 3] {
    let mut trees = version_1.clone();
    trees["schema_version"] = json!(2);
    let particles = version_1["particles"].as_array().unwrap().clone();
    for rule in trees["vertex_rules"].as_array_mut().unwrap() {
        let mut order: Vec<_> = (rule["particles"].as_array().unwrap().iter().enumerate())
            .filter_map(|(position, name)| {
                let particle = particles.iter().find(|particle| particle["name"] == *name);
                let particle = particle.unwrap();
                let anticommuting = [2, -1].contains(&particle["spin"].as_i64().unwrap());
                anticommuting.then(|| (particle["pdg_code"].as_i64().unwrap() > 0, position))
            })
            .collect();
        order.sort_unstable();
        if !order.is_empty() {
            let order: Vec<_> = order.into_iter().map(|(_, position)| position).collect();
            rule["grassmann_order"] = json!(order);
        }
    }
    let mut version_2 = trees.clone();
    for (definition, stated) in [(&mut version_1, false), (&mut version_2, true)] {
        let mut order = json!({"name": "CT", "expansion_order": 99, "hierarchy": 1});
        if stated {
            order["kind"] = json!("loop_counterterm");
        }
        definition["orders"].as_array_mut().unwrap().push(order);
        for coupling in definition["couplings"].as_array().unwrap().clone() {
            let mut coupling = coupling;
            coupling["name"] = json!(format!("CT_{}", coupling["name"].as_str().unwrap()));
            coupling["orders"]
                .as_array_mut()
                .unwrap()
                .push(json!(["CT", 1]));
            definition["couplings"]
                .as_array_mut()
                .unwrap()
                .push(coupling);
        }
        for mut rule in definition["vertex_rules"].as_array().unwrap().clone() {
            rule["name"] = json!(format!("CT_{}", rule["name"].as_str().unwrap()));
            let entries = (rule["couplings"].as_array_mut().unwrap().iter_mut())
                .flat_map(|row| row.as_array_mut().unwrap());
            for entry in entries.filter(|entry| !entry.is_null()) {
                *entry = json!(format!("CT_{}", entry.as_str().unwrap()));
            }
            if stated {
                rule["role"] = json!("ct_finite");
                rule["loop_order"] = json!(1);
            }
            definition["vertex_rules"]
                .as_array_mut()
                .unwrap()
                .push(rule);
        }
    }
    [version_1, version_2, trees].map(|definition| read(&definition))
}

/// The two rules of the charged current of the electron, which are conjugate to each other.
fn charged_currents() -> Value {
    let sm = Model::standard_model().to_json().unwrap();
    let mut definition: Value = serde_json::from_str(&sm).unwrap();
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    let kept = [json!(["ve~", "e-", "W+"]), json!(["e+", "ve", "W-"])];
    rules.retain(|rule| kept.contains(&rule["particles"]));
    assert_eq!(rules.len(), 2);
    definition
}

fn charged_scattering() -> Request {
    Process::new(["ve", "e+"], ["ve", "e+"])
        .cross_section(Loops::forward(1..=1))
        .with_topology(TopologyRules::new().with_self_loops(false))
}

/// The exchange of the two sides maps a counterterm to that of the conjugate rule.
#[test]
fn left_right_symmetrization_with_conjugate_counterterms() {
    let [version_1, version_2, trees] = with_counterterms(charged_currents());
    let run = single_threaded();
    let request = charged_scattering();
    // Two spellings of the tree rules with a coupling each: one of the two states the power 0.
    let mut stated: Value = serde_json::from_str(&version_2.to_json().unwrap()).unwrap();
    let rule = &mut stated["vertex_rules"][0];
    let shared = rule["couplings"][0][0].take();
    rule["couplings"][0][0] = json!("GC_OWN");
    let couplings = stated["couplings"].as_array_mut().unwrap();
    let shared = couplings.iter().find(|coupling| coupling["name"] == shared);
    let mut own = shared.unwrap().clone();
    own["name"] = json!("GC_OWN");
    couplings.push(own);
    let absent = read(&stated);
    let couplings = stated["couplings"].as_array_mut().unwrap();
    let orders = couplings.last_mut().unwrap()["orders"].as_array_mut();
    orders.unwrap().push(json!(["CT", 0]));
    let stated = read(&stated);

    let mut counts = Vec::new();
    for symmetrize in [true, false] {
        let cuts = cuts().with_symmetrize_left_right(symmetrize);
        let request = request.clone().with_cuts(cuts);
        let default = described(&version_2, &request, &run);
        assert_eq!(default, described(&trees, &request, &run));
        for request in [
            request.clone(),
            request
                .clone()
                .with_orders(Orders::new().squared_exact("CT", 1)),
        ] {
            assert_eq!(
                described(&stated, &request, &run),
                described(&absent, &request, &run)
            );
        }
        let asked = request.with_orders(Orders::new().squared_exact("CT", 1));
        let found = described(&version_2, &asked, &run);
        assert_eq!(found, described(&version_1, &asked, &run));
        counts.push([default.len(), found.len()]);
    }
    assert_eq!(counts, [[1, 2], [1, 4]]);
}

/// The conjugate of a pole is a pole, though the finite counterterm has the same legs and orders.
#[test]
fn left_right_symmetrization_keeps_the_role() {
    let [_, finite, _] = with_counterterms(charged_currents());
    let mut both: Value = serde_json::from_str(&finite.to_json().unwrap()).unwrap();
    both["regularization"] = json!({"epsilon": "eps"});
    let renamed = |name: &Value| json!(name.as_str().unwrap().replace("CT_", "POLE_"));
    let counterterm = |entry: &Value| entry["name"].as_str().unwrap().starts_with("CT_");
    for mut coupling in both["couplings"].as_array().unwrap().clone() {
        if counterterm(&coupling) {
            let coefficient = coupling["expression"].as_str().unwrap().to_owned();
            coupling["name"] = renamed(&coupling["name"]);
            coupling["expression"] = json!(format!("({coefficient})/eps"));
            coupling["laurent"] = json!({"variable": "eps", "terms": {"-1": coefficient}});
            coupling["value"] = Value::Null;
            both["couplings"].as_array_mut().unwrap().push(coupling);
        }
    }
    let mut poles = both.clone();
    for mut rule in both["vertex_rules"].as_array().unwrap().clone() {
        if counterterm(&rule) {
            rule["name"] = renamed(&rule["name"]);
            rule["role"] = json!("ct_singular");
            for row in rule["couplings"].as_array_mut().unwrap() {
                for entry in row.as_array_mut().unwrap() {
                    *entry = renamed(entry);
                }
            }
            both["vertex_rules"].as_array_mut().unwrap().push(rule);
        }
    }
    poles["vertex_rules"] = both["vertex_rules"].clone();
    let rules = poles["vertex_rules"].as_array_mut().unwrap();
    rules.retain(|rule| !counterterm(rule));

    let run = single_threaded();
    for (symmetrize, count) in [(true, 2), (false, 4)] {
        let request = charged_scattering()
            .with_cuts(cuts().with_symmetrize_left_right(symmetrize))
            .with_orders(Orders::new().squared_exact("CT", 1));
        let rules = |model: &Arc<Model>| {
            let diagrams = described(model, &request, &run);
            let mut rules: Vec<_> = diagrams.into_iter().map(|diagram| diagram.rules).collect();
            rules.sort_unstable();
            rules
        };
        let (finite, poles) = (rules(&finite), rules(&read(&poles)));
        assert_eq!([finite.len(), poles.len()], [count; 2]);
        // `CT_` comes before `POLE_`, but a tree rule can be the first of a diagram.
        let mut expected = [finite, poles].concat();
        expected.sort_unstable();
        assert_eq!(rules(&read(&both)), expected);
    }
    // Two of the four vertices are counterterms, each finite or a pole: 24 diagrams. The mirror
    // image of a diagram is another one, but for the 4 with the same role in mirrored places.
    for (symmetrize, count) in [(true, 14), (false, 24)] {
        let request = charged_scattering()
            .with_cuts(cuts().with_symmetrize_left_right(symmetrize))
            .with_orders(Orders::new().squared_exact("CT", 2));
        assert_eq!(described(&read(&both), &request, &run).len(), count);
    }
}

/// An order asks for no counterterm if a tree rule has it too, even one that a selection excludes.
#[test]
fn an_order_of_a_tree_rule_is_accepted() {
    let sm = Model::standard_model().to_json().unwrap();
    let mut definition: Value = serde_json::from_str(&sm).unwrap();
    let rules = definition["vertex_rules"].as_array_mut().unwrap();
    let kept = [json!(["u~", "u", "a"]), json!(["u~", "u", "g"])];
    rules.retain(|rule| kept.contains(&rule["particles"]));
    let [photon, _] = rules.as_slice() else {
        panic!("{rules:?}");
    };
    let restrict = Restrict::new().only_vertices([photon["name"].as_str().unwrap().to_owned()]);
    let [_, version_2, trees] = with_counterterms(definition);
    let request = Process::new(["u", "u~"], ["u", "u~"])
        .amplitude(Loops::total(0..=0))
        .with_restrict(restrict)
        .with_orders(Orders::new().max("QCD", 2));
    let run = single_threaded();
    let found = described(&version_2, &request, &run);
    assert_eq!(found.len(), 2);
    assert_eq!(found, described(&trees, &request, &run));
}

/// Gluons, a quark and ghosts, with a counterterm for every vertex.
#[test]
fn counterterms_of_a_coloured_model() {
    let sm = Model::standard_model();
    let qcd = sm.qcd_sector([sm.particle_id("d").unwrap()]).unwrap();
    let definition = serde_json::from_str(&qcd.to_json().unwrap()).unwrap();
    let [version_1, version_2, trees] = with_counterterms(definition);
    let run = single_threaded();
    for (outgoing, loops) in [(vec!["g", "g"], 0), (vec!["g"], 1)] {
        let request = Process::new(["g"].repeat(outgoing.len()), outgoing)
            .amplitude(Loops::total(loops..=loops))
            .with_topology(TopologyRules::new().with_self_loops(false));
        let default = described(&version_2, &request, &run);
        assert!(!default.is_empty());
        assert_eq!(default, described(&trees, &request, &run));
        let asked = request.with_orders(orders("CT", 1));
        let found = described(&version_2, &asked, &run);
        assert!(found.len() > default.len());
        assert_eq!(found, described(&version_1, &asked, &run));
    }
}

#[test]
fn the_left_out_rules_are_reported() {
    let model = model();
    let request = amplitude(0);
    assert_eq!(omitted(&model, &request), COUNTERTERMS);
    // Not the rules that the request excludes itself.
    let restrict = |restrict: Restrict| request.clone().with_restrict(restrict);
    let excluded = restrict(Restrict::new().exclude_vertices(["ONE", "M"]));
    let excluded = excluded.with_topology(TopologyRules::new());
    assert_eq!(omitted(&model, &excluded), ["LINE", "PHOTON", "TWO"]);
    let bounded = request.clone().with_orders(Orders::new().max("QED", 2));
    assert_eq!(omitted(&model, &bounded), ["LINE", "PHOTON"]);
    // The sum of two amplitudes and each side of a cut bound a single rule as well.
    let sum = request
        .clone()
        .with_orders(Orders::new().squared_max("QED", 4));
    assert_eq!(omitted(&model, &sum), ["LINE", "PHOTON", "ONE"]);
    let side = per_side(cross_section(1), orders("QED", 2));
    assert_eq!(omitted(&model, &side), ["LINE", "PHOTON"]);
    // Nothing is left out by a request that names the order, or of a model without such rules.
    let none = Vec::<String>::new();
    let zero = request.clone().with_orders(orders("CT", 0));
    assert_eq!(omitted(&model, &zero), none);
    assert_eq!(omitted(&without_counterterms(), &request), none);
    let trees = restrict(Restrict::new().only_vertices(["E", "M"]));
    assert_eq!(omitted(&model, &trees), none);
    // Nor of a model whose counterterms are zero and removed.
    let mut definition = definition(Place::Last);
    for coupling in definition["couplings"].as_array_mut().unwrap() {
        if COUNTERTERMS.contains(&coupling["name"].as_str().unwrap().trim_start_matches("GC_")) {
            coupling["value"] = json!([0.0, 0.0]);
        }
    }
    let mut simplified = Model::from_json(&definition.to_string()).unwrap();
    simplified.simplify_zero_values().unwrap();
    assert!(simplified.loop_counterterm_order().is_some());
    assert_eq!(omitted(&Arc::new(simplified), &request), none);

    // The entry is in the file of a report only if there are such rules.
    for (request, stored) in [(&request, true), (&zero, false)] {
        let set = (request.generate(Arc::clone(&model), &single_threaded())).unwrap();
        let value = serde_json::to_value(set.report()).unwrap();
        assert_eq!(value.get("omitted_counterterms").is_some(), stored);
        let report: GenerationReport = serde_json::from_value(value).unwrap();
        assert_eq!(report, *set.report());
    }
}

fn refusal(request: &Request) -> GenerationError {
    let model = model();
    // Such a request can still be stored.
    request.validate_in(&model).unwrap();
    let error = request.generate(Arc::clone(&model), &single_threaded());
    let error = error.unwrap_err();
    let run = single_threaded();
    let others = [
        request.count(Arc::clone(&model), &run).unwrap_err(),
        request.explain(&model).unwrap_err(),
    ];
    for other in others {
        assert_eq!(other.to_string(), error.to_string());
    }
    error
}

fn accepted(request: &Request) -> usize {
    described(&model(), request, &single_threaded()).len()
}

#[test]
fn a_selection_of_left_out_rules_is_refused() {
    let select = |rules: &[&'static str], orders: Orders| {
        amplitude(0)
            .with_restrict(Restrict::new().only_vertices(rules.iter().copied()))
            .with_orders(orders)
    };
    let error = refusal(&select(&["E", "M", "ONE", "PHOTON"], Orders::new()));
    let GenerationError::SelectedCountertermsLeftOut { omitted: found } = &error else {
        panic!("{error}");
    };
    assert_eq!(
        *found,
        OmittedCounterterms {
            order: "CT".to_owned(),
            rules: vec!["PHOTON".to_owned(), "ONE".to_owned()],
        }
    );
    let text = error.to_string();
    for part in ["'PHOTON', 'ONE'", "power of 'CT'", "to 0", "role \"tree\""] {
        assert!(text.contains(part), "{text}");
    }

    let rules = ["E", "M", "ONE", "PHOTON"];
    assert_eq!(accepted(&select(&rules, orders("CT", 1))), 2);
    assert_eq!(accepted(&select(&rules, orders("CT", 0))), 1);
    let trees = Restrict::new().only_vertices(["E", "M"]);
    assert_eq!(accepted(&amplitude(0).with_restrict(trees)), 1);
    let exclude = Restrict::new().exclude_vertices(["ONE"]);
    assert_eq!(accepted(&amplitude(0).with_restrict(exclude.clone())), 1);
    // A rule that the request excludes itself is not asked for, whatever excludes it.
    let both = exclude.only_vertices(["E", "M", "ONE"]);
    assert_eq!(accepted(&amplitude(0).with_restrict(both)), 1);
    let whole = select(&["E", "M", "ONE"], Orders::new().max("QED", 2));
    let sum = select(&["E", "M", "TWO"], Orders::new().squared_max("QED", 4));
    let side = per_side(cross_section(1), orders("QED", 2))
        .with_restrict(Restrict::new().only_vertices(["E", "M", "ONE"]));
    for request in [whole, sum, side] {
        assert_eq!(accepted(&request), 1, "{request:?}");
        assert_eq!(omitted(&model(), &request), Vec::<String>::new());
    }
}

#[test]
fn an_order_of_left_out_rules_alone_is_refused() {
    let with = |orders| amplitude(0).with_orders(orders);
    let cross_section = cross_section(1);
    for request in [
        with(orders("XI", 1)),
        with(Orders::new().max("XI", 2)),
        with(Orders::new().min("XI", 1)),
        with(Orders::new().squared_exact("XI", 1)),
        per_side(cross_section.clone(), orders("XI", 1)),
        cross_section
            .clone()
            .with_orders(Orders::new().perturbative("XI", 1)),
    ] {
        let error = refusal(&request);
        let GenerationError::OrderOfOmittedCounterterms { name, omitted } = &error else {
            panic!("{error}");
        };
        assert_eq!((name.as_str(), omitted.order.as_str()), ("XI", "CT"));
        assert_eq!(omitted.rules, ["PHOTON"]);
        let text = error.to_string();
        for part in ["'XI'", "'PHOTON'", "power of 'CT'", "to 0"] {
            assert!(text.contains(part), "{text}");
        }
    }
    assert_eq!(accepted(&with(orders("XI", 0))), 1);
    // The maximum 0 in one table asks for no rule, whatever the other says.
    let both = cross_section.with_orders(orders("XI", 0).squared_max("XI", 2));
    assert_eq!(accepted(&both), 1);
    assert_eq!(accepted(&with(orders("XI", 1).exact("CT", 1))), 1);
    // `PHOTON` alone has the order, and does not fit below the maximum of another one.
    assert_eq!(accepted(&with(Orders::new().max("XI", 2).max("QED", 1))), 0);
    // A request that excludes it by its name or by a list of other rules does not ask for it.
    for restrict in [
        Restrict::new().only_vertices(["E", "M"]),
        Restrict::new().exclude_vertices(["PHOTON"]),
    ] {
        let request = with(Orders::new().max("XI", 2)).with_restrict(restrict.clone());
        assert_eq!(accepted(&request), 1);
        assert!(!omitted(&model(), &request).contains(&"PHOTON".to_owned()));
        let request = with(orders("XI", 1)).with_restrict(restrict);
        assert_eq!(accepted(&request), 0);
    }
    // The answer to an explicit 0 is no diagram.
    let nothing = with(orders("XI", 1).exact("CT", 0));
    let set = nothing.generate(model(), &single_threaded()).unwrap();
    assert!(set.is_empty());
}

/// Such a request is not valid for the model, so that the command line refuses it too for an import
/// of graphs.
#[test]
fn the_order_is_not_a_perturbative_one() {
    let model = model();
    let perturbative = Orders::new().perturbative("CT", 1);
    for orders in [
        perturbative.clone(),
        Orders::new().perturbative("CT", 0),
        perturbative.clone().perturbative("QED", 1),
        perturbative.squared_exact("CT", 1),
    ] {
        let request = cross_section(1).with_orders(orders);
        for error in [
            request.validate_in(&model).unwrap_err(),
            request.explain(&model).unwrap_err(),
        ] {
            assert!(
                matches!(&error, GenerationError::PerturbativeCountertermOrder { order } if order == "CT"),
                "{error}"
            );
        }
    }
}
