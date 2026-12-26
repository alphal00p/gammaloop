//! The generation of two-loop Standard-Model classes for GammaLoop's UV forest
//! under the BMHV scheme with bookkeeping B\*: the graph counts, and the per-loop
//! ratio of the units.
//!
//! Three order-2 classes of the one-family model: `B B` (ghost number 0),
//! `B gh_B` and `gh_W L Lbar` (ghost number 1: the breaking vertex `Delta_1`,
//! chiral fermion lines, closed chiral loops). Every graph is generated in
//! process by `feynkit-generator` at component level (one written particle
//! per leg), from the frozen order-2 insertion model
//! `resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json`
//! (provenance in `provenance.json` of the same directory).
//!
//! The graphs of order 2: two-loop graphs of `S_0` (with exactly one `Delta_1`
//! at ghost number 1), and one-loop graphs with exactly one order-1 vertex of
//! the forest form: `DeltaS^(1)` (`ct_finite`). `deltaS^(1)` is never a vertex
//! (it is the in-place child of the forest), and the bookkeeping-A insertions
//! `b_d deltaS^(1)`, `b_d DeltaS^(1)` (role `breaking`, loop order 1) are not
//! B\* vertices. The frozen store of the oracle has no `E*^(1)` (zero in the
//! Standard Model) and no `hatDelta*^(1)` entry, so the one-loop ghost-1 graphs
//! with a `hatDelta*^(1)` vertex are not counted here.
//!
//! The generator's options are those of the package's own route
//! (`hepkit_graphs.generation_options` at format version 2): `loops`, total
//! loop order, `role_counts = {breaking: (g, g)}`, split Lorentz spaces, the
//! Wick sign in the class leg order, one-particle irreducible, self loops
//! allowed, no self-energy, tadpole or snail filter; the projector is `1`
//! (amputated legs with open indices; the BMHV admission refuses a projector
//! with tensor structure).
//!
//! Units. GammaLoop's keys carry its per-loop factor `c` in place of the
//! Minkowski MS-bar one `m`, once per loop; the ratio `m/c` is computed from
//! the run's Vakint settings ([`loop_ratio`]). The per-loop factor is never
//! fitted at one loop: that gives the wrong sign at every even `L`.

use std::{
    collections::BTreeMap,
    sync::Arc,
};

use feynkit_generator::{
    GenerationFilter, GenerationOptions, GrassmannSignMode, LorentzSpaces, Process, VertexSelector,
};
use feynkit_graph::FeynmanDiagram;
use feynkit_model::VertexRole;
use gammalooprs::{
    initialisation::test_initialise,
    model::Model,
    uv::{
        bmhv_order1::loop_ratio,
        settings::VakintSettings,
    },
};
use symbolica::{
    atom::{Atom, AtomCore},
};

const MODEL: &str =
    include_str!("resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json");
const COUNTS: &str = include_str!("resources/uv_bmhv/sm_slice/counts.json");

/// A leg class of the slice: its fields in the report's leg order and its
/// ghost number.
struct Class {
    name: &'static str,
    fields: &'static [&'static str],
    ghost: usize,
}

const CLASSES: [Class; 3] = [
    Class {
        name: "B B",
        fields: &["B", "B"],
        ghost: 0,
    },
    Class {
        name: "B gh_B",
        fields: &["B", "gh_B"],
        ghost: 1,
    },
    Class {
        name: "gh_W L Lbar",
        fields: &["gh_W", "L", "Lbar"],
        ghost: 1,
    },
];

/// The two kinds of order-2 graph: two loops of `S_0` (`bare`), or one loop
/// with one order-1 vertex (`insertion`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    Bare,
    Insertion,
}

impl Part {
    fn loops(self) -> usize {
        match self {
            Part::Bare => 2,
            Part::Insertion => 1,
        }
    }

    /// The total loop order of the graphs.
    fn order(self) -> usize {
        match self {
            Part::Bare | Part::Insertion => 2,
        }
    }
}

/// Which vertex rules of loop order >= 1 a graph may hold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Allow {
    /// The B\* forest form: `DeltaS^(1)` only.
    Bstar,
    /// The counting option `forest`: every rule of loop order >= 1 except `deltaS^(1)`, the
    /// bookkeeping-A insertions included (a stand-in for `hatDelta*^(1)` there).
    PackageForest,
}

/// The written particles and rules of the model file (its reverse map).
struct Written {
    /// particle -> (field, PDG code)
    particles: BTreeMap<String, (String, i64)>,
    /// rule -> (role, loop order)
    rules: BTreeMap<String, (String, u64)>,
}

fn written() -> Written {
    let data: serde_json::Value = serde_json::from_str(MODEL).expect("the model file is JSON");
    let reverse = &data["extensions"]["hepkit_renorm"]["reverse_map"]["particles"];
    let particles = reverse
        .as_object()
        .expect("the reverse map of the particles")
        .iter()
        .map(|(name, record)| {
            (
                name.clone(),
                (
                    record["field"].as_str().unwrap().to_owned(),
                    record["pdg_code"].as_i64().unwrap(),
                ),
            )
        })
        .collect();
    let rules = data["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|rule| {
            (
                rule["name"].as_str().unwrap().to_owned(),
                (
                    rule["role"].as_str().unwrap_or("tree").to_owned(),
                    rule["loop_order"].as_u64().unwrap_or(0),
                ),
            )
        })
        .collect();
    Written { particles, rules }
}

fn model() -> Model {
    Model::from_json(MODEL).expect("the insertion model loads")
}

/// Every choice of written particles for the fields of a class, in leg
/// order (`hepkit_graphs.component_tuples`).
fn component_tuples(written: &Written, fields: &[&str]) -> Vec<Vec<String>> {
    let mut tuples = vec![Vec::new()];
    for field in fields {
        let names: Vec<&String> = written
            .particles
            .iter()
            .filter(|(_, (f, _))| f == field)
            .map(|(name, _)| name)
            .collect();
        assert!(!names.is_empty(), "no written particle of field {field}");
        tuples = tuples
            .into_iter()
            .flat_map(|tuple| {
                names.iter().map(move |name| {
                    let mut next = tuple.clone();
                    next.push((*name).clone());
                    next
                })
            })
            .collect();
    }
    tuples
}

/// The process of a component tuple and the Wick-sign leg order
/// (`hepkit_graphs._process`): a leg of an antiparticle (negative PDG code)
/// is the outgoing particle.
fn process(written: &Written, tuple: &[String]) -> (Process, Vec<usize>) {
    let mut incoming = Vec::new();
    let mut outgoing = Vec::new();
    for (position, name) in tuple.iter().enumerate() {
        let (_, pdg) = written.particles[name];
        if pdg < 0 {
            outgoing.push((position, -pdg));
        } else {
            incoming.push((position, pdg));
        }
    }
    let order: Vec<(usize, i64)> = incoming.iter().chain(outgoing.iter()).copied().collect();
    // External index i is leg position order[i].0; the leg order lists the
    // external indices by leg position.
    let mut leg_order: Vec<usize> = (0..order.len()).collect();
    leg_order.sort_by_key(|i| order[*i].0);
    (
        Process::new(
            incoming.iter().map(|(_, pdg)| *pdg),
            outgoing.iter().map(|(_, pdg)| *pdg),
        ),
        leg_order,
    )
}

fn vetoed(written: &Written, part: Part, allow: Allow) -> Vec<VertexSelector> {
    written
        .rules
        .iter()
        .filter(|(_, (role, loop_order))| {
            *loop_order >= 1
                && match (part, allow) {
                    (Part::Bare, _) => true,
                    (Part::Insertion, Allow::Bstar) => role != "ct_finite",
                    (Part::Insertion, Allow::PackageForest) => role == "ct_singular",
                }
        })
        .map(|(name, _)| VertexSelector::Name(name.clone()))
        .collect()
}

fn options(
    written: &Written,
    class: &Class,
    part: Part,
    allow: Allow,
    leg_order: Vec<usize>,
    spaces: LorentzSpaces,
) -> GenerationOptions {
    GenerationOptions::default()
        .with_loop_count(part.loops(), part.loops())
        .unwrap()
        .allow_self_loops(true)
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .with_graph_filter(GenerationFilter::TotalLoopOrderRange((
            part.order(),
            part.order(),
        )))
        .with_graph_filter(GenerationFilter::RoleCounts(BTreeMap::from([(
            VertexRole::Breaking,
            (class.ghost, Some(class.ghost)),
        )])))
        .with_graph_filter(GenerationFilter::VertexVeto(vetoed(written, part, allow)))
        .lorentz_spaces(spaces)
        .grassmann_signs(GrassmannSignMode::Wick)
        .grassmann_leg_order(leg_order)
        .projector(Atom::one())
        .threads(1)
}

/// The diagrams of one component tuple and part.
fn generate(
    written: &Written,
    model: &Model,
    class: &Class,
    tuple: &[String],
    part: Part,
    allow: Allow,
) -> Vec<FeynmanDiagram> {
    generate_in(
        written,
        model,
        class,
        tuple,
        part,
        allow,
        LorentzSpaces::Split,
    )
}

/// [`generate`] with the Lorentz spaces of the generator chosen.
fn generate_in(
    written: &Written,
    model: &Model,
    class: &Class,
    tuple: &[String],
    part: Part,
    allow: Allow,
    spaces: LorentzSpaces,
) -> Vec<FeynmanDiagram> {
    let (process, leg_order) = process(written, tuple);
    process
        .generate_diagrams(
            Arc::new(model.clone()),
            &options(written, class, part, allow, leg_order, spaces),
        )
        .unwrap_or_else(|error| panic!("generation of {} {tuple:?}: {error}", class.name))
        .diagrams
}

fn rustred() -> VakintSettings {
    let n_cores = std::env::var("SM_SLICE_VAKINT_CORES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(1);
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        n_cores,
        ..Default::default()
    }
}

/// (vi) The graph count of every class, component tuple and part equals the
/// package enumerator's at component level (`counts.json`, provenance
/// inside), with the package's option `forest` for the insertion part; the
/// slice's own B\* insertion set is recorded beside it.
#[test]
fn sm_slice_graph_counts() {
    test_initialise().unwrap();
    let written = written();
    let model = model();
    let counts: serde_json::Value = serde_json::from_str(COUNTS).unwrap();
    for class in &CLASSES {
        for (part, allow, key) in [
            (Part::Bare, Allow::Bstar, "bare"),
            (
                Part::Insertion,
                Allow::PackageForest,
                "insertion_package_forest",
            ),
            (Part::Insertion, Allow::Bstar, "insertion_bstar"),
        ] {
            let expected = &counts["classes"][class.name][key];
            let mut total = 0;
            for tuple in component_tuples(&written, class.fields) {
                let n = generate(&written, &model, class, &tuple, part, allow).len();
                total += n;
                if let Some(per_tuple) = expected["per_tuple"].get(tuple.join(" ")) {
                    assert_eq!(
                        n as u64,
                        per_tuple.as_u64().unwrap(),
                        "{} {key} {tuple:?}",
                        class.name
                    );
                }
            }
            assert_eq!(
                total as u64,
                expected["total"].as_u64().unwrap(),
                "{} {key}",
                class.name
            );
        }
    }
}

/// The per-loop ratio of the slice's runs is a pure number: `m` and `c` carry the same `1/(16
/// pi^2)` (a ratio with a `pi` or an `i` left would mean that one of the two factors is not the
/// per-loop factor).
#[test]
fn sm_slice_loop_ratio_is_a_number() {
    let ratio = loop_ratio(&rustred());
    assert!(
        ratio.get_all_symbols(true).is_empty(),
        "the per-loop ratio {ratio} holds a symbol"
    );
    assert!(!ratio.is_zero());
}

