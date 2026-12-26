//! The interaction-filter stage: serial and parallel runs agree, the CP
//! repair it skips is the identity there, and the reduced-skeleton edge
//! colors order as the texts they stand for.

use std::hash::BuildHasher;

use super::*;
use crate::GrassmannSignMode;

/// Names and DOT texts of the diagrams in order, the report and the groups.
fn fingerprint(result: &GenerationResult) -> (Vec<(String, String)>, GenerationReport, String) {
    (
        result
            .diagrams
            .iter()
            .map(|diagram| (diagram.name().to_owned(), diagram.to_dot().unwrap()))
            .collect(),
        result.report.clone(),
        format!("{:?}", result.groups),
    )
}

/// A fermion `f`, a photon `a` and one vertex `f~ f a`.
fn qed_model() -> Model {
    Model::from_json(
        r#"{
            "name":"toy_qed_stage_c",
            "restriction":null,
            "orders":[{"name":"QED","expansion_order":99,"hierarchy":1}],
            "parameters":[
                {"name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal",
                 "parameter_type":"real","value":[0.0,0.0],"expression":null}
            ],
            "particles":[
                {"pdg_code":1,"name":"f","antiname":"f~","spin":2,"color":1,
                 "mass":"ZERO","width":"ZERO","texname":"f","antitexname":"f~",
                 "charge":-1.0,"ghost_number":0,"lepton_number":1,"y_charge":0},
                {"pdg_code":-1,"name":"f~","antiname":"f","spin":2,"color":1,
                 "mass":"ZERO","width":"ZERO","texname":"f~","antitexname":"f",
                 "charge":1.0,"ghost_number":0,"lepton_number":-1,"y_charge":0},
                {"pdg_code":22,"name":"a","antiname":"a","spin":3,"color":1,
                 "mass":"ZERO","width":"ZERO","texname":"a","antitexname":"a",
                 "charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0}
            ],
            "propagators":[
                {"name":"f_prop","particle":"f","numerator":"PSlash(2,1)","denominator":"P^2"},
                {"name":"a_prop","particle":"a","numerator":"1","denominator":"P^2"}
            ],
            "lorentz_structures":[{
                "name":"FFV","spins":[2,2,3],"structure":"Gamma(3,2,1)"
            }],
            "couplings":[
                {"name":"GC_E","expression":"ee","orders":[["QED",1]],"value":null}
            ],
            "vertex_rules":[{
                "name":"V","particles":["f~","f","a"],
                "color_structures":["1"],
                "lorentz_structures":["FFV"],
                "couplings":[["GC_E"]]
            }]
        }"#,
    )
    .unwrap()
}

#[test]
fn parallel_amplitude_filters_match_the_serial_ones() {
    let model = Arc::new(Model::yang_mills());
    let process = Process::new(["g"], ["g"]);
    for mode in [GrassmannSignMode::Auto, GrassmannSignMode::Wick] {
        let options = GenerationOptions::default()
            .with_loop_count(2, 2)
            .unwrap()
            .projector(Atom::one())
            .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
            .grassmann_signs(mode);
        let serial = process
            .generate_diagrams(Arc::clone(&model), &options.clone().threads(1))
            .unwrap();
        assert!(serial.report.completed);
        assert!(serial.diagrams.len() > 5, "{}", serial.diagrams.len());
        let parallel = process
            .generate_diagrams(Arc::clone(&model), &options.threads(4))
            .unwrap();
        assert_eq!(fingerprint(&serial), fingerprint(&parallel), "{mode}");
    }
}

#[test]
fn parallel_cross_section_filters_match_the_serial_ones() {
    let model = Arc::new(qed_model());
    let process = Process::new([1_i64, -1], [22_i64, 22]);
    for left_right in [false, true] {
        let options = GenerationOptions::default()
            .with_loop_count(1, 2)
            .unwrap()
            .symmetrize_left_right(left_right);
        let serial = process
            .generate_cross_section(Arc::clone(&model), &options.clone().threads(1))
            .unwrap();
        assert!(serial.report.completed);
        assert!(!serial.diagrams.is_empty());
        let parallel = process
            .generate_cross_section(Arc::clone(&model), &options.threads(4))
            .unwrap();
        assert_eq!(
            fingerprint(&serial),
            fingerprint(&parallel),
            "left_right={left_right}"
        );
    }
}

#[test]
fn the_cp_repair_is_the_identity_without_left_right_symmetry() {
    // Charged currents (`u d~ W+`) are the vertices whose signature differs
    // from its CP conjugate: canonicalization without the left/right exchange
    // must keep every vertex on the signature of its rule.
    let model = Model::from_json(include_str!(
        "../../../feynkit-model/tests/fixtures/sm.json"
    ))
    .unwrap();
    let kept = ["a", "W+", "W-", "g", "u", "u~", "d", "d~"];
    let vetoed = model
        .particles()
        .iter()
        .map(|particle| particle.name.as_str())
        .filter(|name| !kept.contains(name))
        .map(ParticleSelector::from)
        .collect::<Vec<_>>();
    let process = Process::new([2_i64, -1], [24_i64]);
    let generator = Generator::new(Arc::new(model.clone()));
    for (generation_type, loops) in [
        (GenerationType::Amplitude, 1),
        (GenerationType::CrossSection, 2),
    ] {
        let options = GenerationOptions::default()
            .with_loop_count(0, loops)
            .unwrap()
            .with_graph_filter(GenerationFilter::ParticleVeto(vetoed.clone()))
            .resolve_selectors(&model)
            .unwrap();
        let resolved = ResolvedProcess::new(&model, &process, generation_type, &options).unwrap();
        let external_edges = resolved.external_edges(&model).unwrap();
        let signatures = InteractionSignatures::new(&model, &options).unwrap();
        let generation_signatures: Vec<_> = signatures.keys().cloned().collect();
        let topologies = Graph::generate(
            &external_edges,
            &generation_signatures,
            GenerationSettings::new().max_loops(loops),
        )
        .unwrap();
        let mut checked = 0;
        for topology in topologies.keys() {
            let assignments = generator
                .assign_interactions(topology, &signatures, &AssignmentBudget::unbounded())
                .unwrap();
            for (colored, _) in assignments {
                let canonical = resolved
                    .canonicalize_numerator_graph(&colored, &model, &NumeratorGrouping::None)
                    .unwrap();
                let repaired =
                    ResolvedProcess::repair_cp_interaction_rules(canonical.clone(), &model)
                        .unwrap();
                assert_eq!(repaired, canonical, "{generation_type:?}");
                checked += 1;
            }
        }
        assert!(checked > 10, "{generation_type:?}: {checked}");
    }
}

#[test]
fn skeleton_edge_colors_order_as_their_texts() {
    let names = [
        "", "a", "g", "M", "MT", "M | 2", "M | 10", "ZERO", "b~", "W+", "ghG~",
    ];
    let masses = [
        ("", 0),
        ("M", 2),
        ("M", 10),
        ("M", -1),
        ("M", 1),
        ("MT", 3),
        ("ZERO", 3),
        ("ZERO", 1),
        ("ZERO", -1),
        ("M", i64::MIN),
        ("M", i64::MAX),
    ];
    let colors = names
        .iter()
        .map(|name| (NumeratorCanonicalEdge::name(name), (*name).to_owned()))
        .chain(masses.iter().map(|(mass, spin)| {
            (
                NumeratorCanonicalEdge::mass_and_spin(mass, *spin),
                format!("{mass} | {spin}"),
            )
        }))
        .collect::<Vec<_>>();
    let hasher = std::collections::hash_map::RandomState::new();
    let mut equal_texts = 0;
    for (left, left_text) in &colors {
        assert!(left.text_bytes().eq(left_text.bytes()), "{left_text}");
        for (right, right_text) in &colors {
            assert_eq!(
                left.cmp(right),
                left_text.cmp(right_text),
                "{left_text} vs {right_text}"
            );
            assert_eq!(left == right, left_text == right_text);
            if left_text == right_text {
                assert_eq!(hasher.hash_one(left), hasher.hash_one(right));
                equal_texts += 1;
            }
        }
    }
    // Every color equals itself, and the names "M | 2" and "M | 10" equal
    // the mass-and-spin colors with those texts (in both orders).
    assert_eq!(equal_texts, colors.len() + 4);
}
