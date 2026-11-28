//! Regressions of defects that the published FeynKit integration fixed, re-expressed against
//! the staged generator.
//!
//! The integration fixed these defects in `Generator::generate`, which the staged port removes.
//! Each test asserts main's expectation on the staged pipeline, so a failure means the staged
//! generator shares the defect.

use std::ops::RangeInclusive;

use feynkit_graph::expressions::evaluate_overall_factor;
use symbolica::function;

use super::tests::{fermion_model, scalar_cross_section_process, scalar_model, standard_model};
use super::*;
use crate::{
    CutAmplitude, Cuts, Grouping, Loops, Naming, NumeratorOptions, Orders, Range, Restrict, Run,
    Selection, Symmetrize, TopologyRules, VertexSelector,
};

fn run() -> Run {
    Run::default().threads(1)
}

fn build(request: &Request, model: &Arc<Model>) -> BuiltDiagramSet {
    let run = run();
    request
        .generate(Arc::clone(model), &run)
        .unwrap()
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("GL")),
            &run,
        )
        .unwrap()
}

fn weight(set: &BuiltDiagramSet) -> Atom {
    set.diagrams().iter().fold(Atom::num(0), |sum, diagram| {
        sum + evaluate_overall_factor(diagram.overall_factor().as_view())
    })
}

fn cut_edge_sets(diagram: &FeynmanDiagram) -> BTreeSet<BTreeSet<EdgeId>> {
    diagram
        .cuts()
        .iter()
        .map(|cut| cut.cut.iter().map(|half_edge| half_edge.edge).collect())
        .collect()
}

fn identities(set: &BuiltDiagramSet) -> BTreeMap<String, DiagramId> {
    set.diagrams()
        .iter()
        .map(|diagram| (diagram.name().unwrap().to_owned(), diagram.id().unwrap()))
        .collect()
}

// ----- Forced cuts keep the unforced names, ids and selections.

fn forced_cut_naming_case(loops: usize, max_vertices: usize, min_cuts: usize) {
    let model = Arc::new(scalar_model());
    let request = scalar_cross_section_process()
        .cross_section(Loops::forward(loops..=loops))
        .with_topology(TopologyRules::new().with_max_vertices(max_vertices));
    let unforced = build(&request, &model);
    // Force a cut of a diagram preceded by one lacking that cut-edge set, so
    // that renaming the surviving diagrams by position would shift it.
    let (target, requested) = unforced
        .diagrams()
        .iter()
        .enumerate()
        .find_map(|(index, target)| {
            let cuts = cut_edge_sets(target);
            if cuts.len() < min_cuts {
                return None;
            }
            cuts.into_iter().find_map(|requested| {
                unforced.diagrams()[..index]
                    .iter()
                    .any(|earlier| !cut_edge_sets(earlier).contains(&requested))
                    .then_some((target, requested))
            })
        })
        .expect("fixture must prune a diagram named before the forced-cut target");
    let target_name = target.name().unwrap().to_owned();
    let survivors = unforced
        .diagrams()
        .iter()
        .filter(|diagram| cut_edge_sets(diagram).contains(&requested))
        .map(|diagram| diagram.name().unwrap().to_owned())
        .collect::<BTreeSet<_>>();
    let forced_selection = Selection::new().with_forced_cuts([requested.clone()]);
    let forced = unforced.select(&forced_selection, &run()).unwrap();
    assert!(forced.len() < unforced.len());
    assert_eq!(
        identities(&forced).into_keys().collect::<BTreeSet<_>>(),
        survivors,
        "forced cuts must keep the unforced names"
    );
    for diagram in forced.diagrams() {
        assert!(
            cut_edge_sets(diagram).iter().all(|cut| *cut == requested),
            "a forced survivor keeps only the requested cut"
        );
    }
    let survivor = forced
        .diagrams()
        .iter()
        .find(|diagram| diagram.name() == Some(target_name.as_str()))
        .unwrap();
    let survivor_id = survivor.id().unwrap();
    let target_id = target.id().unwrap();
    // The stack accepts the original and the cut-restricted ID of a survivor.
    for (label, selection) in [
        (
            "name",
            forced_selection.clone().select_names([target_name.clone()]),
        ),
        (
            "original id",
            forced_selection.clone().select_ids([target_id]),
        ),
        (
            "restricted id",
            forced_selection.clone().select_ids([survivor_id]),
        ),
    ] {
        let selected = unforced
            .select(&selection, &run())
            .unwrap_or_else(|error| panic!("{loops} loops, select by {label}: {error}"));
        assert_eq!(
            identities(&selected).into_keys().collect::<Vec<_>>(),
            vec![target_name.clone()],
            "{loops} loops, select by {label}"
        );
    }
    let mut remaining = survivors;
    remaining.remove(&target_name);
    for (label, selection) in [
        (
            "name",
            forced_selection.clone().veto_names([target_name.clone()]),
        ),
        (
            "original id",
            forced_selection.clone().veto_ids([target_id]),
        ),
        (
            "restricted id",
            forced_selection.clone().veto_ids([survivor_id]),
        ),
    ] {
        let vetoed = unforced
            .select(&selection, &run())
            .unwrap_or_else(|error| panic!("{loops} loops, veto by {label}: {error}"));
        assert_eq!(
            identities(&vetoed).into_keys().collect::<BTreeSet<_>>(),
            remaining,
            "{loops} loops, veto by {label}"
        );
    }
}

#[test]
fn forced_cuts_preserve_unforced_one_loop_names_and_ids() {
    forced_cut_naming_case(1, 4, 1);
}

#[test]
fn forced_cuts_preserve_unforced_two_loop_names_ids_and_selections() {
    forced_cut_naming_case(2, 6, 2);
}

// ----- Symmetrized amplitude orbits carry their permutation multiplicity.

fn amplitude_weight(
    model: &Arc<Model>,
    process: &Process,
    loops: RangeInclusive<usize>,
    symmetrize: Symmetrize,
) -> (usize, Atom) {
    let request = process
        .clone()
        .amplitude(Loops::total(loops))
        .with_symmetrize(symmetrize);
    let built = build(&request, model);
    (built.len(), weight(&built))
}

#[test]
fn symmetrized_amplitude_orbits_carry_their_permutation_multiplicity() {
    let model = Arc::new(Model::qed());
    let process = Process::new(["a", "a"], ["e-", "e+"]);
    // The t- and u-channel exchanges form one orbit of the photon swap.
    let (count, weight) = amplitude_weight(&model, &process, 0..=0, Symmetrize::INITIAL);
    assert_eq!(count, 1);
    assert_eq!(weight, Atom::num(2));
}

#[test]
fn symmetrized_amplitude_weights_sum_to_the_labelled_weights() {
    // Symmetrized external fermions drop the ordering sign, which differs
    // between the labelled diagrams of one orbit; compare without it there.
    let ordering_sign = function!(
        FACTOR_HEADS.external_fermion_ordering_sign,
        Atom::var(symbol!("x_"))
    )
    .to_pattern();
    let qed = Arc::new(Model::qed());
    let cases = [
        (
            Arc::new(Model::phi4()),
            Process::new(["phi", "phi"], ["phi", "phi"]),
            2,
            false,
        ),
        (
            Arc::clone(&qed),
            Process::new(["a", "a"], ["e-", "e+"]),
            1,
            false,
        ),
        (
            Arc::clone(&qed),
            Process::new(["e-", "e-"], ["e-", "e-", "a", "a"]),
            0,
            false,
        ),
        (
            Arc::clone(&qed),
            Process::new(["e-", "e-"], ["e-", "e-", "a", "a"]),
            0,
            true,
        ),
    ];
    for (model, process, loops, fermions) in cases {
        let labelled_symmetrize = Symmetrize {
            external_fermions: fermions,
            ..Symmetrize::default()
        };
        let weights = |symmetrize: Symmetrize| {
            let request = process
                .clone()
                .amplitude(Loops::total(0..=loops))
                .with_symmetrize(symmetrize);
            let built = build(&request, &model);
            let raw = built.diagrams().iter().fold(Atom::num(0), |sum, diagram| {
                sum + diagram.overall_factor().clone()
            });
            let raw = if fermions {
                raw.replace(ordering_sign.clone())
                    .with(Atom::num(1).to_pattern())
            } else {
                raw
            };
            (built.len(), evaluate_overall_factor(raw.as_view()).expand())
        };
        let (labelled_count, labelled) = weights(labelled_symmetrize);
        for (initial, final_state) in [(true, false), (false, true), (true, true)] {
            let (count, symmetrized) = weights(Symmetrize {
                initial,
                final_state,
                external_fermions: fermions,
                left_right: false,
            });
            assert!(count <= labelled_count);
            assert_eq!(
                symmetrized, labelled,
                "{process:?} up to {loops} loops, fermions={fermions}, initial={initial}, final={final_state}"
            );
        }
    }
}

#[test]
fn external_orbits_merge_mixed_cubic_rules_only_when_the_states_permit() {
    let mut definition = serde_json::to_value(Model::phi3()).unwrap();
    let mut rule_b = definition["vertex_rules"][0].clone();
    rule_b["name"] = "V_B".into();
    definition["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .push(rule_b);
    let model = Arc::new(Model::from_json(&definition.to_string()).unwrap());
    let rule_a = model.vertex_rule_id("V_SCALAR").unwrap();
    let process = Process::new(["phi", "phi"], ["phi", "phi"]);
    let inventory = |symmetrize: bool| {
        let request = process
            .clone()
            .amplitude(Loops::total(0..=0))
            .with_symmetrize(Symmetrize {
                initial: symmetrize,
                final_state: symmetrize,
                external_fermions: false,
                left_right: false,
            });
        let built = build(&request, &model);
        let mut orbits = BTreeMap::<usize, (usize, Atom)>::new();
        for diagram in built.diagrams() {
            assert_eq!(diagram.vertices().count(), 2);
            let mut a_vertices = diagram
                .vertices()
                .filter(|(_, vertex)| vertex.interaction == Some(rule_a));
            let Some((vertex_a, _)) = a_vertices.next() else {
                continue;
            };
            if a_vertices.next().is_some() {
                continue;
            }
            let incoming_at_a = diagram
                .edges()
                .filter(|(_, endpoints, edge)| {
                    edge.external
                        .as_ref()
                        .is_some_and(|leg| leg.state == ExternalState::Incoming)
                        && (endpoints.source == Some(vertex_a)
                            || endpoints.target == Some(vertex_a))
                })
                .count();
            let (count, weight) = orbits.entry(incoming_at_a).or_insert((0, Atom::num(0)));
            *count += 1;
            *weight += evaluate_overall_factor(diagram.overall_factor().as_view());
        }
        orbits
    };
    let labelled = inventory(false);
    let symmetrized = inventory(true);
    for (incoming_at_a, labelled_count) in [(0, 1), (1, 4), (2, 1)] {
        assert_eq!(labelled[&incoming_at_a].0, labelled_count);
        assert_eq!(
            symmetrized[&incoming_at_a].0, 1,
            "incoming legs at A: {incoming_at_a}"
        );
        assert_eq!(symmetrized[&incoming_at_a].1, labelled[&incoming_at_a].1);
    }
}

// ----- Spectators counted as on main; vacuum and empty final states.

/// A phi^3 forward graph on external nodes `in0, in1, out0, out1` (0..4)
/// followed by the interaction vertices that `edges` references.
fn scalar_forward_graph(model: &Model, edges: &[(usize, usize)]) -> GeneratedGraph {
    let particle = model.particle_id_by_pdg(25).unwrap();
    let rule = model.vertex_rules()[0].name.clone();
    let rule = model.vertex_rule_id(&rule).unwrap();
    let mut graph = super::tests::Graph::new();
    let states = [
        ExternalState::Incoming,
        ExternalState::Incoming,
        ExternalState::Outgoing,
        ExternalState::Outgoing,
    ];
    for (index, state) in states.into_iter().enumerate() {
        graph.add_node(super::tests::ColoredNode::External(ExternalNode {
            index,
            state,
            particle,
        }));
    }
    let node_count = edges.iter().flat_map(|&(a, b)| [a, b]).max().unwrap() + 1;
    for _ in 4..node_count {
        graph.add_node(super::tests::ColoredNode::Interaction(rule));
    }
    for &(source, target) in edges {
        graph.add_edge(source, target, false, particle).unwrap();
    }
    graph.build()
}

#[test]
fn spectator_ranges_do_not_filter_physical_cuts_as_on_main() {
    let model = scalar_model();
    // in0 -> a -> {c, d}, in1 -> c, c - d - e, e -> {out0, out1}.
    let one_sided = scalar_forward_graph(
        &model,
        &[
            (0, 4),
            (1, 5),
            (4, 5),
            (4, 6),
            (5, 6),
            (6, 7),
            (7, 2),
            (7, 3),
        ],
    );
    // in1 -> a, a - {b, c}, b - d, b -> out1, in0 -> c, c - d, d -> out0.
    let two_sided = scalar_forward_graph(
        &model,
        &[
            (1, 4),
            (4, 6),
            (4, 5),
            (5, 7),
            (5, 3),
            (0, 6),
            (6, 7),
            (7, 2),
        ],
    );
    // (graph, final-state phis, [(range, physical cuts, spectator cuts)]), counted by hand
    // with main's rule: only the external vertices are fixed, a singleton cut
    // side is a spectator, and the blob and spectator ranges apply to each side. Physical
    // (spectator-free) cuts never depend on the spectator range.
    for (label, graph, final_phis, expected) in [
        (
            "one-sided",
            &one_sided,
            3,
            [(0..=0, 0, 0), (0..=1, 0, 2), (1..=1, 0, 0)],
        ),
        (
            "two-sided",
            &two_sided,
            4,
            [(0..=0, 0, 0), (0..=1, 0, 2), (1..=1, 0, 2)],
        ),
        (
            "two-sided",
            &two_sided,
            2,
            [(0..=0, 1, 0), (0..=1, 1, 0), (1..=1, 1, 0)],
        ),
    ] {
        let process = Process::new(["phi", "phi"], vec!["phi"; final_phis]);
        let request_for = |range: RangeInclusive<usize>| {
            process
                .clone()
                .cross_section(Loops::forward(0..=4))
                .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(range))
        };
        let default_request = request_for(0..=0);
        let resolved = ResolvedProcess::new(
            &model,
            &process,
            GenerationType::CrossSection,
            &default_request,
        )
        .unwrap();
        let default = resolved
            .cut_partitions(graph, &model, &default_request)
            .unwrap();
        for (range, physical, spectator) in expected {
            let inventory = resolved
                .cut_partitions(graph, &model, &request_for(range.clone()))
                .unwrap();
            let case = format!("{label}, {final_phis} phis, spectators {range:?}");
            assert_eq!(inventory.physical.len(), physical, "{case}");
            assert_eq!(inventory.spectator.len(), spectator, "{case}");
            // Spectator counting never changes the serialized inventories.
            assert_eq!(inventory.physical, default.physical, "{case}");
            assert_eq!(
                inventory.topology_threshold_candidates, default.topology_threshold_candidates,
                "{case}"
            );
        }
    }
}

#[test]
fn spectator_ranges_list_selection_only_graphs_beside_physical_ones() {
    let model = Arc::new(scalar_model());
    let generate = |final_phis: usize, range: RangeInclusive<usize>| {
        let request = Process::new(["phi", "phi"], vec!["phi"; final_phis])
            .cross_section(Loops::forward(1..=1))
            .with_topology(TopologyRules::new().with_max_vertices(4))
            .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(range));
        let built = build(&request, &model);
        for diagram in built.diagrams() {
            diagram.validate().unwrap();
            // A diagram has physical cuts or spectator cuts, never both.
            assert_eq!(diagram.is_selection_only(), diagram.cuts().is_empty());
            assert_eq!(
                diagram.is_selection_only(),
                !diagram.spectator_cuts().is_empty()
            );
        }
        let spectator_only = built.report().spectator_only_count.clone();
        // Selection-only diagrams, and the IDs of those with physical cuts.
        let (selection_only, physical): (Vec<_>, Vec<_>) = built
            .diagrams()
            .iter()
            .cloned()
            .partition(FeynmanDiagram::is_selection_only);
        let physical = physical
            .iter()
            .map(|diagram| diagram.id().unwrap())
            .collect::<BTreeSet<_>>();
        (selection_only, physical, spectator_only)
    };
    let zero = num_bigint::BigUint::from(0_u32);
    // A spectator-free three-phi cut of a forward graph closes two loops, so one-loop graphs
    // are selected only through a spectator. As on main they are generated when the spectator
    // range admits a spectator, and, as on the stack, they are marked selection-only: they
    // carry the spectator cuts that selected them in place of physical cuts.
    let (selection_only, physical, spectator_only) = generate(3, 0..=0);
    assert!(selection_only.is_empty() && physical.is_empty() && spectator_only == zero);
    let (up_to_one, physical, up_to_one_count) = generate(3, 0..=1);
    assert!(physical.is_empty() && !up_to_one.is_empty() && up_to_one_count > zero);
    assert!(
        up_to_one
            .iter()
            .all(|diagram| { diagram.topology_threshold_candidates().is_empty() })
    );
    assert!(up_to_one.iter().any(|diagram| {
        diagram
            .spectator_cuts()
            .iter()
            .any(|cut| cut.right_spectators.is_empty())
    }));
    let (exactly_one, physical, exactly_one_count) = generate(3, 1..=1);
    assert!(physical.is_empty());
    assert!(!exactly_one.is_empty() && exactly_one.len() < up_to_one.len());
    assert!(zero < exactly_one_count && exactly_one_count < up_to_one_count);
    assert!(
        exactly_one
            .iter()
            .flat_map(FeynmanDiagram::spectator_cuts)
            .all(|cut| cut.left_spectators.len() == 1 && cut.right_spectators.len() == 1)
    );
    // With physical cuts available, the diagrams that carry them are the same for every
    // range containing zero, and 1..=1 narrows them.
    let (selection_only, no_spectator, spectator_only) = generate(2, 0..=0);
    assert!(selection_only.is_empty() && !no_spectator.is_empty() && spectator_only == zero);
    assert_eq!(generate(2, 0..=1).1, no_spectator);
    assert!(generate(2, 1..=1).1.is_subset(&no_spectator));

    // Amplitude construction refuses a selection-only diagram.
    let request = Process::new(["phi", "phi"], vec!["phi"; 3])
        .cross_section(Loops::forward(1..=1))
        .with_topology(TopologyRules::new().with_max_vertices(4))
        .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=1));
    assert!(matches!(
        build(&request, &model).into_amplitude(feynkit_amplitude::AmplitudeOptions::default()),
        Err(GenerationError::Amplitude(error))
            if matches!(*error, feynkit_amplitude::AmplitudeError::SelectionOnlyDiagram(_))
    ));
}

#[test]
fn vacuum_cross_sections_are_generated_without_cut_filtering() {
    let model = Arc::new(scalar_model());
    let vacuum = Process::new(Vec::<i64>::new(), Vec::<i64>::new());
    let request = vacuum
        .clone()
        .cross_section(Loops::forward(2..=2))
        .with_topology(TopologyRules::new().with_max_vertices(2))
        .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0));
    let built = build(&request, &model);
    assert!(built.report().completed);
    assert!(
        !built.diagrams().is_empty(),
        "a vacuum cross section has diagrams"
    );
    assert!(built.diagrams().iter().all(|diagram| {
        diagram.cuts().is_empty() && diagram.topology_threshold_candidates().is_empty()
    }));
    // Requests that no vacuum cut could satisfy are rejected, not ignored.
    let run = run();
    let final_state = Process::new(Vec::<i64>::new(), [25_i64, 25])
        .cross_section(Loops::forward(2..=2))
        .with_topology(TopologyRules::new().with_max_vertices(2))
        .generate(Arc::clone(&model), &run);
    assert!(
        final_state.is_err(),
        "a vacuum final state must be rejected"
    );
    let cut_filter = request
        .clone()
        .with_cuts(
            Cuts::new()
                .with_blobs(1..=1)
                .with_spectators(0..=0)
                .with_cut_amplitude(CutAmplitude {
                    loops: Range::at_most(2),
                    ..CutAmplitude::default()
                }),
        )
        .generate(Arc::clone(&model), &run);
    assert!(
        cut_filter.is_err(),
        "a vacuum cut-amplitude filter must be rejected"
    );
}

#[test]
fn cross_sections_reject_empty_final_states_without_unresolved_content() {
    let model = Arc::new(super::tests::fermion_model());
    let process = Process::new(["a", "a"], Vec::<&str>::new());
    let request = |orders: Orders| {
        process
            .clone()
            .cross_section(Loops::forward(1..=1))
            .with_topology(TopologyRules::new().with_max_vertices(4))
            .with_orders(orders)
    };
    let run = run();
    for (case, orders) in [
        ("no perturbative orders", Orders::new()),
        (
            "zero perturbative orders",
            Orders::new().perturbative("QED", 0),
        ),
    ] {
        let result = request(orders).generate(Arc::clone(&model), &run);
        assert!(
            result.is_err(),
            "{case}: an unmatchable empty final state was not rejected: {:?}",
            result.map(|generated| generated.len())
        );
    }
    let admitted = request(Orders::new().perturbative("QED", 2)).generate(Arc::clone(&model), &run);
    assert!(
        admitted.is_ok(),
        "a non-zero order admits unresolved content"
    );
}

// ----- Interchangeable legs share one external frame under grouping.

#[test]
fn symmetrized_light_by_light_orientations_group_in_one_frame() {
    // An electron box with four labelled photons has six oriented cyclic
    // orders. Exchanging the two incoming photons leaves three orbits: one
    // closed under loop reversal, and two that are each other's reversal.
    let model = Arc::new(Model::qed());
    let keep = model
        .particles()
        .iter()
        .filter(|particle| [11, 22].contains(&particle.pdg_code.abs()))
        .map(|particle| ParticleSelector::Pdg(particle.pdg_code))
        .collect::<Vec<_>>();
    let process = Process::new(["a", "a"], ["a", "a"]);
    let run = run();
    for (symmetrized, orbits, groups) in [(false, 6, 3), (true, 3, 2)] {
        let request = process
            .clone()
            .amplitude(Loops::total(1..=1))
            .with_restrict(Restrict::new().only_particles(keep.clone()))
            .with_symmetrize(Symmetrize {
                initial: symmetrized,
                ..Symmetrize::default()
            });
        let built = build(&request, &model);
        assert_eq!(built.len(), orbits, "symmetrized={symmetrized}");
        let grouped = built
            .clone()
            .group(&Grouping::UpToScalar(Default::default()), &run)
            .unwrap();
        let masters = grouped.groups().len();
        let members = grouped
            .groups()
            .iter()
            .map(|group| group.members.len())
            .sum::<usize>();
        assert_eq!(masters, groups, "symmetrized={symmetrized}: groups");
        assert_eq!(members, orbits, "symmetrized={symmetrized}: members");
    }
}

// ----- Automatic cross-section projectors close paired initial colours.

#[test]
fn cross_section_initial_colours_are_closed() {
    let model = Arc::new(standard_model());
    let process = Process::new([1_i64], [1_i64, 21]);
    let restrict = Restrict::new().only_vertices([VertexSelector::Name("V_74".into())]);
    let xs = process
        .clone()
        .cross_section(Loops::forward(1..=1))
        .with_topology(TopologyRules::new().with_max_vertices(2))
        .with_restrict(restrict.clone());
    let built = build(&xs, &model);
    assert_eq!(built.len(), 1);
    let diagram = &built.diagrams()[0];
    let closed = diagram
        .numerator()
        .unwrap()
        .multiply(diagram.projector())
        .unwrap();
    eprintln!(
        "XS projector {}\nXS numerator x projector rank {}",
        diagram.projector().expression(),
        closed.rank()
    );
    let amplitude = process
        .clone()
        .amplitude(Loops::total(0..=0))
        .with_topology(TopologyRules::new().with_max_vertices(2))
        .with_restrict(restrict);
    let amplitude = build(&amplitude, &model);
    assert_eq!(amplitude.len(), 1);
    let open = amplitude.diagrams()[0]
        .numerator()
        .unwrap()
        .multiply(amplitude.diagrams()[0].projector())
        .unwrap();
    eprintln!("amplitude numerator x projector rank {}", open.rank());
    assert_eq!(open.rank(), 3, "amplitude colour ports stay open");
    assert_eq!(
        closed.rank(),
        0,
        "cross-section initial colours must be closed"
    );
}

// ----- Equal normalized payloads are combined with their signed weights.

#[test]
fn no_two_staged_diagrams_share_a_payload() {
    let qcd = Arc::new(Model::qcd());
    let qed = Arc::new(Model::qed());
    let sm = Arc::new(standard_model());
    let cases: Vec<(&str, Arc<Model>, Request)> = vec![
        (
            "qcd u u~ > g g, 1 loop",
            Arc::clone(&qcd),
            Process::new(["u", "u~"], ["g", "g"]).amplitude(Loops::total(1..=1)),
        ),
        (
            "qed e- e+ > e- e+ xs, 2 loops",
            Arc::clone(&qed),
            Process::new(["e-", "e+"], ["e-", "e+"]).cross_section(Loops::forward(2..=2)),
        ),
        (
            "sm d e- > e- d xs, 2 loops",
            Arc::clone(&sm),
            Process::new(["d", "e-"], ["e-", "d"])
                .cross_section(Loops::forward(2..=2))
                .with_topology(TopologyRules::new().with_max_vertices(4)),
        ),
    ];
    for (label, model, request) in cases {
        let built = build(&request, &model);
        let mut seen = BTreeMap::new();
        for diagram in built.diagrams() {
            let payload = (
                diagram
                    .numerator()
                    .unwrap()
                    .expression()
                    .to_canonical_string(),
                diagram.projector().expression().to_canonical_string(),
                diagram
                    .canonical_key()
                    .map(|key| format!("{key:?}"))
                    .unwrap(),
            );
            if let Some(previous) = seen.insert(payload, diagram.name().unwrap().to_owned()) {
                panic!(
                    "{label}: {previous} and {} share one payload",
                    diagram.name().unwrap()
                );
            }
        }
        eprintln!("{label}: {} diagrams, all payloads distinct", built.len());
    }
}

// ----- Amplitude left/right symmetrization (#347) permutes identical legs across the states.

/// The generation label of every external leg of `request`, with the stub it enters with.
fn external_labels(model: &Model, request: &Request) -> Vec<(ExternalLabel, ParticleStub)> {
    ResolvedProcess::new(model, request.process(), request.kind(), request)
        .unwrap()
        .externals(model)
        .unwrap()
        .legs()
        .collect()
}

#[test]
fn stack_347_left_right_amplitude_labels_cross_symmetrized_legs_between_states() {
    let model = fermion_model();
    let stub = |name: &str| {
        incoming_stub(
            &model,
            model
                .particle_by_id(model.particle_id(name).unwrap())
                .unwrap(),
        )
    };
    let labels = |external_fermions| {
        let request = Process::new([1_i64, 22], [1_i64, 22])
            .amplitude(Loops::total(0..=0))
            .with_symmetrize(Symmetrize {
                initial: true,
                final_state: true,
                external_fermions,
                left_right: true,
            });
        external_labels(&model, &request)
    };
    let exact = |state, index| ExternalLabel::Exact { state, index };
    let crossed = ExternalLabel::AcrossStates;
    // Fermions stay labelled unless external fermion symmetrization is on.
    assert_eq!(
        labels(false),
        vec![
            (exact(ExternalState::Incoming, 0), stub("f")),
            (crossed, stub("a")),
            (exact(ExternalState::Outgoing, 2), stub("f~")),
            (crossed, stub("a")),
        ]
    );
    // An outgoing fermion enters as its antiparticle, so it is not interchangeable with
    // the incoming fermion.
    assert_eq!(
        labels(true),
        vec![
            (crossed, stub("f")),
            (crossed, stub("a")),
            (crossed, stub("f~")),
            (crossed, stub("a")),
        ]
    );
}

#[test]
fn stack_347_left_right_amplitude_symmetrization_permutes_identical_legs_across_states() {
    // Tree-level phi phi > phi phi in phi^3 theory: s, t and u channels.
    let model = Arc::new(scalar_model());
    let run = run();
    let weights = |symmetrize: Symmetrize, grouping: &Grouping| {
        let request = Process::new(["phi", "phi"], ["phi", "phi"])
            .amplitude(Loops::total(0..=0))
            .with_symmetrize(symmetrize);
        let grouped = build(&request, &model).group(grouping, &run).unwrap();
        grouped.validate_groups().unwrap();
        let mut weights = grouped
            .diagrams()
            .iter()
            .map(|diagram| evaluate_overall_factor(diagram.overall_factor().as_view()))
            .collect::<Vec<_>>();
        weights.sort();
        weights
    };
    let sides = Symmetrize::INITIAL | Symmetrize::FINAL;
    for grouping in [Grouping::None, Grouping::UpToSign(Default::default())] {
        assert_eq!(
            weights(Symmetrize::default(), &grouping),
            vec![Atom::num(1); 3]
        );
        // S2 x S2 merges the t and u channels only.
        assert_eq!(weights(sides, &grouping), vec![Atom::num(1), Atom::num(2)]);
        // S4 also exchanges incoming and outgoing legs, merging all three channels into one
        // orbit; the total weight is unchanged.
        assert_eq!(
            weights(sides | Symmetrize::LEFT_RIGHT, &grouping),
            vec![Atom::num(3)]
        );
    }
}

#[test]
fn stack_347_left_right_amplitude_symmetrization_requires_both_states() {
    let model = Arc::new(scalar_model());
    for (initial, final_state) in [(false, false), (true, false), (false, true)] {
        let request = Process::new(["phi", "phi"], ["phi", "phi"])
            .amplitude(Loops::total(0..=0))
            .with_symmetrize(Symmetrize {
                initial,
                final_state,
                external_fermions: false,
                left_right: true,
            });
        // The request itself is valid, so it can be parsed, named and stored.
        request.validate_in(&model).unwrap();
        let error = match request.generate(Arc::clone(&model), &run()) {
            Ok(_) => panic!("initial={initial}, final={final_state}: generation must refuse it"),
            Err(error) => error,
        };
        assert!(
            matches!(
                error,
                GenerationError::OneSidedLeftRightAmplitudeSymmetrization {
                    initial: i,
                    final_state: f,
                } if i == initial && f == final_state
            ),
            "{error}"
        );
    }
}

#[test]
fn stack_347_external_permutation_order_overflow_is_an_error() {
    // One crossed class of 21 legs: 21! exceeds u64 and is refused before enumeration,
    // while 11! * 10! for separate sides would still fit.
    let model = Arc::new(scalar_model());
    let request = Process::new(vec!["phi"; 11], vec!["phi"; 10])
        .amplitude(Loops::total(0..=0))
        .with_symmetrize(Symmetrize::INITIAL | Symmetrize::FINAL | Symmetrize::LEFT_RIGHT);
    let error = match request.generate(model, &run()) {
        Ok(_) => panic!("a 21-leg crossed class must be refused"),
        Err(error) => error,
    };
    assert!(
        matches!(error, GenerationError::ArithmeticOverflow(_)),
        "{error}"
    );
}

/// One finalized external leg as attached to its interaction vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct ExternalAttachment {
    label: usize,
    state: ExternalState,
    pdg: i64,
    /// Whether the leg's momentum flows into the diagram.
    incoming_flow: bool,
    edge: EdgeId,
    vertex: VertexId,
    slot: VertexSlot,
    /// The all-incoming field that the interaction expects at `slot`.
    slot_pdg: i64,
}

fn external_attachments(model: &Model, diagram: &FeynmanDiagram) -> Vec<ExternalAttachment> {
    let mut attachments = diagram
        .edges()
        .filter_map(|(edge_id, endpoints, edge)| {
            let leg = edge.external.as_ref()?;
            let (vertex, slot, incoming_flow) = match (endpoints.source, endpoints.target) {
                (None, Some(vertex)) => (vertex, edge.target_slot(), true),
                (Some(vertex), None) => (vertex, edge.source_slot(), false),
                _ => panic!("an external edge has exactly one vertex"),
            };
            let rule = diagram.vertex(vertex).unwrap().interaction.unwrap();
            let slot_particle = model.vertex_rule_by_id(rule).unwrap().particles[slot.0];
            Some(ExternalAttachment {
                label: leg.index,
                state: leg.state,
                pdg: model.particle_by_id(edge.particle).unwrap().pdg_code,
                incoming_flow,
                edge: edge_id,
                vertex,
                slot,
                slot_pdg: model.particle_by_id(slot_particle).unwrap().pdg_code,
            })
        })
        .collect::<Vec<_>>();
    attachments.sort();
    attachments
}

/// The DOT export with the attachment slots of two external legs that occupy slots of the
/// same field at one vertex exchanged, if there are such legs.
fn swap_same_field_external_slots(dot: &str, attachments: &[ExternalAttachment]) -> Option<String> {
    let (first, second) = attachments
        .iter()
        .enumerate()
        .find_map(|(position, first)| {
            attachments[position + 1..]
                .iter()
                .find(|second| second.vertex == first.vertex && second.slot_pdg == first.slot_pdg)
                .map(|second| (first, second))
        })?;
    let retarget = |line: &str, attachment: &ExternalAttachment, slot: VertexSlot| {
        let attribute = if attachment.incoming_flow {
            "target_slot"
        } else {
            "source_slot"
        };
        line.replacen(
            &format!("{attribute}={}", attachment.slot.0),
            &format!("{attribute}={}", slot.0),
            1,
        )
    };
    let swapped = dot
        .lines()
        .map(|line| {
            if line.contains(&format!("[id={}, ", first.edge.0)) {
                retarget(line, first, second.slot)
            } else if line.contains(&format!("[id={}, ", second.edge.0)) {
                retarget(line, second, first.slot)
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    Some(swapped)
}

#[test]
fn stack_347_crossed_charged_amplitude_legs_keep_their_labels_through_finalization_and_dot() {
    let model = Arc::new(standard_model());
    let run = run();
    let declared = [24_i64, -24, 24, -24];
    let generate = |left_right: bool| {
        let request = Process::new([24_i64, -24], [24_i64, -24])
            .amplitude(Loops::total(0..=0))
            .with_symmetrize(Symmetrize {
                initial: true,
                final_state: true,
                external_fermions: false,
                left_right,
            });
        build(&request, &model)
            .group(&Grouping::UpToSign(Default::default()), &run)
            .unwrap()
    };
    let crossed = generate(true);
    // Fewer representatives than without crossing: some stand for orbits whose members
    // attach an incoming W+ where another has the outgoing W-.
    assert!(crossed.diagrams().len() < generate(false).diagrams().len());
    let mut same_field_pairs = 0;
    for diagram in crossed.diagrams() {
        let finalized = external_attachments(&model, diagram);
        assert_eq!(finalized.len(), 4);
        for (position, attachment) in finalized.iter().enumerate() {
            let expected_incoming = position < 2;
            assert_eq!(attachment.label, position);
            assert_eq!(
                attachment.state == ExternalState::Incoming,
                expected_incoming
            );
            assert_eq!(attachment.pdg, declared[position]);
            // Momentum direction follows the declared state; the UFO slot holds the
            // all-incoming field of the attached leg.
            assert_eq!(attachment.incoming_flow, expected_incoming);
            let field = if expected_incoming {
                attachment.pdg
            } else {
                -attachment.pdg
            };
            assert_eq!(attachment.slot_pdg, field);
        }
        // The exact attached slot, not only its field, survives DOT.
        let dot = diagram.to_dot().unwrap();
        let reloaded = FeynmanDiagram::from_dot(Arc::clone(&model), &dot).unwrap();
        assert_eq!(external_attachments(&model, &reloaded), finalized);
        // A W+ W+ W- W- contact vertex has two slots per charge. Exchanging the slots of two
        // same-field legs is a different attachment.
        if let Some(swapped) = swap_same_field_external_slots(&dot, &finalized) {
            same_field_pairs += 1;
            let corrupted = FeynmanDiagram::from_dot(Arc::clone(&model), &swapped).unwrap();
            assert_ne!(external_attachments(&model, &corrupted), finalized);
        }
    }
    assert!(same_field_pairs > 0, "no vertex with two same-field legs");
}
