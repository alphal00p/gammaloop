use super::*;
use crate::GenerationControl;
use crate::generation::cases::Case;
use crate::{GraphGroupingOptions, Loops, Process, TopologyRules};
use feynkit_graph::NumeratorInterface;
use feynkit_graph::symbols;
use feynkit_kinematics::symbols as kinematics_symbols;
use spenso::structure::representation::{Minkowski, RepName};
use std::sync::atomic::{AtomicUsize, Ordering};
use symbolica::atom::{Atom, FunctionBuilder};

#[test]
fn routed_selection_preserves_deferred_prefactor_and_projector() {
    // The same amplitude as the oracle's signed prefactor-frame regression, with
    // internal and external momenta in the provisional edge frame.
    let case = Case::named("qed_eeaa_scalar_L1");
    let run = Run::default().threads(1);
    let model = Arc::new(case.model());
    let prepared = case.request(&model).generate(model, &run).unwrap();
    let mu = Minkowski {}
        .new_rep(4)
        .to_symbolic([symbols::vertex_index().call((0, 9))]);
    let momentum = |edge: i64| {
        FunctionBuilder::new(kinematics_symbols::momentum())
            .add_arg(edge)
            .add_arg(mu.clone())
            .finish()
    };
    let options = NumeratorOptions::default()
        .with_naming(Naming::named())
        .with_prefactor(momentum(0) * momentum(4) + Atom::from(2))
        .with_projector(Atom::from(3))
        .with_zero_color_filter(true);
    let full = prepared.build(&options, &run).unwrap();
    assert!(full.len() > 1);
    let ids = full
        .iter()
        .take(2)
        .map(|d| d.id().unwrap())
        .collect::<Vec<_>>();
    let selection = Selection::new().select_ids(ids);
    let explicit = prepared
        .route(&options, &run)
        .unwrap()
        .select(&selection, &run)
        .unwrap()
        .numerators(&run)
        .unwrap();
    let direct = full.select(&selection, &run).unwrap();
    assert_eq!(explicit.len(), 2);
    for (left, right) in explicit.iter().zip(direct.iter()) {
        assert_eq!(left.to_dot().unwrap(), right.to_dot().unwrap());
        assert_eq!(
            NumeratorInterface::export(left.projector()).0,
            Atom::from(3)
        );
        assert!(
            !NumeratorInterface::export(left.numerator_prefactor())
                .0
                .is_one()
        );
    }
    let grouping = Grouping::Identical(GraphGroupingOptions {
        number_of_numerical_samples: 0,
        check_canonical_numerator: true,
        ..GraphGroupingOptions::default()
    });
    let explicit = explicit.group(&grouping, &run).unwrap();
    let direct = direct.group(&grouping, &run).unwrap();
    assert_eq!(explicit.len(), direct.len());
    for (left, right) in explicit.iter().zip(direct.iter()) {
        assert_eq!(left.to_dot().unwrap(), right.to_dot().unwrap());
    }
}

#[test]
fn routed_selection_preserves_deferred_zero_color_filter() {
    let run = Run::default().threads(1);
    let prepared = Process::new([] as [&str; 0], ["g"])
        .amplitude(Loops::total(1..=1))
        .with_topology(
            TopologyRules::new()
                .with_max_vertices(1)
                .with_self_loops(true)
                .with_zero_flow_edges(true),
        )
        .generate(Arc::new(Model::qcd()), &run)
        .unwrap();
    let options = NumeratorOptions::default()
        .with_naming(Naming::named())
        .with_zero_color_filter(true);
    // Empty selection criteria keep all sources; a lost options value in select
    // would leave these known zero-color tadpoles in the constructed output.
    let routed = prepared.route(&options, &run).unwrap();
    let sources = routed.len();
    assert!(sources > 1);
    let first = routed.get(0).unwrap();
    let id = first.id().unwrap();
    let name = first.name().unwrap();
    let pin = format!("{name}@{id}");
    for selection in [
        Selection::new().select_ids([id]),
        Selection::new().select_names([name]),
        Selection::new().select_names([&pin]),
    ] {
        let selected = routed.select(&selection, &run).unwrap();
        assert_eq!(selected.len(), 1);
        let filtered = selected.numerators(&run).unwrap();
        assert!(filtered.report().completed);
        assert!(filtered.is_empty());
        assert_eq!(
            filtered.report().zero_numerator_count,
            BigUint::from(1usize)
        );
    }
    for selection in [
        Selection::new().veto_ids([id]),
        Selection::new().veto_names([name]),
        Selection::new().veto_names([&pin]),
    ] {
        let selected = routed.select(&selection, &run).unwrap();
        assert_eq!(selected.len(), sources - 1);
        let filtered = selected.numerators(&run).unwrap();
        assert!(filtered.is_empty());
        assert_eq!(
            filtered.report().zero_numerator_count,
            BigUint::from(sources - 1)
        );
    }
    let stale = format!("{name}@{}", routed.get(1).unwrap().id().unwrap());
    assert!(matches!(
        routed.select(&Selection::new().select_names([&stale]), &run),
        Err(GenerationError::DiagramPinMismatch { .. })
    ));
    assert!(matches!(
        routed.select(&Selection::new().select_names(["missing"]), &run),
        Err(GenerationError::UnknownDiagramName { .. })
    ));
    let built = routed
        .select(&Selection::new(), &run)
        .unwrap()
        .numerators(&run)
        .unwrap();
    assert!(built.is_empty());
    assert_eq!(built.report().zero_numerator_count, BigUint::from(sources));
    // A caller that explicitly selects after construction still resolves against
    // the already-filtered built set, where this name no longer exists.
    assert!(matches!(
        built.select(&Selection::new().select_names([name]), &run),
        Err(GenerationError::UnknownDiagramName { .. })
    ));
}

#[test]
fn routed_forced_cuts_are_resolved_before_zero_color_filtering() {
    let case = Case::named("xs_qed_eemm_scalar_L2");
    let model = Arc::new(case.model());
    let run = Run::default().threads(1);
    let prepared = case.request(&model).generate(model, &run).unwrap();
    // An exact-zero prefactor exercises the same filter boundary without needing
    // an electroweak or QCD loop fixture to supply a vanishing color contraction.
    let options = case
        .numerators()
        .with_prefactor(Atom::from(0))
        .with_zero_color_filter(true);
    let routed = prepared.route(&options, &run).unwrap();
    let cut = routed.get(0).unwrap().geometry.cuts()[0]
        .cut
        .iter()
        .map(|h| h.edge);
    let selection = Selection::new().with_forced_cuts([cut]);
    let selected = routed.select(&selection, &run).unwrap();
    let count = selected.len();
    assert!(count > 0);
    let filtered = selected.numerators(&run).unwrap();
    assert!(filtered.report().completed);
    assert!(filtered.is_empty());
    assert_eq!(filtered.report().zero_numerator_count, BigUint::from(count));
    assert!(matches!(
        filtered.select(&selection, &run),
        Err(GenerationError::UnknownForcedCut { .. })
    ));
    assert!(matches!(
        routed.select(
            &Selection::new().with_forced_cuts([[EdgeId(usize::MAX)]]),
            &run
        ),
        Err(GenerationError::UnknownForcedCut { .. })
    ));
}

#[test]
fn routed_preparation_shares_storage_and_outlives_discovery() {
    let case = Case::named("qed_eeaa_scalar_L1");
    let model = Arc::new(case.model());
    let run = Run::default().threads(1);
    let prepared = case.request(&model).generate(model, &run).unwrap();
    let options = case.numerators().with_naming(Naming::named());
    let routed = prepared.route(&options, &run).unwrap();
    assert!(prepared.len() > 2);
    assert!(Arc::ptr_eq(&prepared.diagrams, &routed.prepared.diagrams));
    assert!(Arc::ptr_eq(&prepared.skeletons, &routed.prepared.skeletons));
    let inventory = Arc::downgrade(&prepared.diagrams);
    let selection = Selection::new().select_ids(
        routed
            .iter()
            .skip(1)
            .take(2)
            .map(|diagram| diagram.id().unwrap()),
    );
    let grouping = Grouping::Identical(Default::default());
    let expected = prepared
        .build(&options, &run)
        .unwrap()
        .select(&selection, &run)
        .unwrap()
        .group(&grouping, &run)
        .unwrap()
        .iter()
        .map(|diagram| diagram.to_dot().unwrap())
        .collect::<Vec<_>>();
    drop(prepared);
    let selected = routed.select(&selection, &run).unwrap();
    assert_eq!(selected.sources, [1, 2]);
    drop(routed);
    let built = selected.numerators(&run).unwrap();
    assert!(inventory.upgrade().is_some());
    let grouped = built.group(&grouping, &run).unwrap();
    assert!(inventory.upgrade().is_none());
    assert_eq!(
        grouped
            .iter()
            .map(|diagram| diagram.to_dot().unwrap())
            .collect::<Vec<_>>(),
        expected
    );
}

#[test]
fn routing_selection_and_grouping_match_full_construction() {
    for case in ["qed_eeaa_scalar_L1", "xs_qed_eemm_scalar_L2"] {
        let case = Case::named(case);
        let model = Arc::new(case.model());
        for threads in [1, 8, 32] {
            let run = Run::default().threads(threads);
            let prepared = case
                .request(&model)
                .generate(Arc::clone(&model), &run)
                .unwrap();
            let options = case.numerators().with_naming(Naming::named());
            let full = prepared.build(&options, &run).unwrap();
            let routed = prepared.route(&options, &run).unwrap();
            assert!(routed.report().completed);
            assert_eq!(routed.len(), full.len());
            let first = routed.get(0).unwrap();
            let id = first.id().unwrap();
            let name = first.name().unwrap();
            let pin = format!("{name}@{id}");
            for selection in [
                Selection::new().select_ids([id]),
                Selection::new().select_names([name]),
                Selection::new().select_names([&pin]),
            ] {
                let explicit = routed
                    .select(&selection, &run)
                    .unwrap()
                    .numerators(&run)
                    .unwrap();
                let direct = full.select(&selection, &run).unwrap();
                assert_eq!(explicit.len(), direct.len());
                for (left, right) in explicit.iter().zip(direct.iter()) {
                    assert_eq!(left.to_dot().unwrap(), right.to_dot().unwrap());
                    assert_eq!(left.loop_momentum_basis(), right.loop_momentum_basis());
                }
                let grouping = Grouping::Identical(Default::default());
                let explicit = explicit.group(&grouping, &run).unwrap();
                let direct = direct.group(&grouping, &run).unwrap();
                assert_eq!(explicit.len(), direct.len());
                for (left, right) in explicit.iter().zip(direct.iter()) {
                    assert_eq!(left.to_dot().unwrap(), right.to_dot().unwrap());
                }
            }
        }
    }
}

#[test]
fn routed_selection_defers_numerators_and_transports_requested_basis() {
    let case = Case::named("qed_eeaa_scalar_L1");
    let model = Arc::new(case.model());
    let active = Run::default().threads(1);
    let prepared = case.request(&model).generate(model, &active).unwrap();
    let options = case.numerators().with_naming(Naming::named());
    let routed = prepared.route(&options, &active).unwrap();
    let (first, basis) = routed
        .iter()
        .find_map(|diagram| {
            diagram
                .geometry
                .loop_momentum_bases()
                .unwrap()
                .into_iter()
                .find(|basis| basis.loop_edges != diagram.loop_momentum_basis().loop_edges)
                .map(|basis| (diagram, basis.loop_edges))
        })
        .expect("fixture has a nontrivial alternative loop-momentum basis");
    let id = first.id().unwrap();
    let pin = format!("{}@{id}", first.name().unwrap());
    let options = options.with_named_loop_momentum_basis(&pin, basis.clone());
    let updates = Arc::new(AtomicUsize::new(0));
    let sink = Arc::clone(&updates);
    let run = Run::default().threads(1).progress(move |p| {
        if p.stage == Stage::Numerators && p.completed != BigUint::default() {
            sink.fetch_add(1, Ordering::Relaxed);
        }
        GenerationControl::Continue
    });
    let selected = prepared
        .route(&options, &run)
        .unwrap()
        .select(&Selection::new().select_names([&pin]), &run)
        .unwrap();
    assert_eq!(updates.load(Ordering::Relaxed), 0);
    assert_eq!(
        selected.get(0).unwrap().loop_momentum_basis().loop_edges,
        basis
    );
    let built = selected.numerators(&run).unwrap();
    assert_eq!(updates.load(Ordering::Relaxed), 1);
    assert_eq!(built.get(0).unwrap().id().unwrap(), id);
    let direct = prepared
        .build(&options, &active)
        .unwrap()
        .select(&Selection::new().select_ids([id]), &active)
        .unwrap();
    assert_eq!(
        built.get(0).unwrap().to_dot().unwrap(),
        direct.get(0).unwrap().to_dot().unwrap()
    );
}

#[test]
fn routing_cancellation_keeps_canonical_names_and_strict_pins() {
    let case = Case::named("qed_eeaa_scalar_L1");
    let model = Arc::new(case.model());
    let active = Run::default().threads(1);
    let prepared = case.request(&model).generate(model, &active).unwrap();
    let options = case.numerators().with_naming(Naming::named());
    let complete = prepared.route(&options, &active).unwrap();
    let cancelled = Run::default().threads(1).progress(|p| {
        if p.stage == Stage::Routing && p.completed == BigUint::from(1usize) {
            GenerationControl::Cancel
        } else {
            GenerationControl::Continue
        }
    });
    let partial = prepared.route(&options, &cancelled).unwrap();
    assert_eq!(partial.len(), 1);
    assert!(!partial.report().completed);
    let first = partial.get(0).unwrap();
    let name = first.name().unwrap();
    let wrong = format!("{name}@{}", complete.get(1).unwrap().id().unwrap());
    assert!(matches!(
        partial.select(&Selection::new().select_names([wrong]), &active),
        Err(GenerationError::DiagramPinMismatch { .. })
    ));
    assert!(matches!(
        partial.select(&Selection::new().select_names(["GL00@invalid"]), &active),
        Err(GenerationError::InvalidDiagramPin { .. })
    ));
    let selected = partial
        .select(&Selection::new().select_names([name]), &active)
        .unwrap();
    assert_eq!(selected.len(), 1);
    let built = selected.numerators(&active).unwrap();
    assert!(!built.report().completed);
    assert_eq!(built.get(0).unwrap().name(), Some(name));
}

#[test]
fn routed_forced_cuts_grouping_preserves_requested_basis() {
    let case = Case::named("xs_qed_eeaa_L2");
    let model = Arc::new(case.model());
    let run = Run::default().threads(1);
    let prepared = case.request(&model).generate(model, &run).unwrap();
    let options = case.numerators().with_naming(Naming::named());
    let routed = prepared.route(&options, &run).unwrap();
    let (index, source) = routed
        .iter()
        .enumerate()
        .find(|(_, diagram)| diagram.geometry.cuts().len() > 1)
        .expect("two-loop real emission has a source with several physical cuts");
    let id = source.id().unwrap();
    let pin = format!("{}@{id}", source.name().unwrap());
    let cut = source.geometry.cuts()[0].cut.iter().map(|h| h.edge);
    let selection = Selection::new().select_ids([id]).with_forced_cuts([cut]);
    let grouping = Grouping::Identical(GraphGroupingOptions {
        number_of_numerical_samples: 0,
        check_canonical_numerator: true,
        ..GraphGroupingOptions::default()
    });
    let automatic = routed
        .select(&selection, &run)
        .unwrap()
        .numerators(&run)
        .unwrap()
        .group(&grouping, &run)
        .unwrap();
    assert_eq!(automatic.len(), 1);

    // Resolve the physical edge correspondence from the existing preparation frames.
    // Compare requested carriers in the grouped frame, where edge numbers can change.
    let context = &prepared.context;
    let input_source = &prepared.diagrams[routed.sources[index]];
    let raw = context
        .search
        .externals
        .graph(&input_source.compact, &context.search.signatures);
    let input = context
        .generator
        .diagram_input(
            &context.search.resolved,
            raw,
            input_source.aut(),
            input_source.input.multiplicity,
            &context.search.request,
            &grouping,
        )
        .unwrap()
        .unwrap();
    let frame = input_source
        .input
        .representative
        .graph
        .frame_map(&input.representative.graph);
    let old_edges = input_source
        .input
        .representative
        .graph
        .edges()
        .enumerate()
        .filter_map(|(edge, data)| (!data.is_external()).then_some(edge))
        .zip(
            source
                .geometry
                .edges()
                .filter_map(|(edge, _, data)| data.external.is_none().then_some(edge)),
        )
        .map(|(raw, edge)| (edge, raw))
        .collect::<BTreeMap<_, _>>();
    let new_edges = input
        .representative
        .graph
        .edges()
        .enumerate()
        .filter_map(|(edge, data)| (!data.is_external()).then_some(edge))
        .zip(
            automatic
                .get(0)
                .unwrap()
                .edges()
                .filter_map(|(edge, _, data)| data.external.is_none().then_some(edge)),
        )
        .collect::<BTreeMap<_, _>>();
    let (basis, expected) = source
        .geometry
        .loop_momentum_bases()
        .unwrap()
        .into_iter()
        .filter(|basis| basis.loop_edges != source.loop_momentum_basis().loop_edges)
        .find_map(|basis| {
            let transported = basis
                .loop_edges
                .iter()
                .map(|edge| new_edges[&frame.edges[old_edges[edge]].0])
                .collect::<Vec<_>>();
            (transported != automatic.get(0).unwrap().loop_momentum_basis().loop_edges)
                .then_some((basis.loop_edges, transported))
        })
        .expect("multi-cut source has a basis distinct from both automatic routings");
    for options in [
        case.numerators()
            .with_naming(Naming::None)
            .with_loop_momentum_basis(id, basis.iter().copied()),
        options.with_named_loop_momentum_basis(&pin, basis.iter().copied()),
    ] {
        let selected = prepared
            .route(&options, &run)
            .unwrap()
            .select(&selection, &run)
            .unwrap();
        assert_eq!(selected.len(), 1);
        assert_eq!(selected.get(0).unwrap().geometry.cuts().len(), 1);
        assert_ne!(selected.get(0).unwrap().id().unwrap(), id);
        let built = selected.numerators(&run).unwrap();
        let grouped = built.group(&grouping, &run).unwrap();
        grouped.validate_groups().unwrap();
        assert_eq!(grouped.len(), 1);
        assert_eq!(grouped.groups()[0].members.len(), 1);
        assert_eq!(
            grouped.get(0).unwrap().loop_momentum_basis().loop_edges,
            expected
        );
        if matches!(options.naming, Naming::None) {
            assert!(grouped.groups()[0].members[0].source_identity.is_none());
        }
    }
}

#[test]
fn routed_forced_cuts_preserve_full_source_provenance() {
    let case = Case::named("xs_qed_eeaa_L2");
    let model = Arc::new(case.model());
    let run = Run::default().threads(1);
    let prepared = case.request(&model).generate(model, &run).unwrap();
    let options = case.numerators().with_naming(Naming::named());
    let full = prepared.build(&options, &run).unwrap();
    let (index, source) = full
        .iter()
        .enumerate()
        .find(|(_, diagram)| diagram.cuts().len() > 1)
        .expect("two-loop real emission has a source with several physical cuts");
    let identity = full.groups()[index].members[0]
        .source_identity
        .as_ref()
        .unwrap();
    let cut = source.cuts()[0].cut.iter().map(|h| h.edge);
    let selection = Selection::new()
        .select_ids([identity.id])
        .with_forced_cuts([cut]);
    let direct = full.select(&selection, &run).unwrap();
    let explicit = prepared
        .route(&options, &run)
        .unwrap()
        .select(&selection, &run)
        .unwrap()
        .numerators(&run)
        .unwrap();
    assert_eq!(direct.len(), 1);
    assert_eq!(explicit.len(), 1);
    assert_eq!(direct.get(0).unwrap().cuts().len(), 1);
    assert_ne!(direct.get(0).unwrap().id().unwrap(), identity.id);
    assert_ne!(explicit.get(0).unwrap().id().unwrap(), identity.id);
    for (left, right) in direct.iter().zip(explicit.iter()) {
        assert_eq!(left.to_dot().unwrap(), right.to_dot().unwrap());
    }
    for (left, right) in direct.groups().iter().zip(explicit.groups()) {
        assert_eq!(left.master, right.master);
        assert_eq!(
            left.members[0].source_identity,
            right.members[0].source_identity
        );
        assert_eq!(
            left.members[0].source_diagram,
            right.members[0].source_diagram
        );
    }
    let grouping = Grouping::Identical(GraphGroupingOptions {
        number_of_numerical_samples: 0,
        check_canonical_numerator: true,
        ..GraphGroupingOptions::default()
    });
    for built in [direct, explicit] {
        let grouped = built.group(&grouping, &run).unwrap();
        grouped.validate_groups().unwrap();
        assert_eq!(grouped.len(), 1);
        assert_eq!(grouped.groups()[0].members.len(), 1);
        let member = &grouped.groups()[0].members[0];
        assert_eq!(member.source_diagram, full.sources[index]);
        assert_eq!(member.source_identity.as_ref(), Some(identity));
        // The exported source pin still resolves in the complete, pre-cut discovery.
        let pin = format!("{}@{}", identity.name, identity.id);
        assert_eq!(
            full.select(&Selection::new().select_names([pin]), &run)
                .unwrap()
                .len(),
            1
        );
    }
}

#[test]
fn routed_incomplete_discovery_defers_names_and_preserves_ids() {
    let case = Case::named("qed_eeaa_scalar_L1");
    let model = Arc::new(case.model());
    let cancelled = Run::default().threads(1).progress(|p| {
        if p.stage == Stage::Prepare && p.completed == BigUint::from(12usize) {
            GenerationControl::Cancel
        } else {
            GenerationControl::Continue
        }
    });
    let prepared = case.request(&model).generate(model, &cancelled).unwrap();
    let active = Run::default().threads(1);
    let routed = prepared
        .route(&case.numerators().with_naming(Naming::named()), &active)
        .unwrap();
    assert!(!routed.report().completed);
    assert_eq!(routed.len(), 12);
    let first = routed.get(0).unwrap();
    let id = first.id().unwrap();
    for key in [
        first.name().unwrap().to_owned(),
        format!("{}@{id}", first.name().unwrap()),
    ] {
        assert!(
            routed
                .select(&Selection::new().select_names([key]), &active)
                .unwrap()
                .is_empty()
        );
    }
    assert!(matches!(
        routed.select(&Selection::new().select_names(["GL00@invalid"]), &active),
        Err(GenerationError::InvalidDiagramPin { .. })
    ));
    let selected = routed
        .select(&Selection::new().select_ids([id]), &active)
        .unwrap();
    assert_eq!(selected.len(), 1);
    let built = selected.numerators(&active).unwrap();
    assert!(!built.report().completed);
    assert_eq!(built.get(0).unwrap().id().unwrap(), id);
}

#[test]
fn build_batches_matches_build_in_order_naming_filtering_and_lmb_overrides() {
    use crate::{BuiltDiagram, StreamBuildError};

    let case = Case::named("qed_eeaa_scalar_L1");
    let model = Arc::new(case.model());
    let serial = Run::default().threads(1);
    let parallel = Run::default().threads(2);
    let prepared = case
        .request(&model)
        .generate(Arc::clone(&model), &serial)
        .unwrap();
    let options = case.numerators().with_naming(Naming::prefix("D"));
    let expected = prepared.build(&options, &serial).unwrap();

    assert!(matches!(
        prepared.build_batches(&options, &serial, 0, |_| Ok::<_, ()>(())),
        Err(StreamBuildError::Generation(
            GenerationError::InvalidRequest(_)
        ))
    ));

    // Multiple batch sizes and thread counts reproduce the exact built sequence.
    for (run, batch_size) in [(&serial, 1usize), (&serial, 5), (&parallel, 4)] {
        let mut streamed: Vec<BuiltDiagram> = Vec::new();
        let mut batches = 0usize;
        let report = prepared
            .build_batches(&options, run, batch_size, |batch| {
                assert!(!batch.is_empty() && batch.len() <= batch_size);
                batches += 1;
                streamed.extend(batch);
                Ok::<_, ()>(())
            })
            .unwrap();
        assert_eq!(report.retained_count, expected.report().retained_count);
        assert_eq!(report.completed, expected.report().completed);
        assert!(batches > 1);
        assert_eq!(streamed.len(), expected.len());
        for (got, (want, &want_source)) in
            streamed.iter().zip(expected.iter().zip(expected.sources()))
        {
            assert_eq!(got.source, want_source);
            assert_eq!(got.diagram.name(), want.name());
            assert_eq!(got.diagram.id().unwrap(), want.id().unwrap());
            assert_eq!(got.diagram.to_dot().unwrap(), want.to_dot().unwrap());
        }
    }

    // RoutedSet::numerators_batches matches RoutedSet::numerators after selection.
    let routed = prepared.route(&options, &serial).unwrap();
    let keep = [
        routed.get(0).unwrap().id().unwrap(),
        routed.get(2).unwrap().id().unwrap(),
    ];
    let selection = Selection::new().select_ids(keep);
    let expected_selected = routed
        .select(&selection, &serial)
        .unwrap()
        .numerators(&serial)
        .unwrap();
    let mut streamed_selected = Vec::new();
    let selected_report = routed
        .select(&selection, &serial)
        .unwrap()
        .numerators_batches(&serial, 1, |batch| {
            streamed_selected.extend(batch);
            Ok::<_, ()>(())
        })
        .unwrap();
    assert_eq!(
        selected_report.retained_count,
        expected_selected.report().retained_count
    );
    assert_eq!(streamed_selected.len(), expected_selected.len());
    for (got, (want, &want_source)) in streamed_selected
        .iter()
        .zip(expected_selected.iter().zip(expected_selected.sources()))
    {
        assert_eq!(got.source, want_source);
        assert_eq!(got.diagram.id().unwrap(), want.id().unwrap());
    }

    // Sink error stops streaming immediately and preserves the caller error type.
    let mut seen = 0usize;
    let err = prepared
        .build_batches(&options, &serial, 2, |batch| {
            seen += batch.len();
            Err::<(), &'static str>("stop-now")
        })
        .unwrap_err();
    assert!(matches!(err, StreamBuildError::Sink("stop-now")));
    assert_eq!(seen, 2);

    // Explicit loop-momentum basis overrides resolve identically to build().
    let target = expected.get(0).unwrap();
    let alt_basis = target
        .loop_momentum_bases()
        .unwrap()
        .into_iter()
        .find(|b| b.loop_edges != target.loop_momentum_basis().loop_edges)
        .unwrap()
        .loop_edges;
    let target_name = target.name().unwrap().to_owned();
    let overridden = options
        .clone()
        .with_named_loop_momentum_basis(target_name, alt_basis.clone());
    let mut overridden_stream = Vec::new();
    prepared
        .build_batches(&overridden, &serial, 3, |batch| {
            overridden_stream.extend(batch);
            Ok::<_, ()>(())
        })
        .unwrap();
    assert_eq!(
        overridden_stream[0]
            .diagram
            .loop_momentum_basis()
            .loop_edges,
        alt_basis
    );
}
