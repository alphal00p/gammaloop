//! Full physical equivalence of class refinement and particle-only enumeration.

use feynkit_generator::CutAmplitude;
use feynkit_generator::Orders;
use feynkit_generator::ParticleSelector;
use feynkit_generator::Restrict;
use feynkit_generator::VertexSelector;
use linnet::half_edge::generate::Dressed;
use linnet::half_edge::generate::GenerationError as EnumerationError;
use linnet::half_edge::generate::batch::HookMask;
use num_bigint::BigUint;
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::fs::File;
use std::io::BufWriter;
use std::io::Write as _;
use std::ops::ControlFlow;
use std::sync::Arc;
use std::sync::Mutex;
use std::time::Duration;
use std::time::Instant;

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use feynkit_generator::{
    Classes, GenerationControl, GenerationDressingView, GenerationError, Grouping, Loops, Naming,
    NumeratorOptions, Process, Request, Run, TopologyRules, Veto,
};
use feynkit_model::Model;
use num_rational::BigRational;

use super::cases::{Case, amplitude, plain};
use super::census::{Census, Scope};
use super::threads;

pub fn check(case: &Case) -> Census {
    let model = case.model();
    let request = case.request(&model);
    check_request(
        model,
        request,
        case.numerators(),
        case.grouping(),
        case.name,
    )
}

fn check_request(
    model: Model,
    request: Request,
    numerators: NumeratorOptions,
    grouping: Grouping,
    name: &str,
) -> Census {
    let started = Instant::now();
    let model = Arc::new(model);
    let mut particle_reference: Option<(Arc<Census>, Arc<Census>, _)> = None;
    for mode in [Classes::None, Classes::Auto] {
        let mut reference: Option<(Arc<Census>, Census, Arc<Census>, _)> = None;
        for (thread_index, count) in threads().into_iter().enumerate() {
            let context = format!("{name}: {mode:?} at {count} threads");
            let progress_context = context.clone();
            let last_progress = Mutex::new(Instant::now());
            let run = Run::default()
                .threads(count)
                .classes(mode)
                .progress(move |progress| {
                    let mut last = last_progress.lock().expect("oracle progress lock poisoned");
                    if last.elapsed() >= Duration::from_secs(5) {
                        eprintln!(
                            "{progress_context}: elapsed={:?}: progress {progress:?}",
                            started.elapsed()
                        );
                        *last = Instant::now();
                    }
                    GenerationControl::Continue
                });
            eprintln!(
                "{context}: elapsed={:?}: preparation begin",
                started.elapsed()
            );
            let prepared = request
                .generate(Arc::clone(&model), &run)
                .unwrap_or_else(|error| panic!("{context}: preparation: {error}"));
            assert!(
                prepared.report().completed,
                "{context}: incomplete preparation"
            );
            eprintln!(
                "{context}: elapsed={:?}: preparation done; count begin",
                started.elapsed()
            );
            let counts = request.count(Arc::clone(&model), &run).unwrap();
            assert!(counts.complete, "{context}: incomplete count");
            eprintln!("{context}: elapsed={:?}: count done", started.elapsed());
            // Compare physical totals separately from the intentionally different search work.
            let physical_totals = (
                (
                    counts.diagrams.clone(),
                    counts.sum_inv_aut.clone(),
                    counts.physical_weight.clone(),
                ),
                counts
                    .per_loop
                    .iter()
                    .map(|(&loops, row)| {
                        (
                            loops,
                            (
                                row.diagrams.clone(),
                                row.sum_inv_aut.clone(),
                                row.physical_weight.clone(),
                            ),
                        )
                    })
                    .collect::<BTreeMap<_, _>>(),
            );
            assert_eq!(
                counts.diagrams,
                BigUint::from(prepared.len()),
                "{context}: count"
            );
            let inverse: BigRational = prepared
                .iter()
                .map(|diagram| BigRational::new(1.into(), diagram.aut().into()))
                .sum();
            assert_eq!(counts.sum_inv_aut, inverse, "{context}: exact inverse Aut");

            let build_minimal = || {
                eprintln!(
                    "{context}: elapsed={:?}: Minimal build begin",
                    started.elapsed()
                );
                let minimal_built = prepared
                    .build(&numerators.clone().with_naming(Naming::None), &run)
                    .unwrap_or_else(|error| panic!("{context}: Minimal numerators: {error}"));
                eprintln!(
                    "{context}: elapsed={:?}: Minimal build done; group begin",
                    started.elapsed()
                );
                let minimal_set = minimal_built
                    .group(&grouping, &run)
                    .unwrap_or_else(|error| panic!("{context}: Minimal grouping: {error}"));
                eprintln!(
                    "{context}: elapsed={:?}: Minimal group done; census begin",
                    started.elapsed()
                );
                let census = Census::of(&minimal_set);
                eprintln!(
                    "{context}: elapsed={:?}: Minimal census done",
                    started.elapsed()
                );
                census
            };
            // Cover both cache orders without reconstructing any identical configuration.
            let minimal = (thread_index == 0).then(&build_minimal);
            eprintln!(
                "{context}: elapsed={:?}: Named build begin",
                started.elapsed()
            );
            let built = prepared
                .build(&numerators.clone().with_naming(Naming::prefix("D")), &run)
                .unwrap_or_else(|error| panic!("{context}: numerators: {error}"));
            eprintln!(
                "{context}: elapsed={:?}: Named build done; ungrouped census begin",
                started.elapsed()
            );
            let ungrouped = Arc::new(Census::of(&built));
            eprintln!(
                "{context}: elapsed={:?}: Named ungrouped census done",
                started.elapsed()
            );
            let named = if matches!(grouping, Grouping::None) {
                drop(built);
                Arc::clone(&ungrouped)
            } else {
                eprintln!(
                    "{context}: elapsed={:?}: Named group begin",
                    started.elapsed()
                );
                let grouped = built
                    .group(&grouping, &run)
                    .unwrap_or_else(|error| panic!("{context}: grouping: {error}"));
                eprintln!(
                    "{context}: elapsed={:?}: Named group done; census begin",
                    started.elapsed()
                );
                let census = Arc::new(Census::of(&grouped));
                eprintln!(
                    "{context}: elapsed={:?}: Named grouped census done",
                    started.elapsed()
                );
                census
            };
            assert!(named.report.completed, "{context}: incomplete grouping");
            let minimal = minimal.unwrap_or_else(build_minimal);
            eprintln!(
                "{context}: elapsed={:?}: physical comparisons begin",
                started.elapsed()
            );
            named.assert_minimal(&minimal, &context);
            drop(prepared);
            named.assert_group_sources(&ungrouped, &context);
            assert_eq!(
                &counts.diagrams,
                &(&ungrouped.report.zero_numerator_count + ungrouped.diagrams.len()),
                "{context}: retained and zero-color diagrams"
            );
            // The zero-color filter removes physical weight that the count still has.
            if !numerators.filter_zero_color {
                let physical_weight: BigRational = ungrouped
                    .diagrams
                    .iter()
                    .map(|diagram| {
                        BigRational::new(
                            diagram.weight.numerator().to_string().parse().unwrap(),
                            diagram.weight.denominator().to_string().parse().unwrap(),
                        )
                    })
                    .sum();
                assert_eq!(
                    counts.physical_weight, physical_weight,
                    "{context}: exact signed count weight"
                );
            }
            eprintln!(
                "{context}: elapsed={:?}: physical comparisons done",
                started.elapsed()
            );
            if let Ok(directory) = env::var("FEYNKIT_ORACLE_DUMP") {
                eprintln!("{context}: elapsed={:?}: dump begin", started.elapsed());
                fs::create_dir_all(&directory).unwrap();
                let prefix = format!("{directory}/{name}.classes-{mode:?}-t{count}");
                for (census, suffix) in [(&named, "json"), (&ungrouped, "sources.json")] {
                    if suffix == "sources.json" && Arc::ptr_eq(&named, &ungrouped) {
                        fs::copy(format!("{prefix}.json"), format!("{prefix}.{suffix}")).unwrap();
                        continue;
                    }
                    let file = File::create(format!("{prefix}.{suffix}")).unwrap();
                    let mut output = BufWriter::new(file);
                    census.write_exact_dump(&mut output).unwrap();
                    output.flush().unwrap();
                }
                eprintln!("{context}: elapsed={:?}: dump done", started.elapsed());
            }
            eprintln!(
                "{context}: elapsed={:?}: thread comparison begin",
                started.elapsed()
            );
            if let Some((previous, previous_minimal, previous_sources, previous_totals)) =
                &reference
            {
                named.assert_same(previous, Scope::Exact, &context);
                minimal.assert_same(previous_minimal, Scope::Exact, &context);
                ungrouped.assert_same(previous_sources, Scope::Exact, &context);
                assert_eq!(
                    &physical_totals, previous_totals,
                    "{context}: per-loop physical totals"
                );
            } else {
                reference = Some((named, minimal, ungrouped, physical_totals));
            }
        }
        let (named, _, sources, totals) = reference.expect("a thread count");
        if let Some((particles, particle_sources, particle_totals)) = &particle_reference {
            assert_eq!(
                &totals, particle_totals,
                "{name}: Auto vs None per-loop physical totals"
            );
            named.assert_class_outputs(
                particles,
                (&sources, particle_sources),
                &format!("{name}: Auto vs None"),
            );
        } else {
            particle_reference = Some((named, sources, totals));
        }
    }
    let (reference, sources, _) = particle_reference.expect("particle-only reference");
    drop(sources);
    Arc::try_unwrap(reference).unwrap()
}

/// The historical unrestricted SM workload; do not substitute the QED-capped oracle case.
#[test]
fn unrestricted_sm_uudd_retains_every_original_rule() {
    check(&amplitude(
        "sm_uudd_L1",
        Model::standard_model,
        &["u", "u~"],
        &["d", "d~"],
        1,
        plain,
    ));
}

#[test]
fn mass_selective_vetoes_preserve_physical_content() {
    for (name, make_model, particle) in [
        ("qed_ase_L2", Model::qed as fn() -> Model, "a"),
        ("qcd_gse_L2", Model::qcd as fn() -> Model, "g"),
    ] {
        for veto in [
            Veto::default(),
            Veto::massive(),
            Veto::massless(),
            Veto::all(),
        ] {
            for kind in 0..3 {
                let model = make_model();
                let request = Process::new([particle], [particle]).amplitude(Loops::total(2..=2));
                let topology = TopologyRules::new()
                    .with_self_loops(true)
                    .with_zero_flow_edges(true);
                let topology = match kind {
                    0 => topology.with_self_energies(veto),
                    1 => topology.with_tadpoles(veto),
                    _ => topology.with_snails(veto),
                };
                check_request(
                    model,
                    request.with_topology(topology),
                    NumeratorOptions::default(),
                    Grouping::None,
                    &format!("{name}-veto-{kind}-{veto:?}"),
                );
            }
        }
    }
}

#[test]
fn restrictions_preserve_original_ids_and_empty_intersections() {
    let model = Model::qed();
    let ids = [11, 22].map(|pdg| {
        ParticleSelector::by_id(&model, model.particle_id_by_pdg(pdg).unwrap()).unwrap()
    });
    let sparse = (1..model.vertex_rules().len())
        .step_by(2)
        .map(|index| model.vertex_rule_id_at(index).unwrap())
        .collect::<Vec<_>>();
    let vertices = sparse
        .iter()
        .map(|&id| VertexSelector::by_id(&model, id).unwrap())
        .collect::<Vec<_>>();
    for (name, restriction) in [
        ("all", Restrict::new()),
        ("pdg", Restrict::new().only_particles([11_i64, 22_i64])),
        ("id", Restrict::new().only_particles(ids)),
        ("exclude", Restrict::new().exclude_particles([13_i64])),
        (
            "empty-particles",
            Restrict::new().only_particles(Vec::<ParticleSelector>::new()),
        ),
        (
            "empty-vertices",
            Restrict::new().only_vertices(Vec::<VertexSelector>::new()),
        ),
        (
            "external-excluded",
            Restrict::new().exclude_particles([22_i64]),
        ),
        ("sparse-rules", Restrict::new().only_vertices(vertices)),
    ] {
        let request = Process::new(["a"], ["a"])
            .amplitude(Loops::total(1..=1))
            .with_topology(TopologyRules::new().with_self_loops(false))
            .with_restrict(restriction);
        if name == "sparse-rules" {
            for mode in [Classes::None, Classes::Auto] {
                let diagrams = request
                    .clone()
                    .generate(
                        model.clone().into(),
                        &Run::default().threads(1).classes(mode),
                    )
                    .unwrap();
                assert!(!diagrams.is_empty());
                assert!(
                    diagrams
                        .iter()
                        .flat_map(|diagram| diagram.rules())
                        .all(|rule| sparse.contains(&rule)),
                    "preserve original rule IDs"
                );
            }
        }
        check_request(
            model.clone(),
            request,
            NumeratorOptions::default(),
            Grouping::None,
            &format!("restriction-{name}"),
        );
    }
}

#[test]
fn cut_amplitude_orders_and_unresolved_membership_preserve_class_content() {
    for name in ["xs_qed_aaee_L2", "xs_qed_eeaa_L2"] {
        let case = Case::named(name);
        for left_right in [false, true] {
            for unresolved in [false, true] {
                let model = case.model();
                let request = case.request(&model);
                let cuts = request
                    .cuts()
                    .clone()
                    .with_symmetrize_left_right(left_right)
                    .with_cut_amplitude(CutAmplitude {
                        orders: Orders::new().min("QED", 2),
                        ..CutAmplitude::default()
                    });
                let orders = if unresolved {
                    Orders::new().perturbative("QED", 1)
                } else {
                    Orders::new()
                };
                check_request(
                    model,
                    request.with_cuts(cuts).with_orders(orders),
                    NumeratorOptions::default(),
                    Grouping::None,
                    &format!("{name}-lr-{left_right}-unresolved-{unresolved}"),
                );
            }
        }
    }
}

#[test]
fn hereditary_particle_dressing_hooks_wait_for_class_refinement() {
    let model = Arc::new(Model::qed());
    let photon = model.particle_id_by_pdg(22).unwrap();
    let electron = model.particle_id_by_pdg(11).unwrap();
    let positron = model.particle_id_by_pdg(-11).unwrap();
    let allowed = [photon, electron, positron];
    let base = Process::new(["a"], ["a"]).amplitude(Loops::total(2..=2));
    let numerators = NumeratorOptions::default().with_naming(Naming::prefix("D"));
    let reference = base
        .clone()
        .with_restrict(Restrict::new().only_particles([11_i64, -11, 22]));
    let run = Run::default().threads(1).classes(Classes::None);
    let expected = reference
        .generate(Arc::clone(&model), &run)
        .unwrap()
        .build(&numerators, &run)
        .unwrap();
    let expected = Census::of(&expected);
    assert!(!expected.diagrams.is_empty());
    for classes in [Classes::None, Classes::Auto] {
        for deferred in [false, true] {
            for opt_in in [false, true] {
                let class_visits = Arc::new(AtomicUsize::new(0));
                let observed = Arc::clone(&class_visits);
                let predicate = move |view: &GenerationDressingView<'_>| {
                    if view.has_class_edges() {
                        assert!(opt_in, "particle-only hook saw a class");
                        observed.fetch_add(1, Ordering::Relaxed);
                    }
                    // Once assigned, a forbidden particle cannot disappear in an extension.
                    // A class is undecided while at least one allowed refinement remains.
                    view.edges()
                        .enumerate()
                        .all(|(edge, _)| match view.field(edge) {
                            None => true,
                            Some(Dressed::Particle(particle)) => allowed.contains(particle),
                            Some(Dressed::Class(members)) => {
                                members.iter().any(|p| allowed.contains(p))
                            }
                        })
                };
                let request = base.clone().with_class_dressings(opt_in);
                let request = if deferred {
                    request.deferred_hooks(
                        HookMask {
                            dressings: true,
                            ..HookMask::default()
                        },
                        move |requests| {
                            ControlFlow::Continue(
                                requests
                                    .iter()
                                    .map(|request| {
                                        request.reply(predicate(&request.dressing().unwrap()))
                                    })
                                    .collect(),
                            )
                        },
                    )
                } else {
                    request.prune_dressings(predicate)
                };
                let run = Run::default()
                    .threads(1)
                    .classes(classes)
                    .check_heredity(true);
                let actual = request
                    .generate(Arc::clone(&model), &run)
                    .unwrap()
                    .build(&numerators, &run)
                    .unwrap();
                assert!(actual.report().completed);
                let actual = Census::of(&actual);
                actual.assert_class_equivalent(&expected, (&actual, &expected), "particle hook");
                assert_eq!(
                    class_visits.load(Ordering::Relaxed) > 0,
                    opt_in && classes == Classes::Auto
                );
            }
        }
    }
}

#[test]
fn deferred_particle_hooks_reject_invalid_reply_batches() {
    #[derive(Clone, Copy, Debug)]
    enum InvalidBatch {
        Missing,
        Extra,
        Reordered,
    }

    let model = Arc::new(Model::qed());
    for threads in [1, 4] {
        for invalid in [
            InvalidBatch::Missing,
            InvalidBatch::Extra,
            InvalidBatch::Reordered,
        ] {
            let corrupted = Arc::new(AtomicBool::new(false));
            let observed = Arc::clone(&corrupted);
            let request = Process::new(["a"], ["a"])
                .amplitude(Loops::total(2..=2))
                .deferred_hooks(
                    HookMask {
                        skeletons: true,
                        dressings: true,
                        select: true,
                    },
                    move |requests| {
                        assert!(requests.iter().all(|request| {
                            request
                                .dressing()
                                .is_none_or(|view| !view.has_class_edges())
                        }));
                        let mut replies = requests
                            .iter()
                            .map(|request| request.reply(true))
                            .collect::<Vec<_>>();
                        // Wait for distinct tickets so all three corruptions exercise
                        // the same multi-request boundary, including in serial runs.
                        if replies.len() >= 2 {
                            observed.store(true, Ordering::Relaxed);
                            match invalid {
                                InvalidBatch::Missing => {
                                    replies.pop();
                                }
                                InvalidBatch::Extra => replies.push(replies[0]),
                                InvalidBatch::Reordered => replies.swap(0, 1),
                            }
                        }
                        ControlFlow::Continue(replies)
                    },
                );
            let run = Run::default().threads(threads).classes(Classes::Auto);
            let result = request.generate(Arc::clone(&model), &run);
            assert!(corrupted.load(Ordering::Relaxed), "{invalid:?}, {threads}");
            assert!(
                matches!(
                    result,
                    Err(GenerationError::Enumeration(EnumerationError::InvalidReply))
                ),
                "{invalid:?}, {threads}"
            );
        }
    }
}
