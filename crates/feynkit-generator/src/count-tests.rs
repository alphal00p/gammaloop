// Included inside generation.rs's existing #[cfg(test)] mod tests.
mod diagram_count {
    use super::streaming_sink::qcd_options;
    use super::*;

    /// The count equals the number of collected diagrams, and it builds
    /// numerators exactly when an option acts after construction.
    fn assert_count(model: &Arc<Model>, process: &Process, options: GenerationOptions) -> usize {
        let fast = options.diagram_input_conflict().is_none();
        let collected = process
            .generate_diagrams(Arc::clone(model), &options)
            .unwrap();
        assert!(collected.report.completed, "{options:?}");
        let stages = Arc::new(Mutex::new(BTreeSet::new()));
        let seen = Arc::clone(&stages);
        let counting = options.clone().progress(move |update| {
            seen.lock().unwrap().insert(update.stage);
            crate::GenerationControl::Continue
        });
        let count = process
            .count_diagrams(Arc::clone(model), &counting)
            .unwrap();
        assert_eq!(count, collected.diagrams.len(), "{options:?}");
        assert_eq!(
            stages.lock().unwrap().contains("numerators"),
            !fast,
            "the count builds numerators only when it has to: {options:?}"
        );
        count
    }

    #[test]
    fn counts_without_construction_equal_the_collected_counts() {
        let standard = Arc::new(standard_model());
        for (incoming, outgoing) in [([21_i64], [21_i64]), ([1_i64], [1_i64])] {
            let process = Process::new(incoming, outgoing);
            for loops in [1, 2] {
                for threads in [1, 4] {
                    let options = qcd_options(loops).threads(threads);
                    assert!(options.diagram_input_conflict().is_none());
                    assert!(assert_count(&standard, &process, options) > 0);
                }
            }
        }
        let yang_mills = Arc::new(Model::yang_mills());
        let gluon = Process::new(["g"], ["g"]);
        for loops in [1, 2] {
            let options = GenerationOptions::default()
                .with_loop_count(loops, loops)
                .unwrap()
                .threads(1);
            assert_count(&yang_mills, &gluon, options);
        }
        let scalar = Arc::new(scalar_model());
        for (outgoing, loops) in [(1, 1), (1, 2), (2, 0), (2, 1)] {
            let process = Process::new(["phi"], vec!["phi"; outgoing]);
            for self_loops in [false, true] {
                let options = GenerationOptions::default()
                    .with_loop_count(loops, loops)
                    .unwrap()
                    .allow_self_loops(self_loops)
                    .threads(2);
                assert_count(&scalar, &process, options);
            }
        }
    }

    #[test]
    fn counts_after_construction_equal_the_collected_counts() {
        let standard = Arc::new(standard_model());
        let quark = Process::new([1_i64], [1_i64]);
        let all = quark
            .generate_diagrams(Arc::clone(&standard), &qcd_options(2).threads(1))
            .unwrap();
        assert!(all.diagrams.len() > 3, "{}", all.diagrams.len());
        let names = all
            .diagrams
            .iter()
            .map(|diagram| diagram.name().to_owned())
            .collect::<Vec<_>>();
        let selected =
            qcd_options(2).select_diagrams([names[0].clone(), names[2].clone(), "none".to_owned()]);
        let vetoed = qcd_options(2).veto_diagrams([names[1].clone()]);
        assert_eq!(assert_count(&standard, &quark, selected.threads(1)), 2);
        assert_eq!(
            assert_count(&standard, &quark, vetoed.threads(4)),
            names.len() - 1
        );

        // Furry: the closed charged-fermion loop of a 1 -> 2 photon diagram
        // cancels against its reversal, so the count drops below the number
        // of diagram inputs.
        let qed = Arc::new(Model::qed());
        let photons = Process::new([22_i64], [22_i64, 22_i64]);
        let triangle = GenerationOptions::default()
            .with_loop_count(1, 1)
            .unwrap()
            .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
            .threads(1);
        let inputs = assert_count(&qed, &photons, triangle.clone());
        let cancelled = assert_count(
            &qed,
            &photons,
            triangle.cancel_closed_loop_orientations(true),
        );
        assert!(inputs > 0 && cancelled < inputs, "{cancelled} of {inputs}");

        let yang_mills = Arc::new(Model::yang_mills());
        let gluon = Process::new(["g"], ["g"]);
        let zero_color = GenerationOptions::default()
            .with_loop_count(1, 1)
            .unwrap()
            .filter_zero_color(true)
            .threads(1);
        assert_count(&yang_mills, &gluon, zero_color);

        let scalar = Arc::new(scalar_model());
        let decay = Process::new(["phi"], ["phi", "phi"]);
        let grouped = GenerationOptions::default()
            .with_loop_count(1, 1)
            .unwrap()
            .numerator_grouping(NumeratorGrouping::Identical(GraphGroupingOptions::default()))
            .threads(1);
        assert_count(&scalar, &decay, grouped);
    }

    #[test]
    fn cross_section_counts_equal_the_collected_counts() {
        let generator = Generator::new(scalar_model());
        let process = scalar_cross_section_process();
        let options = GenerationOptions::default()
            .with_loop_count(1, 1)
            .unwrap()
            .threads(1)
            .max_vertices(4);
        assert!(options.diagram_input_conflict().is_none());
        let generated = generator
            .generate(&process, &options, GenerationType::CrossSection)
            .unwrap();
        assert!(generated.report.completed && !generated.diagrams.is_empty());
        let count = generator
            .count_diagrams(&process, &options, GenerationType::CrossSection)
            .unwrap();
        assert_eq!(count, generated.diagrams.len());
    }

    #[test]
    fn counting_never_calls_the_diagram_sink() {
        let model = Arc::new(standard_model());
        let process = Process::new([21_i64], [21_i64]);
        let calls = Arc::new(std::sync::atomic::AtomicUsize::new(0));
        let sink_calls = Arc::clone(&calls);
        let options = qcd_options(1).threads(1).diagram_sink(move |_, _| {
            sink_calls.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            Ok(())
        });
        let count = process
            .count_diagrams(Arc::clone(&model), &options)
            .unwrap();
        let collected = process
            .generate_diagrams(Arc::clone(&model), &qcd_options(1).threads(1))
            .unwrap();
        assert!(count > 0);
        assert_eq!(count, collected.diagrams.len());
        assert_eq!(calls.load(std::sync::atomic::Ordering::Relaxed), 0);
    }

    #[test]
    fn cancelled_counts_are_refused() {
        let model = Arc::new(standard_model());
        let process = Process::new([21_i64], [21_i64]);
        for options in [
            qcd_options(1).cancellation_check(|| true),
            qcd_options(1)
                .filter_zero_color(true)
                .cancellation_check(|| true),
        ] {
            let counted = process.count_diagrams(Arc::clone(&model), &options);
            assert!(
                matches!(counted, Err(GenerationError::IncompleteCount)),
                "{counted:?}"
            );
        }
    }
}
