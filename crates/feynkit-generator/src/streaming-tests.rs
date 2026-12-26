// Included inside generation.rs's existing #[cfg(test)] mod tests.
mod streaming_sink {
    use super::*;

    /// Every SM particle except the gluon, its ghost and the down quark.
    const NON_QCD: [&str; 38] = [
        "a", "Z", "W+", "W-", "ghA", "ghA~", "ghZ", "ghZ~", "ghWp", "ghWp~", "ghWm", "ghWm~",
        "ve", "ve~", "vm", "vm~", "vt", "vt~", "u", "u~", "c", "c~", "t", "t~", "s", "s~", "b",
        "b~", "H", "G0", "G+", "G-", "e-", "e+", "mu-", "mu+", "ta-", "ta+",
    ];

    pub(super) fn qcd_options(loops: usize) -> GenerationOptions {
        GenerationOptions::default()
            .with_loop_count(loops, loops)
            .unwrap()
            .graph_prefix("S")
            .projector(Atom::one())
            .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
            .with_graph_filter(GenerationFilter::ParticleVeto(
                NON_QCD.iter().map(|name| ParticleSelector::from(*name)).collect(),
            ))
    }

    fn renamed_dot(diagram: FeynmanDiagram) -> String {
        diagram.with_name("renamed").to_dot().unwrap()
    }

    type Streamed = Arc<Mutex<Vec<(usize, String, String)>>>;

    fn streamed(
        model: &Arc<Model>,
        process: &Process,
        options: GenerationOptions,
    ) -> (GenerationResult, Vec<(usize, String, String)>) {
        let store: Streamed = Arc::default();
        let sink_store = Arc::clone(&store);
        let options = options.diagram_sink(move |index, diagram| {
            let name = diagram.name().to_owned();
            let dot = diagram.with_name("renamed").to_dot().map_err(|e| e.to_string())?;
            sink_store.lock().unwrap().push((index, name, dot));
            Ok(())
        });
        let result = process.generate_diagrams(Arc::clone(model), &options).unwrap();
        let mut rows = std::mem::take(&mut *store.lock().unwrap());
        rows.sort();
        (result, rows)
    }

    #[test]
    fn streamed_diagrams_are_the_collected_ones_up_to_their_names() {
        let model = Arc::new(standard_model());
        for (incoming, outgoing) in [([21_i64], [21_i64]), ([1_i64], [1_i64])] {
            let process = Process::new(incoming, outgoing);
            let collected = process
                .generate_diagrams(Arc::clone(&model), &qcd_options(2).threads(1))
                .unwrap();
            assert!(collected.report.completed);
            assert!(collected.diagrams.len() > 5, "{}", collected.diagrams.len());
            let mut expected = collected
                .diagrams
                .iter()
                .cloned()
                .map(renamed_dot)
                .collect::<Vec<_>>();
            expected.sort();

            let (serial, rows) = streamed(&model, &process, qcd_options(2).threads(1));
            assert!(serial.diagrams.is_empty() && serial.groups.is_empty());
            assert!(serial.report.completed);
            assert_eq!(serial.report.retained_count, rows.len());
            assert_eq!(serial.report.topology_count, collected.report.topology_count);
            assert_eq!(
                serial.report.interaction_assignment_count,
                collected.report.interaction_assignment_count
            );
            let width = rows.len().saturating_sub(1).to_string().len();
            for (position, (index, name, _)) in rows.iter().enumerate() {
                assert_eq!(*index, position, "construction indices are 0..n");
                assert_eq!(*name, format!("S{index:0width$}"));
            }
            let mut got = rows.iter().map(|(_, _, dot)| dot.clone()).collect::<Vec<_>>();
            got.sort();
            assert_eq!(got, expected, "streamed DOTs == collected DOTs as multisets");

            let (_, parallel) = streamed(&model, &process, qcd_options(2).threads(3));
            assert_eq!(parallel, rows, "names and diagrams do not depend on the thread count");
        }
    }

    /// The sink calls of a streaming generation, in call order.
    fn sink_calls(
        model: &Arc<Model>,
        process: &Process,
        options: GenerationOptions,
    ) -> (GenerationResult, Vec<(usize, FeynmanDiagram)>) {
        let calls: Arc<Mutex<Vec<(usize, FeynmanDiagram)>>> = Arc::default();
        let sink_calls = Arc::clone(&calls);
        let options = options.diagram_sink(move |index, diagram| {
            sink_calls.lock().unwrap().push((index, diagram));
            Ok(())
        });
        let result = process
            .generate_diagrams(Arc::clone(model), &options)
            .unwrap();
        let calls = std::mem::take(&mut *calls.lock().unwrap());
        (result, calls)
    }

    /// A diagram apart from its name: (DOT under a fixed name, canonical key,
    /// symmetry factor, overall factor with its sign heads, numerator).
    type Row = (String, CanonicalDiagramKey, u64, String, String);

    fn row(diagram: &FeynmanDiagram) -> Row {
        (
            diagram.clone().with_name("renamed").to_dot().unwrap(),
            diagram.canonical_key().unwrap(),
            diagram.symmetry_factor(),
            diagram.overall_factor().to_canonical_string(),
            diagram.numerator().to_string(),
        )
    }

    #[test]
    fn canonically_named_streams_are_the_collected_diagrams() {
        let model = Arc::new(standard_model());
        for (incoming, outgoing) in [([21_i64], [21_i64]), ([1_i64], [1_i64])] {
            let process = Process::new(incoming, outgoing);
            let collected = process
                .generate_diagrams(Arc::clone(&model), &qcd_options(2).threads(1))
                .unwrap();
            assert!(collected.report.completed);
            assert!(collected.diagrams.len() > 5, "{}", collected.diagrams.len());
            for threads in [1, 4] {
                let options = qcd_options(2)
                    .threads(threads)
                    .stream_canonical_names(true);
                let (result, mut calls) = sink_calls(&model, &process, options);
                assert!(result.report.completed);
                assert!(result.diagrams.is_empty() && result.groups.is_empty());
                assert_eq!(result.report.retained_count, collected.diagrams.len());
                assert_eq!(result.report.topology_count, collected.report.topology_count);
                assert_eq!(
                    result.report.interaction_assignment_count,
                    collected.report.interaction_assignment_count
                );
                if threads == 1 {
                    let order = calls.iter().map(|(index, _)| *index).collect::<Vec<_>>();
                    assert_eq!(
                        order,
                        (0..collected.diagrams.len()).collect::<Vec<_>>(),
                        "one thread streams in the collected order"
                    );
                }
                calls.sort_by_key(|(index, _)| *index);
                assert_eq!(calls.len(), collected.diagrams.len());
                for (position, ((index, got), want)) in
                    calls.iter().zip(&collected.diagrams).enumerate()
                {
                    assert_eq!(*index, position, "indices are 0..n");
                    assert_eq!(got.name(), want.name(), "{threads} threads");
                    assert_eq!(row(got), row(want), "{}, {threads} threads", want.name());
                    assert_eq!(
                        got.to_dot().unwrap(),
                        want.to_dot().unwrap(),
                        "{}, {threads} threads: the DOT, name included",
                        want.name()
                    );
                }
            }
        }
    }

    #[test]
    fn streamed_multisets_do_not_depend_on_threads_or_cache_capacity() {
        let model = Arc::new(standard_model());
        let process = Process::new([21_i64], [21_i64]);
        let collected = process
            .generate_diagrams(Arc::clone(&model), &qcd_options(2).threads(1))
            .unwrap();
        assert!(collected.report.completed);
        let mut expected = collected.diagrams.iter().map(row).collect::<Vec<_>>();
        expected.sort();
        for threads in [1, 4] {
            for capacity in [0, 1] {
                let options = qcd_options(2)
                    .threads(threads)
                    .numerator_cache_capacity(capacity);
                let (result, calls) = sink_calls(&model, &process, options);
                assert!(result.report.completed);
                assert_eq!(result.report.retained_count, calls.len());
                let mut got = calls
                    .iter()
                    .map(|(_, diagram)| row(diagram))
                    .collect::<Vec<_>>();
                got.sort();
                assert_eq!(got, expected, "{threads} threads, capacity {capacity}");
            }
        }
    }

    #[test]
    fn parallel_streaming_workers_share_sharded_numerator_cache() {
        let model = Arc::new(standard_model());
        let process = Process::new([21_i64], [21_i64]);
        let generator = Generator::new(Arc::clone(&model));
        let cached = |generator: &Generator| {
            generator.numerators.interactions.len() + generator.numerators.propagators.len()
        };
        let parallel = qcd_options(1).threads(4).diagram_sink(|_, _| Ok(()));
        let result = generator
            .generate(&process, &parallel, GenerationType::Amplitude)
            .unwrap();
        assert!(result.report.completed && result.report.retained_count > 0);
        let after_parallel = cached(&generator);
        assert!(
            after_parallel > 0,
            "parallel workers populate and share the generator's sharded numerator cache"
        );
        assert!(
            generator.numerators.interactions.len() <= generator.numerators.capacity
                && generator.numerators.propagators.len() <= generator.numerators.capacity
        );
    }

    #[test]
    fn a_cancelled_canonical_order_streams_nothing() {
        let model = Arc::new(standard_model());
        let process = Process::new([21_i64], [21_i64]);
        let options = qcd_options(1)
            .threads(1)
            .stream_canonical_names(true)
            .progress(|update| {
                if update.stage == "stream_order" && update.completed == 1 {
                    crate::GenerationControl::Cancel
                } else {
                    crate::GenerationControl::Continue
                }
            });
        let (result, calls) = sink_calls(&model, &process, options);
        assert!(!result.report.completed);
        assert!(calls.is_empty());
        assert_eq!(result.report.retained_count, 0);
    }

    #[test]
    fn streaming_refuses_what_it_cannot_honour() {
        let model = Arc::new(standard_model());
        let process = Process::new([21_i64], [21_i64]);
        let sink = |options: GenerationOptions| options.diagram_sink(|_, _| Ok(()));
        let refused = [
            qcd_options(1).numerator_grouping(NumeratorGrouping::UpToSign(
                GraphGroupingOptions::default(),
            )),
            qcd_options(1).filter_zero_color(true),
            qcd_options(1).cancel_closed_loop_orientations(true),
            qcd_options(1).select_diagrams(["S0"]),
            qcd_options(1).veto_diagrams(["S0"]),
            qcd_options(1).forced_cuts([[EdgeId(0)]]),
            qcd_options(1).with_named_loop_momentum_basis("S0", [EdgeId(2)]),
        ];
        for options in refused {
            let error = process.generate_diagrams(Arc::clone(&model), &sink(options));
            assert!(
                matches!(error, Err(GenerationError::UnsupportedStreaming(_))),
                "{error:?}"
            );
        }
        let error = process.generate_cross_section(Arc::clone(&model), &sink(qcd_options(1)));
        assert!(matches!(error, Err(GenerationError::UnsupportedStreaming(_))), "{error:?}");
        let failing = qcd_options(1).diagram_sink(|index, _| Err(format!("disk full at {index}")));
        let error = process.generate_diagrams(Arc::clone(&model), &failing);
        assert!(matches!(error, Err(GenerationError::DiagramSink { .. })), "{error:?}");
    }
}
