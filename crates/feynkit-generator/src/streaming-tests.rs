// Included inside generation.rs's existing #[cfg(test)] mod tests.
mod streaming_sink {
    use super::*;

    /// Every SM particle except the gluon, its ghost and the down quark.
    const NON_QCD: [&str; 38] = [
        "a", "Z", "W+", "W-", "ghA", "ghA~", "ghZ", "ghZ~", "ghWp", "ghWp~", "ghWm", "ghWm~",
        "ve", "ve~", "vm", "vm~", "vt", "vt~", "u", "u~", "c", "c~", "t", "t~", "s", "s~", "b",
        "b~", "H", "G0", "G+", "G-", "e-", "e+", "mu-", "mu+", "ta-", "ta+",
    ];

    fn qcd_options(loops: usize) -> GenerationOptions {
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
