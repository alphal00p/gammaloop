//! The streaming route (`GenerationOptions::diagram_sink`) with the BMHV
//! diagram signs.
//! For processes of the one-family BMHV model with anticommuting ghosts and
//! BRST sources, the streamed diagrams must equal the collected ones up to
//! their names: the DOT (numerator, overall factor with its sign heads) and,
//! explicitly, the Grassmann sign and the evaluated overall factor.

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

use feynkit_generator::{GenerationFilter, GenerationOptions, GrassmannSignMode, Process};
use feynkit_graph::FeynmanDiagram;
use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_model::Model;
use symbolica::atom::{Atom, AtomCore};
use symbolica::{function, symbol};

const SIGN_HEADS: [&str; 3] = [
    "InternalFermionLoopSign",
    "ExternalFermionOrderingSign",
    "GrassmannSign",
];

fn native_model() -> Model {
    Model::from_json(include_str!("fixtures/bmhv_native_v2.json")).unwrap()
}

fn orders(entries: &[(&str, usize)]) -> GenerationFilter {
    GenerationFilter::CouplingOrders(
        entries
            .iter()
            .map(|(name, value)| ((*name).to_owned(), (*value, Some(*value))))
            .collect::<BTreeMap<_, _>>(),
    )
}

fn options(loops: usize) -> GenerationOptions {
    let options = GenerationOptions::default()
        .with_loop_count(loops, loops)
        .unwrap();
    if loops > 0 {
        options.with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
    } else {
        options
    }
}

/// The Grassmann sign of a diagram, whichever heads carry it.
fn grassmann_sign(diagram: &FeynmanDiagram) -> i64 {
    let factor = diagram.overall_factor();
    let mut unsigned = factor.clone();
    for head in SIGN_HEADS {
        let pattern = function!(
            symbol!(&format!("feynkit_generator_factor::{head}")),
            Atom::var(symbol!("x_"))
        );
        unsigned = unsigned
            .replace(pattern.to_pattern())
            .with(Atom::one().to_pattern());
    }
    let ratio =
        evaluate_overall_factor(factor.as_view()) / evaluate_overall_factor(unsigned.as_view());
    if ratio == Atom::num(1) {
        1
    } else if ratio == Atom::num(-1) {
        -1
    } else {
        panic!("{factor} is not a signed bookkeeping factor")
    }
}

/// (renamed DOT, Grassmann sign, evaluated overall factor, numerator) of a diagram.
fn row(diagram: &FeynmanDiagram) -> (String, i64, String, String) {
    let sign = grassmann_sign(diagram);
    let factor = evaluate_overall_factor(diagram.overall_factor().as_view()).to_canonical_string();
    let numerator = format!("{}", diagram.numerator());
    let dot = diagram.clone().with_name("renamed").to_dot().unwrap();
    (dot, sign, factor, numerator)
}

type Rows = Vec<(String, i64, String, String)>;

fn collected(model: &Model, inc: &[&str], out: &[&str], options: &GenerationOptions) -> Rows {
    let result = Process::new(inc.iter().copied(), out.iter().copied())
        .generate_diagrams(model.clone(), options)
        .unwrap();
    assert!(result.report.completed);
    let mut rows = result.diagrams.iter().map(row).collect::<Vec<_>>();
    rows.sort();
    rows
}

fn streamed(model: &Model, inc: &[&str], out: &[&str], options: &GenerationOptions) -> Rows {
    let store: Arc<Mutex<Rows>> = Arc::default();
    let sink_store = Arc::clone(&store);
    let options = options.clone().diagram_sink(move |_, diagram| {
        sink_store.lock().unwrap().push(row(&diagram));
        Ok(())
    });
    let result = Process::new(inc.iter().copied(), out.iter().copied())
        .generate_diagrams(model.clone(), &options)
        .unwrap();
    assert!(result.report.completed);
    assert!(result.diagrams.is_empty());
    let mut rows = std::mem::take(&mut *store.lock().unwrap());
    assert_eq!(result.report.retained_count, rows.len());
    rows.sort();
    rows
}

#[test]
fn streamed_bmhv_diagrams_and_signs_equal_the_collected_ones() {
    let model = native_model();
    let delta = |value| orders(&[("DELTA", value)]);
    let source = |delta| orders(&[("SRC", 1), ("DELTA", delta)]);
    #[rustfmt::skip]
    let cases: Vec<(&[&str], &[&str], GenerationOptions)> = vec![
        (&["ghG", "Q1"], &["Q1"], options(1).with_graph_filter(delta(1)).grassmann_leg_order([0, 2, 1])),
        (&["ghG"], &["G"], options(1).with_graph_filter(delta(1)).grassmann_leg_order([0, 1])),
        (&["rhoG", "ghG"], &[], options(1).with_graph_filter(source(0)).grassmann_leg_order([0, 1])),
        (&["ghG", "ghG", "Q1"], &["RQ1"], options(1).with_graph_filter(delta(1))),
        (&["G"], &["G"], options(1)),
        (&["Q1"], &["Q1"], options(1)),
        (&["ghG", "ghG"], &["ghG", "ghG"], options(1).max_vertices(4)),
        (&["Q1", "Q1~"], &["Q1", "Q1~"], options(1).max_vertices(4).with_graph_filter(orders(&[("QCD", 4), ("GW", 0), ("GY", 0), ("YUK", 0)])).grassmann_signs(GrassmannSignMode::Wick)),
    ];
    let mut signs = BTreeMap::<i64, usize>::new();
    let mut total = 0;
    for (inc, out, options) in cases {
        let label = format!("{inc:?} -> {out:?}");
        let expected = collected(&model, inc, out, &options.clone().threads(1));
        assert!(!expected.is_empty(), "{label}: no diagrams");
        let serial = streamed(&model, inc, out, &options.clone().threads(1));
        assert_eq!(serial.len(), expected.len(), "{label}: count");
        for (got, want) in serial.iter().zip(&expected) {
            assert_eq!(got.1, want.1, "{label}: Grassmann sign");
            assert_eq!(got.2, want.2, "{label}: overall factor");
            assert_eq!(got.3, want.3, "{label}: numerator");
        }
        assert_eq!(serial, expected, "{label}: streamed DOTs == collected DOTs");
        let parallel = streamed(&model, inc, out, &options.clone().threads(3));
        assert_eq!(parallel, expected, "{label}: three threads");
        for r in &expected {
            *signs.entry(r.1).or_default() += 1;
        }
        total += expected.len();
        eprintln!(
            "{label}: {} diagrams, streamed == collected",
            expected.len()
        );
    }
    eprintln!("total {total}, Grassmann signs {signs:?}");
    // Not vacuous: both signs occur among the compared diagrams.
    assert!(signs.get(&-1).is_some_and(|n| *n > 0) && signs.get(&1).is_some_and(|n| *n > 0));
}

/// With canonical stream names, every streamed diagram is the collected
/// diagram of the same index, name included: the streamed DOTs are the
/// collected DOTs, byte for byte, at any thread count.
#[test]
fn canonically_named_bmhv_streams_reproduce_the_collected_dots() {
    let model = native_model();
    let delta = |value| orders(&[("DELTA", value)]);
    #[rustfmt::skip]
    let cases: Vec<(&[&str], &[&str], GenerationOptions)> = vec![
        (&["ghG", "Q1"], &["Q1"], options(1).with_graph_filter(delta(1)).grassmann_leg_order([0, 2, 1])),
        (&["G"], &["G"], options(1)),
        (&["Q1", "Q1~"], &["Q1", "Q1~"], options(1).max_vertices(4).with_graph_filter(orders(&[("QCD", 4), ("GW", 0), ("GY", 0), ("YUK", 0)])).grassmann_signs(GrassmannSignMode::Wick)),
    ];
    for (inc, out, options) in cases {
        let label = format!("{inc:?} -> {out:?}");
        let process = Process::new(inc.iter().copied(), out.iter().copied());
        let collected = process
            .generate_diagrams(model.clone(), &options.clone().threads(1))
            .unwrap();
        assert!(collected.report.completed);
        assert!(!collected.diagrams.is_empty(), "{label}: no diagrams");
        let expected = collected
            .diagrams
            .iter()
            .enumerate()
            .map(|(index, diagram)| (index, diagram.to_dot().unwrap()))
            .collect::<Vec<_>>();
        for threads in [1, 3] {
            let store: Arc<Mutex<Vec<(usize, String)>>> = Arc::default();
            let sink_store = Arc::clone(&store);
            let streaming = options
                .clone()
                .threads(threads)
                .stream_canonical_names(true)
                .diagram_sink(move |index, diagram| {
                    let dot = diagram.to_dot().map_err(|error| error.to_string())?;
                    sink_store.lock().unwrap().push((index, dot));
                    Ok(())
                });
            let result = process
                .generate_diagrams(model.clone(), &streaming)
                .unwrap();
            assert!(result.report.completed && result.diagrams.is_empty());
            let mut got = std::mem::take(&mut *store.lock().unwrap());
            got.sort();
            assert_eq!(got, expected, "{label}, {threads} threads");
        }
    }
}
