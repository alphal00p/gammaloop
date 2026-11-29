//! Inputs that used to panic, run for an unbounded time, fail with a
//! misleading message or be misread (review of stage C, findings on panics,
//! the split cost, foreign dimension symbols and wildcard names): each now
//! gives a typed error or the right result.

use std::collections::BTreeMap;

use feynkit_counterterm::{CountertermExtractor, CountertermRequest, ExtractionError};
use feynkit_generator::{GenerationFilter, GenerationOptions, LorentzSpaces, Process};
use feynkit_graph::{EdgeId, FeynmanDiagram, symbols};
use feynkit_model::{Model, VertexRole};
use idenso::{
    color::CS,
    dirac::{AGS, BmhvSpaces},
    representations::{Bispinor, ColorAdjoint, ColorFundamental},
};
use spenso::{
    network::library::symbolic::ETS,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, FunctionBuilder},
    symbol,
};

fn spaces() -> BmhvSpaces {
    BmhvSpaces::new(symbol!("hard_test::d"), symbol!("hard_test::dh")).unwrap()
}

fn extractor() -> CountertermExtractor {
    CountertermExtractor::new(
        spaces(),
        symbol!("hard_test::eps"),
        symbol!("hard_test::eta"),
    )
}

fn bubble() -> FeynmanDiagram {
    let options = GenerationOptions::default()
        .threads(1)
        .with_loop_count(1, 1)
        .unwrap();
    Process::new(["phi", "phi"], ["phi", "phi"])
        .generate_diagrams(Model::phi4(), &options)
        .unwrap()
        .diagrams
        .remove(0)
}

fn index(name: &str) -> Atom {
    Atom::var(symbol!(&format!("hard_test::{name}")))
}

/// The loop momentum of the bubble (edge 4), compact or with a full index.
fn k(component: Option<Atom>) -> Atom {
    let full = Minkowski {}.new_rep(spaces().full());
    let representation = match component {
        None => full.to_symbolic([]),
        Some(index) => full.to_symbolic([index]),
    };
    symbols::momentum().call((4, representation))
}

fn log_divergent(numerator: Atom) -> CountertermRequest {
    // Rank two over k^6: logarithmic.
    CountertermRequest::one_loop()
        .with_numerator(numerator)
        .with_edge_powers(BTreeMap::from([(EdgeId(4), 2)]))
}

fn colour_generator(adjoint: &str, row: &str, column: &str) -> Atom {
    FunctionBuilder::new(CS.t)
        .add_arg(ColorAdjoint {}.new_rep(8).to_symbolic([index(adjoint)]))
        .add_arg(ColorFundamental {}.new_rep(3).to_symbolic([index(row)]))
        .add_arg(
            ColorFundamental {}
                .new_rep(3)
                .dual()
                .to_symbolic([index(column)]),
        )
        .finish()
}

#[test]
fn a_repeated_upper_colour_index_is_an_error_not_a_panic() {
    let square = ETS.metric_literal(k(None), k(None));
    // (T^a)_(i j) (T^b)_(i k): the index i occurs twice as an upper index.
    let invalid =
        colour_generator("a", "i", "j") * colour_generator("b", "i", "k") * square.clone();
    let result = extractor().extract(&bubble(), &log_divergent(invalid));
    match result {
        Err(ExtractionError::InvalidNumerator(message)) => {
            assert!(message.contains("not self-dual"), "{message}");
        }
        other => panic!("expected InvalidNumerator, got {other:?}"),
    }
    // The contraction with the dual index is accepted.
    let valid = colour_generator("a", "i", "j") * colour_generator("b", "j", "k") * square;
    assert!(
        extractor()
            .extract(&bubble(), &log_divergent(valid))
            .is_ok()
    );
    // A self-dual index three times is refused as well.
    let a = Some(index("a"));
    let triple = k(a.clone()) * k(a.clone()) * k(a);
    assert!(matches!(
        extractor().extract(&bubble(), &log_divergent(triple)),
        Err(ExtractionError::InvalidNumerator(_))
    ));
}

#[test]
fn dimension_symbols_that_are_not_the_models_give_a_clear_error() {
    let model = Model::from_json(include_str!(
        "../../feynkit-model/tests/fixtures/schema_v2_example.json"
    ))
    .unwrap();
    let options = GenerationOptions::default()
        .threads(1)
        .lorentz_spaces(LorentzSpaces::Split)
        .with_loop_count(1, 1)
        .unwrap()
        .with_graph_filter(GenerationFilter::RoleCounts(
            [
                (VertexRole::Breaking, (0, Some(0))),
                (VertexRole::CtSingular, (0, Some(0))),
                (VertexRole::CtFinite, (0, Some(0))),
            ]
            .into(),
        ));
    let diagrams = Process::new(["G"], ["G"])
        .generate_diagrams(model, &options)
        .unwrap()
        .diagrams;
    assert!(!diagrams.is_empty());
    let foreign = CountertermExtractor::new(
        BmhvSpaces::new(symbol!("elsewhere::d"), symbol!("elsewhere::dh")).unwrap(),
        symbol!("elsewhere::eps"),
        symbol!("elsewhere::eta"),
    );
    for diagram in &diagrams {
        let error = foreign
            .extract(diagram, &CountertermRequest::one_loop())
            .unwrap_err();
        let message = error.to_string();
        assert!(
            matches!(error, ExtractionError::ForeignDimension { .. }),
            "{message}"
        );
        assert!(message.contains("elsewhere::d"), "{message}");
    }
}

/// `tr(gamma5 p1 p2 ... pn)` with full slashes of the external momenta times
/// `k^2`: `n` full gamma matrices to split.
fn axial_trace(n: usize) -> Atom {
    let full = Minkowski {}.new_rep(spaces().full());
    let bis = |m: usize| {
        Bispinor {}
            .new_rep(4)
            .to_symbolic([index(&format!("s{}", m % (n + 1)))])
    };
    let mut product = FunctionBuilder::new(AGS.gamma5)
        .add_arg(bis(0))
        .add_arg(bis(1))
        .finish();
    for m in 1..=n {
        let momentum = symbols::momentum().call((1 + m % 2, full.to_symbolic([])));
        product *= FunctionBuilder::new(AGS.gamma)
            .add_arg(bis(m))
            .add_arg(bis(m + 1))
            .add_arg(momentum)
            .finish();
    }
    product * ETS.metric_literal(k(None), k(None))
}

#[test]
fn exponential_splits_are_refused_above_the_limit() {
    let error = extractor()
        .extract(&bubble(), &log_divergent(axial_trace(14)))
        .unwrap_err();
    match error {
        ExtractionError::SplitLimit { units, limit, .. } => {
            assert_eq!((units, limit), (14, 12));
        }
        other => panic!("expected SplitLimit, got {other}"),
    }
    // Below the limit the word is computed; a lower limit refuses it.
    assert!(
        extractor()
            .extract(&bubble(), &log_divergent(axial_trace(6)))
            .is_ok()
    );
    assert!(matches!(
        extractor().extract(
            &bubble(),
            &log_divergent(axial_trace(6)).with_max_split_gammas(4)
        ),
        Err(ExtractionError::SplitLimit {
            units: 6,
            limit: 4,
            ..
        })
    ));
}

#[test]
fn names_ending_in_an_underscore_are_not_wildcards() {
    let square = ETS.metric_literal(k(None), k(None));
    let reference = extractor()
        .extract(&bubble(), &log_divergent(square.clone()))
        .unwrap()
        .n0()
        .unwrap()
        .expression()
        .clone();
    assert!(!reference.is_zero());
    // A coupling `g_` with the value 2: only g_ is replaced, not every scalar.
    let coupling = Atom::var(symbol!("hard_test::g_"));
    let other = Atom::var(symbol!("hard_test::h"));
    let n0 = extractor()
        .extract(
            &bubble(),
            &log_divergent(&coupling * &other * &square)
                .with_coupling_value(coupling.clone(), Atom::num(2)),
        )
        .unwrap()
        .n0()
        .unwrap()
        .expression()
        .clone();
    assert_eq!(
        (n0 - Atom::num(2) * &other * &reference).expand(),
        Atom::Zero
    );
    // A loop-momentum index `a_` is renamed literally in the reduction.
    let a = Some(index("a_"));
    let n0 = extractor()
        .extract(&bubble(), &log_divergent(k(a.clone()) * k(a)))
        .unwrap()
        .n0()
        .unwrap()
        .expression()
        .clone();
    assert_eq!((n0 - &reference).expand(), Atom::Zero);
}
