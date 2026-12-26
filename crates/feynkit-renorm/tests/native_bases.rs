//! The gate of the native operator bases (`bases::native`): `Q`, `N` and the singular basis that
//! an order step's context uses, generated in Rust, equal to the frozen oracle's exported
//! fixtures (which remain only as this comparison) AS SPANS and ELEMENT BY ELEMENT (name and
//! position, classes, degree, value on two primes); the native files written for
//! `feynkit-mu-ladder --bases` read back by the order step's own reader to the same bases; and
//! planted errors in the reference (an element changed within the span, an element missing, an
//! element rescaled, two elements swapped) each refused by the element's name.
//!
//! The comparisons are written as JSON to `$O2_SMALL_EVIDENCE/<name>.json` when that variable is
//! set, and printed.

mod support;

use feynkit_renorm::{
    bases::native::{BasesComparison, Difference, OrderBases, compare, compare_order_bases},
    functional::{Density, LocalFunctional},
    matching::Basis,
    order_loop::{BasesPaths, basis_from_json, read_context, singular_basis_from_json},
    spec::Model,
};
use support::json;
use symbolica::atom::Atom;

fn evidence(name: &str, value: &serde_json::Value) {
    println!("{name}: {value:#}");
    if let Ok(dir) = std::env::var("O2_SMALL_EVIDENCE") {
        std::fs::write(
            std::path::Path::new(&dir).join(format!("{name}.json")),
            format!("{value:#}\n"),
        )
        .expect("the evidence file");
    }
}

/// The fixtures as the order step reads them (`read_context`'s readers).
fn reference(model: &Model) -> (Basis, Basis, Basis) {
    let q = basis_from_json(model, &json("bases/sm_one_family_counterterm_Q.json.gz")).unwrap();
    let n = basis_from_json(model, &json("bases/sm_one_family_breaking_N.json.gz")).unwrap();
    let s = singular_basis_from_json(model, &json("bases_rows/singular1.json.gz"), &q).unwrap();
    (q, n, s)
}

fn report(all: &[BasesComparison]) -> serde_json::Value {
    serde_json::Value::Array(all.iter().map(BasesComparison::to_json).collect())
}

#[test]
fn native_bases_equal_the_fixtures_as_spans_and_element_by_element() {
    let model = Model::builtin("sm_one_family").unwrap();
    let started = std::time::Instant::now();
    let native = OrderBases::generate(&model).unwrap();
    let generated = started.elapsed().as_secs_f64();
    let mine = native.as_matching();
    let theirs = reference(&model);
    let all = compare_order_bases(&model, &mine, &theirs).unwrap();
    let mut doc = report(&all);
    doc.as_array_mut()
        .unwrap()
        .push(serde_json::json!({"generation_seconds": generated}));
    evidence("native_vs_fixtures", &doc);
    for c in &all {
        assert!(c.spans_equal(), "spans: {:?}", c.verdict());
        assert!(c.elements_equal(), "elements: {:?}", c.verdict());
    }

    // the files written for `--bases <dir>`, read back by the order step's own reader
    let dir = std::env::temp_dir().join(format!("o2_small_native_bases_{}", std::process::id()));
    let paths = native.write(&model, "sm_one_family", &dir).unwrap();
    let paths = BasesPaths {
        counterterm: paths[0].clone(),
        breaking: paths[1].clone(),
        singular: paths[2].clone(),
    };
    for (got, want) in [
        (
            &paths.counterterm,
            "bases/sm_one_family_counterterm_Q.json.gz",
        ),
        (&paths.breaking, "bases/sm_one_family_breaking_N.json.gz"),
        (&paths.singular, "bases_rows/singular1.json.gz"),
    ] {
        assert_eq!(
            got,
            &dir.join(want),
            "the layout feynkit-mu-ladder --bases reads"
        );
    }
    let read = |p: &std::path::Path| -> serde_json::Value {
        let text = feynkit_renorm::order_loop::read_input_text(p, "native").unwrap();
        serde_json::from_str(&text).unwrap()
    };
    let q = basis_from_json(&model, &read(&paths.counterterm)).unwrap();
    let n = basis_from_json(&model, &read(&paths.breaking)).unwrap();
    let s = singular_basis_from_json(&model, &read(&paths.singular), &q).unwrap();
    let round = compare_order_bases(&model, &mine, &(q, n, s)).unwrap();
    evidence("native_files_read_back", &report(&round));
    for c in &round {
        c.verdict().unwrap();
    }
    // the order step's context: from the files and in memory
    read_context(&model, 2, &paths).unwrap();
    native.context(&model, 2).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
}

fn planted(base: &Basis, edit: impl FnOnce(&mut Vec<feynkit_renorm::matching::Element>)) -> Basis {
    let mut elements = base.elements.clone();
    edit(&mut elements);
    Basis::new(elements).unwrap()
}

#[test]
fn planted_errors_in_the_reference_are_refused_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let fields = model.fields();
    let fp = feynkit_renorm::fingerprint::Fingerprinter::new(
        &model,
        feynkit_renorm::exact::PrimeField::standard(),
        4,
    )
    .unwrap();
    let native = Basis::from_operator_basis(
        &feynkit_renorm::bases::counterterm_basis(&model, &fp, 1).unwrap(),
    );
    let fixture = reference(&model).0;
    // two neighbours of one class: the planted element and its partner
    let k = (0..fixture.elements.len() - 1)
        .find(|&k| fixture.elements[k].classes == fixture.elements[k + 1].classes && k > 3)
        .unwrap();
    let (name, partner) = (
        fixture.elements[k].name.clone(),
        fixture.elements[k + 1].name.clone(),
    );
    let mut out = Vec::new();

    // (a) changed within the span: element k -> element k + element k+1 (spans stay equal)
    let changed = planted(&fixture, |e| {
        let sum =
            e[k].functional.density().expression() + e[k + 1].functional.density().expression();
        e[k].functional =
            LocalFunctional::integrate(Density::from_expression(fields, &sum).unwrap()).unwrap();
    });
    let c = compare(&model, "Q, planted: changed", &native, &changed, &[4]).unwrap();
    out.push(c.to_json());
    assert!(c.spans_equal(), "a change within the span keeps the spans");
    assert_eq!(c.differences, vec![Difference::Value(name.clone())]);
    assert!(c.verdict().unwrap_err().contains(&name));

    // (b) missing: element k removed
    let missing = planted(&fixture, |e| {
        e.remove(k);
    });
    let c = compare(&model, "Q, planted: missing", &native, &missing, &[4]).unwrap();
    out.push(c.to_json());
    assert!(!c.spans_equal());
    assert!(
        c.differences
            .contains(&Difference::NotInReference(name.clone()))
    );
    assert!(
        c.differences
            .iter()
            .all(|d| matches!(d, Difference::NotInReference(_) | Difference::Order(..)))
    );
    assert!(c.verdict().unwrap_err().contains(&name));

    // (c) normalisation: element k times 2 (native = 1/2 x reference)
    let scaled = planted(&fixture, |e| {
        e[k].functional = LocalFunctional::integrate(
            e[k].functional
                .density()
                .scale(fields, &Atom::num(2))
                .unwrap(),
        )
        .unwrap();
    });
    let c = compare(&model, "Q, planted: rescaled", &native, &scaled, &[4]).unwrap();
    out.push(c.to_json());
    assert!(c.spans_equal());
    assert_eq!(
        c.differences,
        vec![Difference::Normalisation(name.clone(), "1/2".into())]
    );

    // (d) order: elements k and k+1 swapped
    let swapped = planted(&fixture, |e| e.swap(k, k + 1));
    let c = compare(&model, "Q, planted: swapped", &native, &swapped, &[4]).unwrap();
    out.push(c.to_json());
    assert!(c.spans_equal());
    assert_eq!(
        c.differences,
        vec![
            Difference::Order(name.clone(), k, k + 1),
            Difference::Order(partner.clone(), k + 1, k)
        ]
    );
    evidence("planted_errors", &serde_json::Value::Array(out));
}
