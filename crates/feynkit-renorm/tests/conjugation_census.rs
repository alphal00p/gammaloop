//! The radical rule's exposure: `model_values::conjugation_census` counts, in a written file, the
//! `complexconjugate`s whose argument holds a radical (directly or through internal parameters) and the couplings
//! they reach.

use feynkit_renorm::{
    model_values::{conjugation_agreement, conjugation_census},
};
use serde_json::json;

#[test]
fn the_census_finds_a_conjugated_radical_directly_through_parameters_and_in_a_laurent_term() {
    let doc = json!({
        "parameters": [
            {"name": "r3", "nature": "internal", "expression": "3^(1/2)"},
            {"name": "h", "nature": "internal", "expression": "2*r3"},
            {"name": "c", "nature": "internal", "expression": "complexconjugate(h)*g"},
            {"name": "g", "nature": "external", "parameter_type": "real", "expression": null},
            {"name": "z", "nature": "internal", "expression": "complexconjugate(g)"},
        ],
        "couplings": [
            {"name": "GC_1", "expression": "complexconjugate(3^(1/2)) + 3^(1/2)"},
            {"name": "GC_2", "expression": "c"},
            {"name": "GC_3", "expression": "z", "laurent": {"variable": "eps", "terms": {"0": "complexconjugate((1-g^2)^(1/2))"}}},
            {"name": "GC_4", "expression": "z*r3"},
        ],
    });
    let c = conjugation_census(&doc);
    assert_eq!(c.expressions, 9);
    assert_eq!(c.conjugations, 4);
    assert_eq!(c.radicals, 4);
    assert_eq!(
        c.radicands.iter().cloned().collect::<Vec<_>>(),
        vec!["(1-g^2)".to_owned(), "3".to_owned()]
    );
    assert_eq!(
        c.radical_parameters.iter().cloned().collect::<Vec<_>>(),
        vec!["c".to_owned(), "h".to_owned(), "r3".to_owned()]
    );
    assert_eq!(
        c.conjugated_radicals,
        vec![
            "parameter c: complexconjugate(h)".to_owned(),
            "coupling GC_1: complexconjugate(3^(1/2))".to_owned(),
            "coupling GC_3 laurent 0: complexconjugate((1-g^2)^(1/2))".to_owned(),
        ]
    );
    assert_eq!(
        c.couplings_reached.iter().cloned().collect::<Vec<_>>(),
        vec!["GC_1".to_owned(), "GC_2".to_owned(), "GC_3".to_owned()]
    );
    // by value: the reader before the rule for radicals (the Frobenius image) and the rule disagree on sqrt(3)
    // and on h = 2 sqrt(3) in every field at every point, and agree on sqrt(1 - g^2) (g real: 1 - g^2 is a square
    // by the reader's draw)
    let a = conjugation_agreement(&doc).unwrap();
    assert_eq!((a.arguments, a.evaluations), (3, 3 * 2 * 6));
    assert_eq!(a.disagreements.len(), 2 * 2 * 6);
    assert!(!a.disagreements.iter().any(|d| d.contains("(1-g^2)")));
}

