//! Loader controls of the indexed Levi-Civita admission.
//!
//! - `dot_import_binds_the_epsilon_slot_order_of_its_model` (C7; runs by default, repository fixtures only): a
//!   canonical FeynKit DOT records the fingerprint of the model it was written from. The same model reads it back;
//!   a model that differs ONLY by a legal slot-order change of one `Epsilon` (both forms qualified for a run, both
//!   whole models admitted, different fingerprints) is refused with `DotModelFingerprintMismatch` by
//!   `FeynmanDiagram::from_dot_set` (the reader of the engine's `import graphs` for a file that names a fingerprint)
//!   and by `FeynmanDiagram::from_dot`. A compact DOT carries no fingerprint: it is unbound by design and is resolved
//!   against whichever model it is given. (An annotated DOT without the fingerprint is refused by
//!   `MissingDotAttribute`: covered in `feynkit-graph`; the engine's reader sends a file without the text
//!   `model_fingerprint` to its finalized runtime reader, which checks no fingerprint: not tested here.)

mod index_model_support;

use std::sync::Arc;

use feynkit_graph::{DiagramError, FeynmanDiagram};
use feynkit_model::Model;
use feynkit_renorm::index_model::admit_for_run;
use feynkit_renorm::index_model::lorentz::check_levi_civita;
use index_model_support::{COLOUR_SECTOR, fixture};
use serde_json::{Value, json};

// ------------------------------------------------------------------ helpers

/// `model` with the text of Lorentz structure `l` replaced.
fn with_structure(model: &Value, l: &str, text: &str) -> Value {
    let mut m = model.clone();
    let entry = m["lorentz_structures"]
        .as_array_mut()
        .expect("lorentz_structures")
        .iter_mut()
        .find(|x| x["name"] == l)
        .expect("the structure");
    entry["structure"] = json!(text);
    m
}

// ------------------------------------------------------------------ C7: a DOT is bound to its model

/// An `Epsilon` text of a four-vector rule, and the same tensor with its first two slots exchanged: both in
/// the qualified form, opposite values.
const EPSILON_A: &str = "Epsilon(Bar(idx(1,2)),Bar(idx(1,4)),Bar(idx(1,1)),Bar(idx(1,3)))";
const EPSILON_A_SWAPPED: &str = "Epsilon(Bar(idx(1,4)),Bar(idx(1,2)),Bar(idx(1,1)),Bar(idx(1,3)))";

/// A compact DOT of four external gluons at one vertex: the vertex is resolved to the model's only four-gluon rule.
const FOUR_G: &str = r#"digraph four_g { ext [style=invis]; ext -> a [particle="G"]; ext -> a [particle="G"]; a -> ext [particle="G"]; a -> ext [particle="G"]; }"#;

/// The colour sector with the first Lorentz structure `L2` of its four-gluon rule set to `epsilon`: the file
/// and FeynKit's model of it.
fn four_vector_model(epsilon: &str) -> (Value, Arc<Model>) {
    let m = with_structure(&fixture(COLOUR_SECTOR), "L2", epsilon);
    let text = serde_json::to_string(&m).expect("JSON");
    let model = Model::from_json(&text).unwrap_or_else(|e| panic!("format 2's parser: {e}"));
    (m, Arc::new(model))
}

#[test]
fn dot_import_binds_the_epsilon_slot_order_of_its_model() {
    // legal: both texts qualified with the rule's four vector legs, both whole models admitted for a run
    for e in [EPSILON_A, EPSILON_A_SWAPPED] {
        assert_eq!(
            check_levi_civita(e, "L2", Some(&[3_i64, 3, 3, 3][..])),
            Ok(true),
            "{e}"
        );
    }
    let (a_file, a) = four_vector_model(EPSILON_A);
    let (b_file, b) = four_vector_model(EPSILON_A_SWAPPED);
    if let Err(r) = admit_for_run(&a_file) {
        panic!("A: refused [{}] {}", r.name(), r.context);
    }
    if let Err(r) = admit_for_run(&b_file) {
        panic!("A': refused [{}] {}", r.name(), r.context);
    }
    let (fa, fb) = (a.fingerprint().to_string(), b.fingerprint().to_string());
    assert_ne!(
        fa, fb,
        "an Epsilon slot-order change leaves the model fingerprint unchanged"
    );
    println!("C7: fingerprint of A {fa}; of A' (slots 1 and 2 exchanged) {fb}");

    // a DOT written from A: the vertex is the Epsilon rule's, the DOT records A's fingerprint
    let rule = a
        .vertex_rule_id("S0_G_G_G_G")
        .expect("the four-vector rule");
    let diagram =
        FeynmanDiagram::from_dot(Arc::clone(&a), FOUR_G).expect("the compact DOT under A");
    assert!(
        diagram.vertices().any(|(_, v)| v.interaction == Some(rule)),
        "the vertex is not bound to the Epsilon rule"
    );
    let dot = diagram.to_dot().expect("the canonical DOT");
    assert!(
        dot.contains(&format!("model_fingerprint=\"{fa}\"")),
        "the DOT does not record A's fingerprint"
    );

    // positive: A reads its own DOT back, through the set reader and the single reader
    let set = FeynmanDiagram::from_dot_set(Arc::clone(&a), &dot).expect("A reads its own DOT");
    assert_eq!(set.len(), 1);
    assert_eq!(set[0].to_json().unwrap(), diagram.to_json().unwrap());
    let single = FeynmanDiagram::from_dot(Arc::clone(&a), &dot).expect("A reads its own DOT");
    assert_eq!(single.to_json().unwrap(), diagram.to_json().unwrap());

    // negative: A' (the slot exchange only) refuses the DOT by name, with both fingerprints
    let readers = [
        (
            "from_dot_set",
            FeynmanDiagram::from_dot_set(Arc::clone(&b), &dot).map(|v| v.len()),
        ),
        (
            "from_dot",
            FeynmanDiagram::from_dot(Arc::clone(&b), &dot).map(|_| 1),
        ),
    ];
    for (reader, result) in readers {
        match result {
            Err(DiagramError::DotModelFingerprintMismatch { serialized, actual }) => {
                assert_eq!(serialized, fa, "{reader}: the serialized fingerprint");
                assert_eq!(
                    actual.to_string(),
                    fb,
                    "{reader}: the supplied model's fingerprint"
                );
            }
            other => panic!("{reader}: a DOT of A read with A' gave {other:?}"),
        }
    }

    // unbound by design: the compact DOT names no model and is resolved against A' without a refusal
    let rebound =
        FeynmanDiagram::from_dot(Arc::clone(&b), FOUR_G).expect("the compact DOT under A'");
    let rule_b = b
        .vertex_rule_id("S0_G_G_G_G")
        .expect("the four-vector rule of A'");
    assert!(
        rebound
            .vertices()
            .any(|(_, v)| v.interaction == Some(rule_b))
    );
    assert!(
        rebound
            .to_dot()
            .unwrap()
            .contains(&format!("model_fingerprint=\"{fb}\""))
    );
}
