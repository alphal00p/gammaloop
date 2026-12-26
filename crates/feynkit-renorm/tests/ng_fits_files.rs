//! The basis files of an order step carry the flavour structure of every element
//! (`order_loop::order_step::basis_element`, `element_flavour`).

mod ng_fits_support;
mod support;

use feynkit_renorm::{bases::all_order_basis_on, classes::canonical, spec::Model};
use ng_fits_support::*;
use symbolica::atom::AtomCore;

/// `order_step.rs` reads the flavour structure of an exported basis element (`basis_element`): the word
/// of a flavoured element of `sm_ng` is read back; refused by name: an element of `sm_ng` without its
/// word (`FlavourStructureMissing`), a word on a model without flavour matrices, an unknown letter, a
/// chain of the wrong type, a power of `N_g` (`FlavourStructureType`); the oracle's one-family export
/// (no `flavour` key) reads as before.
#[test]
fn the_basis_reader_reads_the_flavour_structure_of_an_element() {
    use feynkit_renorm::order_loop::basis_element;
    use serde_json::json;
    let ng = sm_ng(1);
    let lead = canonical(&ng, &class(&["Qbar", "U", "Hdag"]));
    let basis = all_order_basis_on(&ng, 0, 1, Some(&[lead])).unwrap();
    let e = basis
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|s| s.degree() == 1))
        .unwrap();
    let text = feynkit_renorm::store::to_oracle_text(
        &e.functional.density().expression().to_canonical_string(),
    );
    let word = e.flavour.as_ref().unwrap().to_string();
    let doc = |flavour: Option<&str>| {
        let mut v = json!({"name": e.name, "class": e.leg_class, "classes": e.classes, "degree": e.degree,
            "density": text});
        if let Some(w) = flavour {
            v["flavour"] = json!(w);
        }
        v
    };
    let read = basis_element(&ng, &doc(Some(&word)), false).unwrap();
    assert_eq!(
        read.flavour.as_ref().map(ToString::to_string),
        Some(word.clone())
    );
    let refused = |v: serde_json::Value, name: &str| {
        let e = basis_element(&ng, &v, false).unwrap_err();
        assert!(e.contains(name), "{e}");
    };
    refused(doc(None), "FlavourStructureMissing");
    refused(doc(Some("[y_bogus]_(0,0)")), "FlavourStructureType");
    refused(doc(Some("[y_d]_(0,0)")), "FlavourStructureType");
    refused(doc(Some("N_g^1 [y_u]_(0,0)")), "FlavourStructureType");
    refused(doc(Some("[y_u]_(1,0)")), "FlavourStructureType");
    refused(doc(Some("Tr(y_u y_u^dag)")), "FlavourStructureType");
    // the one-family export (oracle): no flavour key, read as before; a word there is refused
    let one = Model::builtin("sm_one_family").unwrap();
    let q = support::json("bases/sm_one_family_counterterm_Q.json.gz");
    let first = &q["elements"][0];
    assert!(basis_element(&one, first, false).unwrap().flavour.is_none());
    let mut planted = first.clone();
    planted["flavour"] = json!("1");
    let e = basis_element(&one, &planted, false).unwrap_err();
    assert!(e.contains("FlavourStructureType"), "{e}");
}

