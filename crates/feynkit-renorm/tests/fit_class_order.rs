//! The fit reads a class's data in its run's leg order (a record set states
//! its own; outgoing legs listed last): the basis elements' classes are
//! written in that order before the layout and the blocks compare classes
//! (`feynkit_renorm::orders::classes_in_fit_order`).

use feynkit_renorm::{
    functional::LocalFunctional, matching::Element, orders::classes_in_fit_order,
};

fn c(s: &str) -> Vec<String> {
    s.split_whitespace().map(str::to_owned).collect()
}

fn element(name: &str, classes: &[&str]) -> Element {
    Element {
        name: name.into(),
        functional: LocalFunctional::default(),
        classes: classes.iter().map(|x| c(x)).collect(),
        degree: Some(0),
        evanescent: false,
        flavour: None,
    }
}

/// A hermitian pair's elements (their unit spans a class and its conjugate,
/// listed in the basis's order) on the two classes in the records' order:
/// both classes relabelled, so that the fit sees the pair on both (on one
/// alone the two elements are proportional); a class not fitted is kept; two
/// fitted classes of the same fields in different orders are refused.
#[test]
fn element_classes_are_written_in_the_fitted_leg_order() {
    let els = vec![
        element("b1", &["gh_G D src_D", "gh_G Dbar src_Dbar"]),
        element("b2", &["gh_G D src_D", "gh_G Dbar src_Dbar"]),
        element("other", &["G G H Hdag"]),
    ];
    let fitted = vec![c("gh_G D src_D"), c("gh_G src_Dbar Dbar")];
    let out = classes_in_fit_order(&els, &fitted).unwrap();
    for e in &out[..2] {
        assert_eq!(e.classes, fitted, "{}", e.name);
    }
    assert_eq!(out[2].classes, vec![c("G G H Hdag")]);
    assert_eq!(out[0].name, "b1");
    // the class in the basis's own order is left as it is
    let same = classes_in_fit_order(&els, &[c("gh_G Dbar src_Dbar")]).unwrap();
    assert_eq!(same[0].classes, els[0].classes);
    // ambiguous: one fields set in two orders
    let err = classes_in_fit_order(&els, &[c("gh_G src_Dbar Dbar"), c("gh_G Dbar src_Dbar")])
        .unwrap_err();
    assert!(err.to_string().contains("different leg orders"), "{err}");
}
