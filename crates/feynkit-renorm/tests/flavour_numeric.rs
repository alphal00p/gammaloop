//! THE NUMERIC FLAVOUR CHECK (`networks::verify::verify_flavour`) on the five-space test model of `ng_flavour_support`
//! with its concrete model `sm_ng_n3` (`N_g = 3`, exact random Yukawa tables): every graph of the test classes passes
//! with 0 mismatches and one tables digest; the walk that reads one chain backwards, the walk that drops `N_g` and the
//! walk that exchanges two equal-weight trace words, plants of the production code, are counted as mismatches on the
//! terms and on the written lines.

mod ng_flavour_support;

use feynkit_renorm::networks::build::{NetModel, Plant};
use feynkit_renorm::networks::verify::{FlavourCheck, verify_flavour};
use ng_flavour_support::*;

/// The numeric check of one class (its written files rebuilt in memory) with the numeric concrete model.
fn numeric_check(m: &NetModel, fields: &[&str]) -> Result<FlavourCheck, String> {
    let (line, nets, lines) = written(m, fields)?;
    verify_flavour(m, &line, &nets, &lines, "sm_ng_n3", None).map_err(|e| format!("{} {}", e.name, e.detail))
}

const CHECKED: [&[&str]; 5] = [&["B", "B"], &["H", "Hdag"], &["Q", "Qbar"], &["Q", "Ubar", "H"], &["L", "Ebar", "Hdag"]];

#[test]
fn the_numeric_check_at_n_g_3_passes_on_every_graph_of_the_test_classes() {
    let m = model(&five_space_numeric());
    let mut digests = std::collections::BTreeSet::new();
    for fields in CHECKED {
        let c = numeric_check(&m, fields).unwrap_or_else(|e| panic!("{fields:?}: {e}"));
        assert_eq!(c.mismatches(), 0, "{fields:?}: {c:?}");
        assert!(c.terms > 0 && c.lines > 0 && c.evaluations > 0, "{fields:?}: {c:?}");
        assert_eq!(c.tables_sha256.len(), 64);
        digests.insert(c.tables_sha256);
    }
    assert_eq!(digests.len(), 1, "one table set for every class");
}

#[test]
fn the_planted_walks_are_caught_by_the_numeric_check() {
    let mut m = model(&five_space_numeric());
    // (class, plant): a chain read backwards; N_g dropped; two equal-weight trace words exchanged.
    // Each is invisible to the walk's own checks (the typed check is off under a plant); the numeric check counts it
    // on the terms (the walk under check) and on the written lines.
    for (fields, plant) in [
        (&["Q", "Qbar"][..], Plant::ReverseFlavourChain),
        (&["B", "B"][..], Plant::DropFlavourPower),
        (&["H", "Hdag"][..], Plant::SwapFlavourTraces),
    ] {
        m.plant = Plant::None;
        let clean = numeric_check(&m, fields).unwrap();
        assert_eq!(clean.mismatches(), 0, "{fields:?}");
        m.plant = plant;
        match numeric_check(&m, fields) {
            Ok(c) => {
                assert!(c.term_mismatches > 0 && c.line_mismatches > 0, "{fields:?} {plant:?}: {c:?}");
                assert!(c.first_mismatch.is_some());
                assert_eq!((c.terms, c.lines), (clean.terms, clean.lines), "the same terms and lines were checked");
            }
            // A chain read backwards is not even typed on the class's legs (it runs from the end's space to the
            // start's): the written line is refused by the admission of its words, before any count
            Err(e) => assert!(
                plant == Plant::ReverseFlavourChain && e.starts_with("flavour_type "),
                "{fields:?} {plant:?}: {e}"
            ),
        }
    }
}

/// The planted sign of a written basis element is counted on the written lines, in every field of the check, and never on
/// the walk's terms (they hold no basis element); an element the basis does not have is refused, never ignored.
#[test]
fn a_planted_basis_sign_is_counted_or_refused() {
    let m = model(&five_space_numeric());
    let (line, nets, lines) = written(&m, &["Q", "Qbar"]).unwrap();
    let elements = line.basis.as_ref().unwrap().elements.len();
    let check = |plant| verify_flavour(&m, &line, &nets, &lines, "sm_ng_n3", plant);
    let clean = check(None).unwrap();
    assert_eq!(clean.mismatches(), 0);
    let distinct: std::collections::BTreeSet<_> = clean.primes.iter().collect();
    assert!(distinct.len() == clean.primes.len() && distinct.len() >= 2, "two independent primes: {:?}", clean.primes);
    let planted = check(Some(0)).unwrap();
    assert!(planted.line_mismatches > 0 && planted.term_mismatches == 0, "{planted:?}");
    assert_eq!(check(Some(elements)).unwrap_err().name, "plant");
}

/// The numeric check at the SECOND size `N_g = 4` (concrete model `sm_ng_n4`, its own seed) passes on every graph
/// of the test classes with one tables digest, other than the `N_g = 3` digest.
#[test]
fn the_numeric_check_at_n_g_4_passes_on_every_graph_of_the_test_classes() {
    let m = model(&five_space_numeric_n4());
    let mut digests = std::collections::BTreeSet::new();
    for fields in CHECKED {
        let (line, nets, lines) = written(&m, fields).unwrap_or_else(|e| panic!("{fields:?}: {e}"));
        let c = verify_flavour(&m, &line, &nets, &lines, "sm_ng_n4", None)
            .unwrap_or_else(|e| panic!("{fields:?}: {} {}", e.name, e.detail));
        assert_eq!(c.mismatches(), 0, "{fields:?}: {c:?}");
        assert!(c.terms > 0 && c.lines > 0 && c.evaluations > 0, "{fields:?}: {c:?}");
        digests.insert(c.tables_sha256);
    }
    assert_eq!(digests.len(), 1, "one table set for every class");
    let n3 = numeric_check(&m, CHECKED[0]).unwrap().tables_sha256;
    assert!(!digests.contains(&n3), "the N = 4 tables are not the N = 3 tables");
}

