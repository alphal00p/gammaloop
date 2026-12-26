//! The four-dimensional operator bases against the Python oracle: spans
//! compared as spans (the rank of the union equals each rank, which equals the
//! number of elements), over `GF(p)` on two primes with independent salts;
//! per-class counts; the element counts (109 `Q`, 353 `N` for one family, 571
//! `Q` for three families) read from the exported bases, never typed.

mod bases_support;
mod support;

use std::collections::BTreeMap;

use bases_support::oracle_basis;
use feynkit_renorm::{
    bases::{
        BasisError, OperatorBasis, breaking_basis, counterterm_basis, operator_basis, span_rank,
    },
    exact::PrimeField,
    fingerprint::Fingerprinter,
    functional::LocalFunctional,
    spec::Model,
};
use serde_json::Value;
use support::json;

fn compare_spans(model: &Model, mine: &OperatorBasis, oracle: &[LocalFunctional], what: &str) {
    assert_eq!(mine.len(), oracle.len(), "{what}: number of elements");
    for (prime, salt) in [
        (PrimeField::standard(), 11u64),
        (PrimeField::second(), 0x77),
    ] {
        let fp = Fingerprinter::new(model, prime, 4).unwrap();
        let a = span_rank(&fp, &mine.functionals(), &mine.layout, salt).unwrap();
        let b = span_rank(&fp, oracle, &mine.layout, salt).unwrap();
        let mut both = mine.functionals();
        both.extend(oracle.iter().cloned());
        let u = span_rank(&fp, &both, &mine.layout, salt).unwrap();
        assert_eq!(
            (a, b, u),
            (mine.len(), mine.len(), mine.len()),
            "{what}: ranks mine / oracle / union"
        );
    }
}

fn class_counts(doc: &Value) -> BTreeMap<Vec<String>, usize> {
    let mut out = BTreeMap::new();
    for e in doc["elements"].as_array().unwrap() {
        for c in e["classes"].as_array().unwrap() {
            let c: Vec<String> = c
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_str().unwrap().to_owned())
                .collect();
            *out.entry(c).or_insert(0) += 1;
        }
    }
    out
}

#[test]
fn one_family_counterterm_basis_spans_the_oracles() {
    let model = Model::builtin("sm_one_family").unwrap();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = counterterm_basis(&model, &fp, 1).unwrap();
    let doc = json("bases/sm_one_family_counterterm_Q.json.gz");
    assert_eq!(q.counts(), class_counts(&doc));
    assert!(q.elements.iter().all(|e| e.kind.starts_with("hermitian")));
    assert_eq!(
        q.elements[0].name,
        doc["elements"][0]["name"].as_str().unwrap()
    );
    let oracle = oracle_basis(&model, &doc);
    compare_spans(&model, &q, &oracle.functionals, "Q one family");
}

#[test]
#[ignore = "over 60 s: the 353 elements of N"]
fn one_family_breaking_basis_spans_the_oracles() {
    let model = Model::builtin("sm_one_family").unwrap();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let n = breaking_basis(&model, &fp, 1).unwrap();
    let doc = json("bases/sm_one_family_breaking_N.json.gz");
    assert_eq!(n.counts(), class_counts(&doc));
    let oracle = oracle_basis(&model, &doc);
    compare_spans(&model, &n, &oracle.functionals, "N one family");
}

/// A few classes of `N` in the default run (the whole basis is the ignored test).
#[test]
fn one_family_breaking_basis_on_some_classes() {
    let model = Model::builtin("sm_one_family").unwrap();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let s = |v: &[&str]| v.iter().map(|x| (*x).to_owned()).collect::<Vec<String>>();
    let classes = vec![
        s(&["G", "gh_G"]),
        s(&["gh_G", "Q", "Qbar"]),
        s(&["gh_W", "H", "Hdag"]),
        s(&["gh_G", "gh_G", "src_G"]),
    ];
    let n = operator_basis(&model, 1, Some(false), Some(&classes), &fp, 1).unwrap();
    let doc = json("bases/sm_one_family_breaking_N.json.gz");
    let oracle = oracle_basis(&model, &doc);
    let wanted: Vec<LocalFunctional> = doc["elements"]
        .as_array()
        .unwrap()
        .iter()
        .zip(&oracle.functionals)
        .filter(|(e, _)| {
            let c: Vec<String> = e["class"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_str().unwrap().to_owned())
                .collect();
            classes.contains(&c)
        })
        .map(|(_, f)| f.clone())
        .collect();
    compare_spans(&model, &n, &wanted, "N on four classes");
}

#[test]
fn toy_flavour_counterterm_basis_spans_the_oracles() {
    let model = Model::builtin("toy_flavour").unwrap();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = counterterm_basis(&model, &fp, 1).unwrap();
    let doc = json("bases/toy_flavour_counterterm_Q.json.gz");
    assert_eq!(q.counts(), class_counts(&doc));
    let oracle = oracle_basis(&model, &doc);
    compare_spans(&model, &q, &oracle.functionals, "Q toy_flavour");
}

#[test]
#[ignore = "over 60 s: the 571 elements of the three-family Q"]
fn three_family_counterterm_basis_spans_the_oracles() {
    let model = Model::builtin("sm").unwrap();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = counterterm_basis(&model, &fp, 1).unwrap();
    let doc = json("bases/sm_counterterm_Q.json.gz");
    assert_eq!(q.counts(), class_counts(&doc));
    let oracle = oracle_basis(&model, &doc);
    compare_spans(&model, &q, &oracle.functionals, "Q three families");
}

#[test]
fn refusals_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let bad = vec![vec!["G".to_owned(), "G".to_owned()]]; // ghost number 0, asked at ghost number 1
    assert!(matches!(
        operator_basis(&model, 1, Some(false), Some(&bad), &fp, 1),
        Err(BasisError::NotLegClasses(1, _))
    ));
}

// ------------------------------------------------------------------------------------------ singular and all-order bases

fn equal_by_value(model: &Model, a: &LocalFunctional, b: &LocalFunctional, dims: &[usize]) -> bool {
    use feynkit_renorm::bases::value_key;
    [PrimeField::standard(), PrimeField::second()]
        .into_iter()
        .all(|p| {
            let fps: Vec<Fingerprinter> = dims
                .iter()
                .map(|d| Fingerprinter::new(model, p.clone(), *d).unwrap())
                .collect();
            let refs: Vec<&Fingerprinter> = fps.iter().collect();
            value_key(model, &refs, a, 0x51).unwrap() == value_key(model, &refs, b, 0x51).unwrap()
        })
}

fn check_singular(model_name: &str, fixture: &str) {
    use feynkit_renorm::bases::singular_basis;
    let model = Model::builtin(model_name).unwrap();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = counterterm_basis(&model, &fp, 1).unwrap();
    let s = singular_basis(&model, &q).unwrap();
    let doc = bases_support::bases_json(fixture);
    let theirs = doc["evanescent"].as_array().unwrap();
    assert_eq!(
        s.continued.len(),
        doc["continued"].as_array().unwrap().len()
    );
    // the continued elements, by name and value in D = 6 and 8 (one family: exported with densities)
    for t in doc["continued_elements"].as_array().unwrap() {
        let mine = s
            .continued
            .iter()
            .find(|e| e.name == t["name"].as_str().unwrap())
            .expect("a continued element");
        let f =
            LocalFunctional::from_oracle(model.fields(), t["density"].as_str().unwrap()).unwrap();
        assert!(
            equal_by_value(&model, &mine.functional, &f, &[6, 8]),
            "{}",
            mine.name
        );
    }
    assert_eq!(
        s.evanescent.len(),
        theirs.len(),
        "{model_name}: evanescent elements"
    );
    for (mine, t) in s.evanescent.iter().zip(theirs) {
        assert_eq!(mine.name, t["name"].as_str().unwrap());
        let f =
            LocalFunctional::from_oracle(model.fields(), t["density"].as_str().unwrap()).unwrap();
        // evanescent: zero in D = 4, compared in D = 6 and 8 on two primes, and in HATTED form
        assert!(
            equal_by_value(&model, &mine.functional, &f, &[6, 8]),
            "{}",
            mine.name
        );
        for m in mine.functional.density().monomials().unwrap() {
            let hatted = feynkit_renorm::functional::is_evanescent(m.coefficient.as_view());
            assert!(hatted, "{}: stored hatted", mine.name);
        }
    }
}

#[test]
fn one_family_singular_basis_equals_the_oracles_element_by_element() {
    check_singular("sm_one_family", "singular1.json.gz");
}

#[test]
#[ignore = "over 60 s: the three-family singular basis (571 + 32)"]
fn three_family_singular_basis_equals_the_oracles_element_by_element() {
    check_singular("sm", "singular3.json.gz");
}

fn check_all_order(g: i32) {
    use feynkit_renorm::bases::all_order_basis;
    use sha2::{Digest, Sha256};
    let model = Model::builtin("sm_one_family").unwrap();
    let mut basis = all_order_basis(&model, g).unwrap();
    let doc = json(&format!("bases/sm_one_family_all_order_g{g}.json.gz"));
    let oracle: Vec<(String, String, LocalFunctional)> = doc["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            (
                e["name"].as_str().unwrap().to_owned(),
                e["digest"].as_str().unwrap().to_owned(),
                LocalFunctional::from_oracle(model.fields(), e["density"].as_str().unwrap())
                    .unwrap(),
            )
        })
        .collect();
    let golden = json("golden/all_order_manifest_sm_one_family.json");
    let manifest = &golden[format!("ghost_{g}")];
    let want: Vec<String> = manifest["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p[0].as_str().unwrap().to_owned())
        .collect();
    assert_eq!(basis.len(), want.len(), "ghost {g}: elements");
    basis.pin(&model, &oracle).unwrap();
    assert_eq!(
        basis.names(),
        want,
        "ghost {g}: names in the canonical order"
    );
    let hash: String = Sha256::digest(basis.manifest_text().as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(
        hash,
        manifest["hash"].as_str().unwrap(),
        "ghost {g}: manifest hash"
    );
}

#[test]
#[ignore = "over 60 s: the all-order basis of ghost number 0 (209 elements, D = 8, 10)"]
fn all_order_basis_ghost_0_reproduces_the_manifest() {
    check_all_order(0);
}

#[test]
#[ignore = "over 60 s: the all-order basis of ghost number 1 (950 elements, D = 8, 10)"]
fn all_order_basis_ghost_1_reproduces_the_manifest() {
    check_all_order(1);
}

/// The four-dimensional bases are barred: every element has a zero evanescent
/// part (the certified zero test, D = 4, 6, 8, and 10 for four hatted gammas),
/// on the one-family `Q`, `N` on four classes and the three-family `Q` on a
/// sample of classes. An element written with the full metric `g` instead of
/// `gbar` is caught here (equal in D = 4 only).
#[test]
fn basis_elements_have_no_evanescent_part() {
    use feynkit_renorm::brst::vanishes;
    let s = |v: &[&str]| v.iter().map(|x| (*x).to_owned()).collect::<Vec<String>>();
    for (m, g, classes) in [
        ("sm_one_family", 0, None),
        (
            "sm_one_family",
            1,
            Some(vec![
                s(&["G", "gh_G"]),
                s(&["gh_G", "Q", "Qbar"]),
                s(&["gh_W", "H", "Hdag"]),
            ]),
        ),
        (
            "sm",
            0,
            Some(vec![
                s(&["G", "G"]),
                s(&["Q", "Qbar"]),
                s(&["Q", "Ubar", "H"]),
                s(&["B", "B"]),
            ]),
        ),
    ] {
        let model = Model::builtin(m).unwrap();
        let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
        let basis = operator_basis(&model, g, None, classes.as_deref(), &fp, 1).unwrap();
        for e in &basis.elements {
            let ev = LocalFunctional::integrate(
                e.functional.density().evanescent(model.fields()).unwrap(),
            )
            .unwrap();
            assert!(
                ev.is_zero() || vanishes(&model, &ev).unwrap(),
                "{m}: {} has an evanescent part",
                e.name
            );
        }
    }
}

/// The three-family breaking basis `N` (2,892 elements: structure counts x
/// flavour multiplicities) spans the oracle's (exported from the oracle): per-class counts equal, and the rank of the union equals each rank, on
/// two primes with independent salts.
#[test]
#[ignore = "over 60 s: the 2,892 elements of the three-family N"]
fn three_family_breaking_basis_spans_the_oracles() {
    let model = Model::builtin("sm").unwrap();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let n = breaking_basis(&model, &fp, 1).unwrap();
    let doc = bases_support::bases_json("n3.json.gz");
    assert_eq!(n.counts(), class_counts(&doc));
    let oracle = oracle_basis(&model, &doc);
    compare_spans(&model, &n, &oracle.functionals, "N three families");
}
