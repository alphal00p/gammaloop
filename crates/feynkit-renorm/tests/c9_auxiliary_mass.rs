//! Records flagged `auxiliary_mass` under the binding reading of C9
//! (`forest_keys::split_nonlocal`, `RecordSource`): the keys are split exactly
//! into their part free of the auxiliary masses and the coefficient of every
//! logarithm and power of a mass, each such coefficient decided zero by the
//! interim rule after the canonical form (a survivor refuses the class by
//! name), the result's `m2` structures read as keys, the admission recorded per
//! record (condition (6) of the reading). Planted on the frozen one-loop
//! records of `B B` (`fixtures/forest_records/records_sample.json.gz`).

mod matching_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    forest_keys::{
        C9_FINDING, C9_SURVIVES, C9_UNCLASSIFIED, C9Admission, PackageAtom, RecordSource,
        split_nonlocal,
    },
    functional::{Leg, parameter, standard_legs},
    spec::Model,
    summed_labels::merge_terms,
};
use matching_support::json;
use symbolica::atom::{Atom, AtomCore};

type Bundle = BTreeMap<String, BTreeMap<String, String>>;

const CLASS: &str = "B_B";
/// A record with summed labels in its pole key (no `m2`).
const PLANTED: &str = "00002.json";
/// A record whose pole key is the `m2 gbar` structure.
const M2: &str = "00000.json";
const LOG: &str = "log(gammalooprs::{}::mUV^(-2))";

fn sample() -> (String, Bundle) {
    let doc = json("forest_records/records_sample.json.gz");
    let model = doc["model_json"].as_str().unwrap().to_owned();
    let files = doc["classes"][CLASS]
        .as_object()
        .unwrap()
        .iter()
        .map(|(f, t)| (f.clone(), t.as_str().unwrap().to_owned()))
        .collect();
    (model, BTreeMap::from([(CLASS.to_owned(), files)]))
}

fn record(bundle: &Bundle, file: &str) -> serde_json::Value {
    serde_json::from_str(&bundle[CLASS][file]).unwrap()
}

fn key(bundle: &Bundle, file: &str) -> String {
    record(bundle, file)["keys"]["0,1"]
        .as_str()
        .unwrap()
        .to_owned()
}

/// The key with its summed labels `d_0` and `d_1` exchanged (text).
fn swapped(k: &str) -> String {
    let t = k
        .replace("dummy-index}::d_0)", "dummy-index}::d_X)")
        .replace("dummy-index}::d_1)", "dummy-index}::d_0)")
        .replace("dummy-index}::d_X)", "dummy-index}::d_1)");
    assert_ne!(t, k);
    t
}

/// The bundle with the key `(0, 1)` of `PLANTED` replaced and the record
/// flagged as the engine flags it.
fn planted(bundle: &Bundle, value: &str, flags: &[&str]) -> Bundle {
    let mut rec = record(bundle, PLANTED);
    rec["keys"]["0,1"] = serde_json::json!(value);
    for f in flags {
        rec["engine_checks"][*f] = serde_json::json!(true);
    }
    rec["engine_checks"]["clean"] = serde_json::json!(flags.is_empty());
    let mut out = bundle.clone();
    out.get_mut(CLASS)
        .unwrap()
        .insert(PLANTED.to_owned(), rec.to_string());
    out
}

fn legs(model: &Model) -> (Vec<String>, Vec<Leg>) {
    let class: Vec<String> = vec!["B".into(), "B".into()];
    let legs = standard_legs(model.fields(), &class).unwrap();
    (class, legs)
}

fn atoms(
    model: &Model,
    model_json: &str,
    bundle: &Bundle,
) -> Result<(Vec<PackageAtom>, Vec<C9Admission>), String> {
    let src =
        RecordSource::from_bundle(model, model_json, bundle.clone()).map_err(|e| e.to_string())?;
    let (class, legs) = legs(model);
    let a = src
        .package_atoms(&class, &legs)
        .map_err(|e| e.to_string())?;
    Ok((a, src.c9_admissions()))
}

/// The key `(0, 1)` of the record at `pos`.
fn at(a: &[PackageAtom], pos: u64) -> Atom {
    a.iter()
        .filter(|(p, (r, k), _)| *p == pos && (*r, *k) == (0, 1))
        .map(|x| x.2.clone())
        .fold(Atom::Zero, |s, x| s + x)
}

fn same(x: &Atom, y: &Atom) -> bool {
    merge_terms(&(x - y).expand()).is_zero()
}

const BOTH: [&str; 2] = ["auxiliary_mass", "logarithm"];

/// Condition (6a): the mass terms of a flagged record that cancel only after
/// the canonical form (the same key with its summed labels renamed, as text
/// different: not zero before the form) are split off and the record is
/// admitted with the data of its local part; the admission records the
/// signature and the rule ("canonical form"). A coefficient that the form
/// leaves non-zero as text but that is zero as a value (the momentum of the
/// second leg for the first's: momentum conservation) is decided by the interim
/// rule (dimensions on two primes, the exact reduction agreeing: rule
/// `dimensions; exact cross-check agreed (D = ...)`, never recorded as an exact
/// decision under the interim rule).
#[test]
fn a_flagged_record_whose_mass_terms_cancel_after_the_canonical_form_is_admitted() {
    let model = Model::builtin("sm_one_family").unwrap();
    let (model_json, bundle) = sample();
    let pos = record(&bundle, PLANTED)["position"].as_u64().unwrap();
    let k = key(&bundle, PLANTED);
    let (orig, _) = atoms(&model, &model_json, &bundle).unwrap();
    let want = at(&orig, pos);
    assert!(!want.is_zero());
    // before the canonical form the two coefficients differ
    let k1 = feynkit_renorm::summed_labels::parse(&k).unwrap();
    let k2 = feynkit_renorm::summed_labels::parse(&swapped(&k)).unwrap();
    assert!(!(k1 - k2).expand().is_zero());
    let v = format!("{k}+({k})*{LOG}-({})*{LOG}", swapped(&k));
    let (got, src) = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH)).unwrap();
    assert!(same(&at(&got, pos), &want));
    let adm = src;
    assert_eq!(adm.len(), 1, "{adm:?}");
    assert_eq!(adm[0].raw_signatures, 1);
    assert_eq!(adm[0].coefficients.len(), 1);
    assert!(
        adm[0].coefficients[0].rule.starts_with("canonical form"),
        "{adm:?}"
    );
    assert_eq!(
        adm[0].flags,
        vec!["auxiliary_mass".to_owned(), "logarithm".to_owned()]
    );
    // zero only as a value: P(0) -> P(1) on a key quadratic in P(0) (momentum conservation, p1 = -p0)
    let moved = k.replace("::P(0,", "::P(1,");
    assert_ne!(moved, k);
    let v = format!("{k}+({k})*{LOG}-({moved})*{LOG}");
    let (got, src) = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH)).unwrap();
    assert!(same(&at(&got, pos), &want));
    let adm = src;
    assert_eq!(adm[0].coefficients.len(), 1, "{adm:?}");
    let c = &adm[0].coefficients[0];
    assert!(
        c.rule
            .starts_with("dimensions; exact cross-check agreed (D = ")
            && c.monomials >= 1,
        "{c:?}"
    );
    assert!(
        c.kinds
            .iter()
            .all(|x| x == "logarithm of an auxiliary mass"),
        "{c:?}"
    );
}

/// Condition (6b): a surviving logarithm refuses the class by name (record
/// and term); so do a polynomial power of the auxiliary mass (the masses
/// never enter a structure of the result) and a term the split cannot
/// classify (the mass inside another function). A record flagged
/// `logarithm` without `auxiliary_mass` stays refused.
#[test]
fn a_planted_surviving_logarithm_refuses_the_class_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let (model_json, bundle) = sample();
    let id = record(&bundle, PLANTED)["id"].as_str().map(str::to_owned);
    let k = key(&bundle, PLANTED);
    let v = format!("{k}+2*({k})*{LOG}-({})*{LOG}", swapped(&k));
    let e = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH))
        .err()
        .unwrap();
    assert!(e.contains(C9_SURVIVES), "{e}");
    assert!(
        e.contains(PLANTED) && e.contains("log(") && e.contains("key (0, 1)"),
        "{e}"
    );
    if let Some(id) = id {
        assert!(e.contains(&id), "{e}");
    }
    // a polynomial power of the auxiliary mass
    let v = format!("{k}+({k})*gammalooprs::{{}}::mUV^2");
    let e = atoms(
        &model,
        &model_json,
        &planted(&bundle, &v, &["auxiliary_mass"]),
    )
    .err()
    .unwrap();
    assert!(
        e.contains(C9_SURVIVES) && e.contains("polynomial power 2 of an auxiliary mass"),
        "{e}"
    );
    // the mass inside another function: not classified, refused by name
    let v = format!("{k}+({k})*exp(gammalooprs::{{}}::mUV)");
    let e = atoms(
        &model,
        &model_json,
        &planted(&bundle, &v, &["auxiliary_mass"]),
    )
    .err()
    .unwrap();
    assert!(e.contains(C9_UNCLASSIFIED), "{e}");
    // logarithm alone, master_constant beside the mass: not read under C9
    let e = atoms(&model, &model_json, &planted(&bundle, &k, &["logarithm"]))
        .err()
        .unwrap();
    assert!(e.contains("engine checks not clean"), "{e}");
    let e = atoms(
        &model,
        &model_json,
        &planted(&bundle, &k, &["auxiliary_mass", "master_constant"]),
    )
    .err()
    .unwrap();
    assert!(e.contains("engine checks not clean"), "{e}");
    // the split itself: each logarithm and each power its own coefficient
    let s = feynkit_renorm::summed_labels::parse(&format!(
        "a+b*{LOG}+c*{LOG}^2+d*gammalooprs::{{}}::mUV^2+e*{LOG}*gammalooprs::{{}}::mUV^2+f*log(x)"
    ))
    .unwrap();
    let (local, parts) = split_nonlocal(&s).unwrap();
    assert_eq!(parts.len(), 5, "{parts:?}");
    assert_eq!(local, feynkit_renorm::summed_labels::parse("a").unwrap());
}

/// Condition (6c): a planted `m2` structure in a flagged record (the
/// `m2 gbar` key of another record of the class, the result's structure)
/// is read as a key: the record's data are its local part with that term,
/// never dropped and never required to vanish.
#[test]
fn a_planted_m2_structure_is_read_as_a_key() {
    let model = Model::builtin("sm_one_family").unwrap();
    let (model_json, bundle) = sample();
    let pos = record(&bundle, PLANTED)["position"].as_u64().unwrap();
    let pos_m2 = record(&bundle, M2)["position"].as_u64().unwrap();
    let k = key(&bundle, PLANTED);
    let m = key(&bundle, M2);
    assert!(m.contains("::m2") && !k.contains("::m2"));
    let (orig, _) = atoms(&model, &model_json, &bundle).unwrap();
    let v = format!("{k}+{m}+({k})*{LOG}-({})*{LOG}", swapped(&k));
    let (got, src) = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH)).unwrap();
    let diff = (at(&got, pos) - at(&orig, pos)).expand();
    assert!(same(&diff, &at(&orig, pos_m2)), "{diff}");
    let m2 = parameter(&model, "m2").unwrap();
    assert!(diff.contains_symbol(m2), "{diff}");
    assert_eq!(src.len(), 1);
    // the m2 term times the logarithm is mass-dependent and must vanish
    let v = format!("{k}+({m})*{LOG}");
    let e = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH))
        .err()
        .unwrap();
    assert!(e.contains(C9_SURVIVES), "{e}");
}

/// EVERY dependence of a record on the auxiliary mass `mUV` must vanish,
/// polynomial powers included; a survivor refuses the class by name and is
/// marked a finding to be reported (the forest should have removed it). The
/// physical Higgs mass `m2` is a different symbol, never touched by this rule:
/// its polynomial terms are keys of the result. Here: a planted `mUV^2` term
/// (and `mUV`, and `mUV^2` beside the logarithm) refuses; a planted `m2`
/// structure (the polynomial `m2 gbar` key, no logarithm, no `mUV`) in the same
/// flagged record is read, and so is `m2` squared.
#[test]
fn a_planted_muv_squared_refuses_and_a_planted_m2_structure_is_read() {
    let model = Model::builtin("sm_one_family").unwrap();
    let (model_json, bundle) = sample();
    let k = key(&bundle, PLANTED);
    let m = key(&bundle, M2);
    let muv = "gammalooprs::{}::mUV";
    for (v, flags, kind) in [
        (
            format!("{k}+({k})*{muv}^2"),
            &["auxiliary_mass"][..],
            "polynomial power 2",
        ),
        (
            format!("{k}+({m})*{muv}^2"),
            &["auxiliary_mass"][..],
            "polynomial power 2",
        ),
        (
            format!("{k}+({k})*{muv}"),
            &["auxiliary_mass"][..],
            "polynomial power 1",
        ),
        (
            format!("{k}+({k})*{muv}^2+({k})*{LOG}-({})*{LOG}", swapped(&k)),
            &BOTH[..],
            "polynomial power 2",
        ),
    ] {
        let e = atoms(&model, &model_json, &planted(&bundle, &v, flags))
            .err()
            .unwrap_or_else(|| panic!("{v}: a surviving mUV term was read"));
        assert!(
            e.contains(C9_SURVIVES) && e.contains(kind) && e.contains(PLANTED),
            "{e}"
        );
        assert!(e.contains(C9_FINDING), "{e}");
    }
    // a key of the result (the flagged record's mass terms cancel)
    let pos = record(&bundle, PLANTED)["position"].as_u64().unwrap();
    let pos_m2 = record(&bundle, M2)["position"].as_u64().unwrap();
    let (orig, _) = atoms(&model, &model_json, &bundle).unwrap();
    let m2 = parameter(&model, "m2").unwrap();
    let v = format!("{k}+{m}+({k})*{LOG}-({})*{LOG}", swapped(&k));
    let (got, src) = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH)).unwrap();
    let diff = (at(&got, pos) - at(&orig, pos)).expand();
    assert!(
        same(&diff, &at(&orig, pos_m2)) && diff.contains_symbol(m2),
        "{diff}"
    );
    assert_eq!(src.len(), 1);
    // m2 squared (a polynomial m2 structure beyond the record's own): read, never required to vanish
    let m2sq = m.replace("::m2", "::m2^2");
    assert_ne!(m2sq, m);
    let v = format!("{k}+{m2sq}+({k})*{LOG}-({})*{LOG}", swapped(&k));
    let (got, _) = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH)).unwrap();
    let diff = (at(&got, pos) - at(&orig, pos)).expand();
    assert!(
        !merge_terms(&diff).is_zero() && diff.contains_symbol(m2),
        "{diff}"
    );
}

/// A surviving logarithm WITHOUT an
/// auxiliary mass (`log(mu_r^2)` alone) refuses the class by name like every
/// logarithm (the binding C9 reading: every logarithm alike), never read as
/// local.
#[test]
fn a_surviving_logarithm_of_the_renormalisation_scale_alone_refuses_the_class() {
    let model = Model::builtin("sm_one_family").unwrap();
    let (model_json, bundle) = sample();
    let k = key(&bundle, PLANTED);
    let v = format!("{k}+({k})*log(gammalooprs::{{}}::mu_r^2)");
    let e = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH))
        .err()
        .unwrap();
    assert!(e.contains(C9_SURVIVES), "{e}");
    assert!(e.contains("(logarithm)") || e.contains("logarithm"), "{e}");
    assert!(!e.contains("of an auxiliary mass)"), "{e}");
    // its square: a product of two logarithms, each a non-local factor
    let v = format!("{k}+({k})*log(gammalooprs::{{}}::mu_r^2)^2");
    let e = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH))
        .err()
        .unwrap();
    assert!(
        e.contains(C9_SURVIVES) && e.contains("(logarithm, logarithm)"),
        "{e}"
    );
    // inside another function: a logarithm without an auxiliary mass is non-local like every
    // logarithm, so the object is not classified and refused by name (never read as local)
    let v = format!("{k}+({k})*cos(log(gammalooprs::{{}}::mu_r^2))");
    let e = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH))
        .err()
        .unwrap();
    assert!(e.contains(C9_UNCLASSIFIED), "{e}");
}

/// A surviving coefficient that is zero at
/// some samples (components) and not at others is decided NOT zero (one
/// non-zero sample is a witness) and refuses the class as a surviving term,
/// never as a disagreement of the two rules: the coefficient of the
/// logarithm is the `m2 gbar` structure of the class, zero on the
/// off-diagonal components.
#[test]
fn a_coefficient_zero_at_some_samples_only_survives() {
    let model = Model::builtin("sm_one_family").unwrap();
    let (model_json, bundle) = sample();
    let k = key(&bundle, PLANTED);
    let m = key(&bundle, M2);
    let v = format!("{k}+({m})*{LOG}");
    let e = atoms(&model, &model_json, &planted(&bundle, &v, &BOTH))
        .err()
        .unwrap();
    assert!(e.contains(C9_SURVIVES), "{e}");
    assert!(!e.contains("exact reduction says"), "{e}");
}
