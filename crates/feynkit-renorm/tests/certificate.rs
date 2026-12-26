//! The certificate at the boundary (`feynkit_renorm::certificate`): the one writer records what `decide_in_fields`
//! decided, field by field; the consumer's gate releases a result only when every obligation it computed itself has
//! its evidence, and refuses by name otherwise (missing, duplicate, substituted, overlapping, refused, unbound,
//! failing). The plant (a record suppressed for one known identity, the branch and the output untouched) is refused
//! `UnaccountedDecision`.

use feynkit_renorm::certificate::{
    self, Boundary, Certificate, Disposition, Evidence, Identity, Operand, RefusalName, Verdict,
    certify_exact, certify_in_fields, verify,
};
use feynkit_renorm::exact::{FieldRole, PrimeField, decision_fields};

fn p1p2() -> u128 {
    u128::from(PrimeField::standard().p()) * u128::from(PrimeField::second().p())
}

fn engine_window() -> Vec<u64> {
    feynkit_renorm::exact::PrimeSequence::standard()
        .take(8)
        .map(|f| f.p())
        .collect()
}

fn id(boundary: Boundary, check: &str, n: usize) -> Identity {
    Identity::new(boundary, "scope-1", "test", check, &[format!("class{n}")])
}

/// Decides `x == 0` modulo each field through the certifying route.
fn decide(identity: Identity, x: u128) -> Result<bool, String> {
    certify_in_fields(
        identity,
        "x vanishes",
        Disposition::Discarded,
        Disposition::Kept,
        Some(Operand::of_text(&x.to_string(), &["input".to_owned()])),
        &[4],
        "test",
        |_, f: &PrimeField| Ok::<bool, String>(x.is_multiple_of(u128::from(f.p()))),
        |r| r.to_string(),
    )
}

#[test]
fn the_writer_records_every_field_evaluated_and_the_verdict() {
    // off: nothing is recorded (a production path not yet wired pays nothing)
    certificate::set_recording(false);
    assert_eq!(decide(id(Boundary::Prune, "prune", 0), 0), Ok(true));
    assert!(certificate::take().is_empty());
    certificate::set_recording(true);
    certificate::set_producer_fields(&engine_window());
    assert_eq!(decide(id(Boundary::Prune, "prune", 0), 0), Ok(true));
    assert_eq!(decide(id(Boundary::Prune, "prune", 1), 7), Ok(false));
    assert!(decide(id(Boundary::Prune, "prune", 2), p1p2()).is_err());
    let certs = certificate::take();
    assert_eq!(certs.len(), 3);
    let n_fields = |c: &Certificate| match &c.evidence {
        Evidence::Modular { fields, .. } => fields.len(),
        Evidence::Exact { .. } => 0,
    };
    // zero: every field; non-zero in the first field: that one (final); a multiple of p1 p2: refused by name
    assert_eq!(
        (n_fields(&certs[0]), &certs[0].verdict),
        (4, &Verdict::Holds)
    );
    assert_eq!(certs[0].disposition, Disposition::Discarded);
    assert_eq!(
        (n_fields(&certs[1]), &certs[1].verdict),
        (1, &Verdict::Fails)
    );
    assert_eq!(certs[1].disposition, Disposition::Kept);
    assert!(matches!(
        certs[2].verdict,
        Verdict::Refused {
            name: RefusalName::FieldsDisagree,
            ..
        }
    ));
    assert_eq!(certs[0].producer_fields, {
        let mut w = engine_window();
        w.sort_unstable();
        Some(w)
    });
    // the records round-trip through the file beside the results
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("certificate-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("certificates.jsonl");
    let sha = certificate::write_jsonl(&path, &certs).unwrap();
    assert_eq!(sha.len(), 64);
    assert_eq!(certificate::read_jsonl(&path).unwrap(), certs);
    std::fs::write(&path, "{\"schema\":\"other\"}\n").unwrap();
    assert!(certificate::read_jsonl(&path).is_err());
    std::fs::remove_file(&path).unwrap();
    std::fs::remove_dir(&dir).unwrap();
}

fn holding(identity: Identity) -> Certificate {
    let fields = decision_fields()
        .iter()
        .map(|f| certificate::FieldOutcome {
            name: f.name.to_owned(),
            role: if f.role == FieldRole::Standard {
                "standard"
            } else {
                "independent"
            }
            .to_owned(),
            prime: f.field.p(),
            zero: true,
        })
        .collect();
    Certificate {
        schema: certificate::CERTIFICATE_SCHEMA.to_owned(),
        identity,
        proposition: "x vanishes".into(),
        disposition: Disposition::Discarded,
        verdict: Verdict::Holds,
        operand: Some(Operand::of_text("0", &[])),
        producer_fields: Some(engine_window()),
        evidence: Evidence::Modular {
            fields,
            dims: vec![4],
            samples: String::new(),
        },
    }
}

fn no_replay(_: &Certificate) -> Option<String> {
    None
}

/// The consumer's replay of the operand "0" of [`holding`] and of `decide(_, 0)`.
fn replay_zero(_: &Certificate) -> Option<String> {
    Some(certificate::sha256_hex(b"0"))
}

#[test]
fn the_gate_releases_only_complete_evidence_and_refuses_each_defect_by_name() {
    let name = |r: Result<certificate::GateReport, certificate::GateRefusal>| {
        r.map(|_| ()).map_err(|e| e.name)
    };
    // a check boundary: every obligation needs a record
    let o: Vec<Identity> = (0..3).map(|n| id(Boundary::OrderCheck, "C3", n)).collect();
    let all: Vec<Certificate> = o.iter().cloned().map(holding).collect();
    let r = verify(&o, &[], &all, &engine_window(), &replay_zero, true).unwrap();
    assert_eq!((r.obligations, r.holds), (3, 3));
    assert_eq!(
        name(verify(
            &o,
            &[],
            &all[..2],
            &engine_window(),
            &replay_zero,
            true
        )),
        Err(RefusalName::UnaccountedDecision)
    );
    let mut dup = all.clone();
    dup.push(all[0].clone());
    assert_eq!(
        name(verify(&o, &[], &dup, &engine_window(), &replay_zero, true)),
        Err(RefusalName::DuplicateEvidence)
    );
    let mut extra = all.clone();
    extra.push(holding(id(Boundary::OrderCheck, "C3", 9)));
    assert_eq!(
        name(verify(
            &o,
            &[],
            &extra,
            &engine_window(),
            &replay_zero,
            true
        )),
        Err(RefusalName::SubstitutedEvidence)
    );
    // the producers' fields: missing; not those of the bound inputs; an independent field among them (the
    // standard pair may be)
    let mut c = all.clone();
    c[1].producer_fields = None;
    assert_eq!(
        name(verify(&o, &[], &c, &engine_window(), &replay_zero, true)),
        Err(RefusalName::ProducerFieldsMissing)
    );
    c[1].producer_fields = Some(vec![PrimeField::standard().p()]);
    assert_eq!(
        name(verify(&o, &[], &c, &engine_window(), &replay_zero, true)),
        Err(RefusalName::ProducerFieldsMismatch)
    );
    let independent = decision_fields()
        .iter()
        .find(|f| f.role == FieldRole::Independent)
        .unwrap()
        .field
        .p();
    let overlap = vec![PrimeField::standard().p(), independent];
    let mut c = all.clone();
    for r in &mut c {
        r.producer_fields = Some(overlap.clone());
    }
    assert_eq!(
        name(verify(&o, &[], &c, &overlap, &replay_zero, true)),
        Err(RefusalName::FieldsOverlap)
    );
    // a refused record, a failing check that must hold, evaluations that do not give the verdict
    let mut c = all.clone();
    c[2].verdict = Verdict::Refused {
        name: RefusalName::FieldsDisagree,
        detail: "test".into(),
    };
    assert_eq!(
        name(verify(&o, &[], &c, &engine_window(), &replay_zero, true)),
        Err(RefusalName::FieldsDisagree)
    );
    let mut c = all.clone();
    c[0].verdict = Verdict::Fails;
    assert_eq!(
        name(verify(&o, &[], &c, &engine_window(), &replay_zero, true)),
        Err(RefusalName::SubstitutedEvidence)
    );
    if let Evidence::Modular { fields, .. } = &mut c[0].evidence {
        fields.truncate(1);
        fields[0].zero = false;
    }
    assert_eq!(
        name(verify(&o, &[], &c, &engine_window(), &replay_zero, true)),
        Err(RefusalName::CheckFails)
    );
    assert!(verify(&o, &[], &c, &engine_window(), &replay_zero, false).is_ok());
    // an exact record without a witness; an operand that does not replay
    let mut c = all.clone();
    c[0].evidence = Evidence::Exact {
        witness: String::new(),
    };
    assert_eq!(
        name(verify(&o, &[], &c, &engine_window(), &replay_zero, true)),
        Err(RefusalName::EvidenceMissing)
    );
    let replay_other = |_: &Certificate| Some("0".repeat(64));
    assert_eq!(
        name(verify(&o, &[], &all, &engine_window(), &replay_other, true)),
        Err(RefusalName::OperandUnbound)
    );
}

#[test]
fn a_discard_boundary_binds_every_candidate_to_the_result_or_a_record() {
    let name = |r: Result<certificate::GateReport, certificate::GateRefusal>| {
        r.map(|_| ()).map_err(|e| e.name)
    };
    let cands: Vec<Identity> = (0..4).map(|n| id(Boundary::Prune, "prune", n)).collect();
    // 0 and 1 kept (no record needed), 2 dropped with a holding record, 3 dropped with an exact witness
    let mut certs = vec![holding(cands[2].clone())];
    certs.push(Certificate {
        evidence: Evidence::Exact {
            witness: "the density is zero in canonical form".into(),
        },
        disposition: Disposition::Erased,
        ..holding(cands[3].clone())
    });
    let kept = vec![cands[0].clone(), cands[1].clone()];
    let r = verify(&cands, &kept, &certs, &engine_window(), &replay_zero, false).unwrap();
    assert_eq!((r.obligations, r.kept, r.holds), (4, 2, 2));
    // THE PLANT of a silent discard: candidate 1 dropped without a witness: refused, naming it
    let e = verify(
        &cands,
        &kept[..1],
        &certs,
        &engine_window(),
        &replay_zero,
        false,
    )
    .unwrap_err();
    assert_eq!(
        (e.name, e.identity.as_deref()),
        (RefusalName::UnaccountedDecision, Some(&cands[1]))
    );
    // a kept candidate with a record that it is zero; a dropped one decided non-zero
    let mut c = certs.clone();
    c.push(holding(cands[0].clone()));
    assert_eq!(
        name(verify(
            &cands,
            &kept,
            &c,
            &engine_window(),
            &replay_zero,
            false
        )),
        Err(RefusalName::SubstitutedEvidence)
    );
    let mut c = certs.clone();
    c[0].verdict = Verdict::Fails;
    if let Evidence::Modular { fields, .. } = &mut c[0].evidence {
        fields.truncate(1);
        fields[0].zero = false;
    }
    assert_eq!(
        name(verify(
            &cands,
            &kept,
            &c,
            &engine_window(),
            &replay_zero,
            false
        )),
        Err(RefusalName::UnaccountedDecision)
    );
}

/// THE PLANT, first part, at the level of the writer: the record of ONE known identity is suppressed, the decision
/// and its result untouched; the consumer refuses `UnaccountedDecision` naming that identity. Without the plant the
/// same evidence releases.
#[test]
fn a_suppressed_record_is_an_unaccounted_decision_naming_its_identity() {
    certificate::set_recording(true);
    certificate::set_producer_fields(&engine_window());
    let o: Vec<Identity> = (0..3).map(|n| id(Boundary::OrderCheck, "C3", n)).collect();
    let run = |plant: Option<&Identity>| {
        certificate::plant_clear();
        if let Some(i) = plant {
            certificate::plant_suppress(i.clone());
        }
        let results: Vec<bool> = o.iter().map(|i| decide(i.clone(), 0).unwrap()).collect();
        let certs = certificate::take_scope("scope-1");
        (
            results,
            verify(&o, &[], &certs, &engine_window(), &replay_zero, true),
        )
    };
    let (clean, released) = run(None);
    assert!(released.is_ok(), "{released:?}");
    let (planted, refused) = run(Some(&o[1]));
    assert_eq!(
        planted, clean,
        "the decisions and their results are untouched"
    );
    let e = refused.unwrap_err();
    assert_eq!(
        (e.name, e.identity.as_deref()),
        (RefusalName::UnaccountedDecision, Some(&o[1]))
    );
    certificate::plant_clear();
    // an exact record is written by the same writer
    certify_exact(
        id(Boundary::TreeSideErasure, "erase", 0),
        "zero",
        Disposition::Erased,
        Verdict::Holds,
        None,
        "w",
    );
    assert_eq!(certificate::take().len(), 1);
}

/// THE PLANT, second part, on the live boundary `brst::prune`: the passing fixture (the raw breaking functional) is
/// released by the consumer's gate (`brst::prune_certified`: every class of the input is in the result or has a
/// record that it vanishes); then ONE known non-zero class is skipped before its zero test, without a witness: the
/// expected class comes from the input functional, and the gate refuses `UnaccountedDecision` naming it although
/// neither the result nor any record mentions it.
#[test]
fn a_silent_discard_in_prune_is_refused_naming_its_class() {
    use feynkit_renorm::brst::{self, Brst};
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let b = Brst::new(&model);
    let raw = b.breaking_raw().unwrap();
    certificate::set_producer_fields(&engine_window());
    certificate::plant_clear();
    let clean = brst::prune_certified(&model, raw, &engine_window())
        .unwrap()
        .result;
    let classes: Vec<Vec<String>> = clean.by_class().unwrap().keys().cloned().collect();
    assert!(!classes.is_empty() && classes.len() < raw.by_class().unwrap().len());
    let scope = brst::prune_scope(raw);
    certificate::plant_skip(brst::prune_identity(&scope, &classes[0]));
    let e = brst::prune_certified(&model, raw, &engine_window())
        .unwrap_err()
        .to_string();
    certificate::plant_clear();
    assert!(e.contains("UnaccountedDecision"), "{e}");
    assert!(e.contains(&format!("{:?}", classes[0])), "{e}");
}

/// THE PLANT, first part, ON A LIVE REQUIRED CHECK: `orders::zero_in_check`, at its boundary
/// (`zero_in_check_certified`), on a passing fixture (three functionals that vanish: two decided in the fields, one
/// the zero functional with an exact witness). The consumer computes the obligations (the three identities) and
/// releases; with the record of ONE known identity suppressed, the decisions and their results are the same, and
/// the consumer refuses `UnaccountedDecision` naming that identity.
#[test]
fn a_suppressed_record_at_a_live_check_is_refused_naming_its_identity() {
    use feynkit_renorm::fields::Space;
    use feynkit_renorm::functional::{Density, LocalFunctional, Occurrence, fresh, heads};
    use symbolica::atom::{Atom, AtomCore};
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let h = heads();
    let d = Atom::var(h.d);
    let dm = |z: i64| &d - Atom::num(z);
    let lor = || fresh(&Space::Lorentz);
    let (a, b, m, n) = (lor(), lor(), lor(), lor());
    let (s1, s2) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    // a functional that is zero (zero, not in canonical form)
    let x7 = dm(6)
        * dm(8)
        * h.gammabar.call((&m, &s1, &s2))
        * h.gammabar.call((&n, &s2, &s1))
        * (h.delta.call((&m, &n)) - h.gbar.call((&m, &n)))
        * h.gbar.call((&a, &b));
    let occ = vec![
        Occurrence::new("B", vec![a.clone()]),
        Occurrence::new("B", vec![b.clone()]),
    ];
    let mono = |c: Atom| {
        LocalFunctional::integrate(
            Density::monomial(model.fields(), c.expand(), occ.clone()).unwrap(),
        )
        .unwrap()
    };
    let checks = [
        mono(x7.clone()),
        mono(Atom::num(3) * x7),
        LocalFunctional::default(),
    ];
    let ids: Vec<Identity> = (0..checks.len())
        .map(|k| id(Boundary::OrderCheck, "C-live", k))
        .collect();
    certificate::set_recording(true);
    certificate::set_producer_fields(&engine_window());
    // the consumer replays each operand from the functional it checked
    let replay = |c: &Certificate| {
        ids.iter().position(|i| *i == c.identity).map(|k| {
            certificate::sha256_hex(
                checks[k]
                    .density()
                    .expression()
                    .to_canonical_string()
                    .as_bytes(),
            )
        })
    };
    let run = |plant: Option<&Identity>| {
        certificate::plant_clear();
        if let Some(i) = plant {
            certificate::plant_suppress(i.clone());
        }
        let results: Vec<bool> = checks
            .iter()
            .zip(&ids)
            .map(|(f, i)| {
                feynkit_renorm::orders::zero_in_check_certified(&model, f, &[], i.clone(), "C-live")
                    .unwrap()
            })
            .collect();
        let certs = certificate::take_scope("scope-1");
        (
            results,
            verify(&ids, &[], &certs, &engine_window(), &replay, true),
        )
    };
    let (clean, released) = run(None);
    assert_eq!(clean, vec![true, true, true]);
    let report = released.unwrap();
    assert_eq!((report.obligations, report.holds), (3, 3));
    let (planted, refused) = run(Some(&ids[0]));
    certificate::plant_clear();
    assert_eq!(
        planted, clean,
        "the decisions and their results are untouched"
    );
    let e = refused.unwrap_err();
    assert_eq!(
        (e.name, e.identity.as_deref()),
        (RefusalName::UnaccountedDecision, Some(&ids[0]))
    );
}

/// The request 9 (a): the certified prune INSIDE `Brst::breaking` and `Brst::bd_image` returns its verified records.
/// `breaking_certified` and `bd_image_certified` give the same functionals as `breaking` and `bd_image`, and the
/// records of the classes the prune dropped (each in the prune's scope, its proposition holding), verified by the
/// gate (every class of the prune's input accounted for). THE PLANT: one known kept class of `b_d zeta` skipped
/// before its zero test, without a witness: `bd_image_certified` refuses `UnaccountedDecision` naming the class.
#[test]
fn the_certified_breaking_and_bd_image_return_their_verified_records() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/certificate.rs:the_certified_breaking_and_bd_image_return_their_verified_records",
        || {
            the_certified_breaking_and_bd_image_return_their_verified_records_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `the_certified_breaking_and_bd_image_return_their_verified_records`, inside its not-carried scope
/// (a non-closing entry).
fn the_certified_breaking_and_bd_image_return_their_verified_records_body() {
    use feynkit_renorm::brst::{self, Brst};
    use feynkit_renorm::functional::LocalFunctional;
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    certificate::plant_clear();
    certificate::set_producer_fields(&engine_window());
    let b = Brst::new(&model);
    let check = |c: &brst::CertifiedPrune| {
        assert_eq!(
            c.report.obligations,
            c.report.kept + c.records.len(),
            "every class accounted for once"
        );
        for r in &c.records {
            assert_eq!(
                (r.identity.boundary, r.identity.scope.as_str()),
                (Boundary::Prune, c.scope.as_str())
            );
            assert_eq!(r.verdict, Verdict::Holds);
        }
    };
    let cb = b.breaking_certified().unwrap();
    assert_eq!(
        cb.result.density().expression(),
        b.breaking().unwrap().density().expression()
    );
    assert!(cb.report.obligations > 0);
    check(cb);
    let ext = b.external().unwrap();
    let zeta = LocalFunctional::integrate(
        ext.density()
            .restricted(&["gh_G", "gh_G", "src_gh_G"])
            .unwrap(),
    )
    .unwrap();
    let cz = b.bd_image_certified(&zeta).unwrap();
    assert_eq!(
        cz.result.density().expression(),
        b.bd_image(&zeta).unwrap().density().expression()
    );
    assert!(!cz.result.is_zero());
    check(&cz);
    // the plant: one kept class skipped silently at the boundary inside bd_image
    let class = cz.result.by_class().unwrap().keys().next().unwrap().clone();
    certificate::plant_skip(brst::prune_identity(&cz.scope, &class));
    let e = b.bd_image_certified(&zeta).unwrap_err().to_string();
    certificate::plant_clear();
    assert!(
        e.contains("UnaccountedDecision") && e.contains(&format!("{class:?}")),
        "{e}"
    );
    // the breaking's input is exact algebra (bound to no producer field); bd_image needs the declaration
    assert_eq!(cb.invocation.producer_fields, Vec::<u64>::new());
    certificate::clear_producer_fields();
    let e = b.bd_image_certified(&zeta).unwrap_err().to_string();
    assert!(e.contains("ProducerFieldsMissing"), "{e}");
}

/// Every successful invocation of the certified prune has an INVOCATION record bound to its input, its survivors and
/// its evidence, also with zero drops; THE PLANT of a silent drop of the SOLE nonzero candidate (result and ledger
/// both empty) is refused `UnaccountedDecision` naming it; a genuine all-kept invocation is accepted with its
/// zero-drop record; without the producers' declaration `bd_image` refuses, also when nothing would be dropped (an
/// empty sink).
#[test]
fn every_invocation_has_its_record_and_a_silent_drop_of_the_sole_candidate_is_refused() {
    feynkit_renorm::certificate::bd_prunes_not_carried("tests/certificate.rs:every_invocation_has_its_record_and_a_silent_drop_of_the_sole_candidate_is_refused", || {
        every_invocation_has_its_record_and_a_silent_drop_of_the_sole_candidate_is_refused_body();
        Ok::<(), std::convert::Infallible>(())
    })
    .unwrap();
}

/// The body of `every_invocation_has_its_record_and_a_silent_drop_of_the_sole_candidate_is_refused`, inside its
/// not-carried scope (a non-closing entry).
fn every_invocation_has_its_record_and_a_silent_drop_of_the_sole_candidate_is_refused_body() {
    use feynkit_renorm::brst::{self, Brst};
    use feynkit_renorm::functional::LocalFunctional;
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    certificate::plant_clear();
    let one = LocalFunctional::from_oracle(
        model.fields(),
        "1*hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)",
    )
    .unwrap();
    let classes: Vec<Vec<String>> = one.by_class().unwrap().keys().cloned().collect();
    assert_eq!(classes.len(), 1, "a sole candidate");
    // the genuine all-kept invocation: accepted, with its record of zero drops
    let c = brst::prune_certified(&model, &one, &engine_window()).unwrap();
    assert_eq!(c.invocation.records, 0);
    assert!(c.records.is_empty());
    assert_eq!(c.invocation.candidates, classes);
    assert_eq!(c.invocation.survivors, classes);
    assert_eq!(c.invocation.input_sha256, brst::prune_scope(&one));
    assert_eq!(c.invocation.result_sha256, brst::prune_scope(&c.result));
    assert_eq!(c.invocation.records_sha256, certificate::sha256_hex(b""));
    assert_eq!(
        c.invocation.to_json()["schema"],
        certificate::INVOCATION_SCHEMA
    );
    // THE PLANT: the sole nonzero candidate dropped before its decision, without a record
    certificate::plant_skip(brst::prune_identity(&brst::prune_scope(&one), &classes[0]));
    let e = brst::prune_certified(&model, &one, &engine_window())
        .unwrap_err()
        .to_string();
    certificate::plant_clear();
    assert!(
        e.contains("UnaccountedDecision") && e.contains(&format!("{:?}", classes[0])),
        "{e}"
    );
    // no declaration: refused before anything is dropped
    certificate::clear_producer_fields();
    let e = Brst::new(&model).bd_image(&one).unwrap_err().to_string();
    assert!(e.contains("ProducerFieldsMissing"), "{e}");
    certificate::set_producer_fields(&engine_window());
    assert!(Brst::new(&model).bd_image(&one).is_ok());
}

/// The passing MODULAR C2 record of the plants below: `orders::zero_in_check_certified` on a functional (one that
/// vanishes, not in canonical form: decided in every field), with the consumer's identity, operand replay and the
/// bound inputs' producers' fields (the process's declaration).
fn passing_c2() -> (Vec<Identity>, Certificate, String) {
    use feynkit_renorm::fields::Space;
    use feynkit_renorm::functional::{Density, LocalFunctional, Occurrence, fresh, heads};
    use symbolica::atom::{Atom, AtomCore};
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let h = heads();
    let d = Atom::var(h.d);
    let dm = |z: i64| &d - Atom::num(z);
    let lor = || fresh(&Space::Lorentz);
    let (a, b, m, n) = (lor(), lor(), lor(), lor());
    let (s1, s2) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let x7 = dm(6)
        * dm(8)
        * h.gammabar.call((&m, &s1, &s2))
        * h.gammabar.call((&n, &s2, &s1))
        * (h.delta.call((&m, &n)) - h.gbar.call((&m, &n)))
        * h.gbar.call((&a, &b));
    let occ = vec![
        Occurrence::new("B", vec![a.clone()]),
        Occurrence::new("B", vec![b.clone()]),
    ];
    let f =
        LocalFunctional::integrate(Density::monomial(model.fields(), x7.expand(), occ).unwrap())
            .unwrap();
    let ids = vec![id(Boundary::OrderCheck, "C2", 0)];
    certificate::set_recording(true);
    certificate::set_producer_fields(&engine_window());
    assert!(
        feynkit_renorm::orders::zero_in_check_certified(&model, &f, &[], ids[0].clone(), "C2")
            .unwrap()
    );
    let mut certs = certificate::take_scope("scope-1");
    assert_eq!(certs.len(), 1);
    let c = certs.remove(0);
    let digest = certificate::sha256_hex(f.density().expression().to_canonical_string().as_bytes());
    (ids, c, digest)
}

/// An EMPTY producer list is ambiguous ("missing" or "declared none", under the one schema `/2`) and is refused when a
/// record is read. Exact-input provenance has its own encoding (`"exact_inputs"`). A `/2` record, its producers stated
/// or not, is refused by its schema (only `/5` is read; nothing is defaulted).
#[test]
fn an_empty_producer_list_is_refused_and_exact_inputs_have_their_own_encoding() {
    use serde_json::json;
    let (_, c, _) = passing_c2();
    assert!(c.producer_fields.as_ref().is_some_and(|p| !p.is_empty()));
    // exact inputs: written "exact_inputs" under /3, read back as declared none
    let mut exact = c.clone();
    exact.producer_fields = Some(vec![]);
    let v = exact.to_json();
    assert_eq!(v["schema"], json!(certificate::CERTIFICATE_SCHEMA));
    assert_eq!(v["producer_fields"], json!(certificate::EXACT_INPUTS));
    assert_eq!(Certificate::from_json(&v).unwrap(), exact);
    // THE PLANT: an otherwise complete modular record of schema /2 with the ambiguous empty list (by its schema)
    let mut legacy = c.to_json();
    legacy["schema"] = json!(certificate::CERTIFICATE_SCHEMA_R6);
    legacy["producer_fields"] = json!([]);
    let e = Certificate::from_json(&legacy).map(|_| ()).unwrap_err();
    assert!(e.contains("schema"), "{e}");
    // the same list under the current schema
    let mut v3 = c.to_json();
    v3["producer_fields"] = json!([]);
    let e = Certificate::from_json(&v3).map(|_| ()).unwrap_err();
    assert!(e.contains("ambiguous"), "{e}");
    // /2 cannot say "exact_inputs"
    let mut v2 = exact.to_json();
    v2["schema"] = json!(certificate::CERTIFICATE_SCHEMA_R6);
    assert!(Certificate::from_json(&v2).is_err());
    // A /2 record with its producers stated is refused by its schema, with or without the later members
    // (nothing is defaulted)
    for strip in [false, true] {
        let mut old = c.to_json();
        old["schema"] = json!(certificate::CERTIFICATE_SCHEMA_R6);
        if strip {
            for m in ["multiplicity", "eta_power", "components"] {
                old["identity"].as_object_mut().unwrap().remove(m);
            }
        }
        let e = Certificate::from_json(&old).map(|_| ()).unwrap_err();
        assert!(e.contains("schema"), "{e}");
    }
}

/// The producers' DECLARATION is checked against every independent field of the family, evaluated or not. A
/// non-zero in the first (standard) field, the faithful shortcut (one field, final), passes on DISJOINT
/// declarations only; with a declaration that holds an independent field it is refused `FieldsOverlap`.
#[test]
fn an_overlapping_declaration_is_refused_even_for_a_first_field_nonzero() {
    let name = |r: Result<certificate::GateReport, certificate::GateRefusal>| {
        r.map(|_| ()).map_err(|e| e.name)
    };
    let (ids, c, digest) = passing_c2();
    let replay = move |_: &Certificate| Some(digest.clone());
    let Evidence::Modular { fields, .. } = &c.evidence else {
        panic!("a modular record: {c:?}")
    };
    // the shortcut: non-zero in the first (standard) field, final
    let mut first = fields[0].clone();
    assert_eq!(first.role, "standard");
    first.zero = false;
    let mut nonzero = c.clone();
    if let Evidence::Modular { fields, .. } = &mut nonzero.evidence {
        *fields = vec![first];
    }
    nonzero.verdict = Verdict::Fails;
    let gate = |r: &Certificate, producers: &[u64]| {
        verify(
            &ids,
            &[],
            std::slice::from_ref(r),
            producers,
            &replay,
            false,
        )
    };
    // disjoint declarations: the shortcut stands
    gate(&nonzero, &engine_window()).expect("a first-field non-zero on disjoint declarations");
    // THE PLANT: a declaration that holds an independent field (not evaluated here)
    let independent = decision_fields()
        .iter()
        .find(|f| f.role == FieldRole::Independent)
        .unwrap()
        .field
        .p();
    let mut overlap = engine_window();
    overlap.push(independent);
    overlap.sort_unstable();
    let mut planted = nonzero.clone();
    planted.producer_fields = Some(overlap.clone());
    assert_eq!(
        name(gate(&planted, &overlap)),
        Err(RefusalName::FieldsOverlap)
    );
}

/// The plants on a passing modular C2 record: the shared verifier releases it with the full family; (a)
/// truncated to its first (standard) field, (b) that field written four times, (c) its operand deleted: each
/// refused by its name; with no replay, or the producers of other bound inputs: refused.
#[test]
fn a_zero_needs_the_full_distinct_family_its_operand_and_its_replay() {
    let name = |r: Result<certificate::GateReport, certificate::GateRefusal>| {
        r.map(|_| ()).map_err(|e| e.name)
    };
    let (ids, c, digest) = passing_c2();
    let replay = move |_: &Certificate| Some(digest.clone());
    let gate =
        |c: &Certificate, producers: &[u64], replay: &dyn Fn(&Certificate) -> Option<String>| {
            verify(&ids, &[], std::slice::from_ref(c), producers, replay, true)
        };
    let Evidence::Modular { fields, .. } = &c.evidence else {
        panic!("a modular record: {c:?}")
    };
    assert_eq!(fields.len(), 4);
    assert!(fields.iter().all(|f| f.zero));
    assert_eq!(c.verdict, Verdict::Holds);
    let r = gate(&c, &engine_window(), &replay).unwrap();
    assert_eq!((r.obligations, r.holds), (1, 1));
    let with_fields = |f: Vec<certificate::FieldOutcome>| {
        let mut t = c.clone();
        if let Evidence::Modular { fields, .. } = &mut t.evidence {
            *fields = f;
        }
        t
    };
    // (a) truncated to its first standard field: a short family for a zero
    let a = with_fields(fields[..1].to_vec());
    assert_eq!(
        name(gate(&a, &engine_window(), &replay)),
        Err(RefusalName::FieldFamily)
    );
    // (b) that field written four times: one characteristic, repeated
    let b = with_fields(vec![fields[0].clone(); 4]);
    assert_eq!(
        name(gate(&b, &engine_window(), &replay)),
        Err(RefusalName::FieldFamily)
    );
    // the family out of its order, or a field under another role: refused alike
    let mut swapped = fields.clone();
    swapped.swap(1, 2);
    assert_eq!(
        name(gate(&with_fields(swapped), &engine_window(), &replay)),
        Err(RefusalName::FieldFamily)
    );
    let mut role = fields.clone();
    role[2].role = "standard".into();
    assert_eq!(
        name(gate(&with_fields(role), &engine_window(), &replay)),
        Err(RefusalName::FieldFamily)
    );
    // (c) its operand deleted
    let mut op = c.clone();
    op.operand = None;
    assert_eq!(
        name(gate(&op, &engine_window(), &replay)),
        Err(RefusalName::OperandMissing)
    );
    // no replay: refused, never a skipped comparison
    assert_eq!(
        name(gate(&c, &engine_window(), &no_replay)),
        Err(RefusalName::OperandUnbound)
    );
    // the producers' fields of other bound inputs (exact algebra: none)
    assert_eq!(
        name(gate(&c, &[], &replay)),
        Err(RefusalName::ProducerFieldsMismatch)
    );
    // the one-field form stays for a faithful non-zero witness (a check that may fail)
    let mut nz = with_fields(vec![certificate::FieldOutcome {
        zero: false,
        ..fields[0].clone()
    }]);
    nz.verdict = Verdict::Fails;
    nz.disposition = Disposition::Published;
    let r = verify(&ids, &[], &[nz.clone()], &engine_window(), &replay, false).unwrap();
    assert_eq!((r.obligations, r.fails), (1, 1));
    // ... but not in the second field
    let nz2 = with_fields(vec![certificate::FieldOutcome {
        zero: false,
        ..fields[1].clone()
    }]);
    assert_eq!(
        name(verify(
            &ids,
            &[],
            &[Certificate {
                verdict: Verdict::Fails,
                ..nz2
            }],
            &engine_window(),
            &replay,
            false
        )),
        Err(RefusalName::FieldFamily)
    );
}

/// A residual proportional to the first prime is zero in the first field only. Decided by the full family it is
/// never a zero (the standard pair disagrees: refused by name, `exact::fields_verdict`); its record truncated to
/// the first field and rewritten "holds" is refused `FieldFamily`.
#[test]
fn a_residual_proportional_to_the_first_prime_is_not_a_zero() {
    let name = |r: Result<certificate::GateReport, certificate::GateRefusal>| {
        r.map(|_| ()).map_err(|e| e.name)
    };
    certificate::set_recording(true);
    certificate::set_producer_fields(&engine_window());
    let o = vec![id(Boundary::OrderCheck, "C2", 1)];
    let x = 7 * u128::from(PrimeField::standard().p());
    let e = decide(o[0].clone(), x).unwrap_err();
    assert!(e.contains("StandardPairDisagree"), "{e}");
    let certs = certificate::take_scope("scope-1");
    assert_eq!(certs.len(), 1);
    let Evidence::Modular { fields, .. } = &certs[0].evidence else {
        panic!("{:?}", certs[0])
    };
    assert_eq!(
        fields.iter().map(|f| f.zero).collect::<Vec<_>>(),
        vec![true, false, false, false]
    );
    let digest = certificate::sha256_hex(x.to_string().as_bytes());
    let replay = move |_: &Certificate| Some(digest.clone());
    assert_eq!(
        name(verify(&o, &[], &certs, &engine_window(), &replay, true)),
        Err(RefusalName::StandardPairDisagree)
    );
    let mut forged = certs[0].clone();
    forged.verdict = Verdict::Holds;
    if let Evidence::Modular { fields, .. } = &mut forged.evidence {
        fields.truncate(1);
    }
    assert_eq!(
        name(verify(
            &o,
            &[],
            &[forged.clone()],
            &engine_window(),
            &replay,
            true
        )),
        Err(RefusalName::FieldFamily)
    );
    // the four evaluations kept and the verdict rewritten "holds": they do not give it
    let mut forged4 = certs[0].clone();
    forged4.verdict = Verdict::Holds;
    assert_eq!(
        name(verify(&o, &[], &[forged4], &engine_window(), &replay, true)),
        Err(RefusalName::SubstitutedEvidence)
    );
    // The residual's C2 identity given a Holds record with the genuine producer's exact witness ("the zero
    // functional in canonical form"): an exact witness proves nothing by itself
    let exact = |operand: Option<Operand>, verdict: Verdict| Certificate {
        evidence: Evidence::Exact {
            witness: "the zero functional in canonical form".into(),
        },
        verdict,
        operand,
        ..certs[0].clone()
    };
    let zero_form = || Some(Operand::of_text(certificate::EXACT_ZERO_TEXT, &[]));
    let gate = |c: Certificate, replay: &dyn Fn(&Certificate) -> Option<String>| {
        name(verify(&o, &[], &[c], &engine_window(), replay, true))
    };
    // no operand: refused, never counted a hold
    assert_eq!(
        gate(exact(None, Verdict::Holds), &replay),
        Err(RefusalName::OperandMissing)
    );
    // the residual's own operand (it replays): not the exact zero form
    assert_eq!(
        gate(
            exact(Some(Operand::of_text(&x.to_string(), &[])), Verdict::Holds),
            &replay
        ),
        Err(RefusalName::SubstitutedEvidence)
    );
    // the zero form's operand: the consumer's replay of the residual it bound is not the zero form
    assert_eq!(
        gate(exact(zero_form(), Verdict::Holds), &replay),
        Err(RefusalName::OperandUnbound)
    );
    // no replay at all (an exact record skipped the replay)
    assert_eq!(
        gate(exact(zero_form(), Verdict::Holds), &no_replay),
        Err(RefusalName::OperandUnbound)
    );
    // an exact witness of a non-zero
    assert_eq!(
        gate(exact(zero_form(), Verdict::Fails), &replay_zero),
        Err(RefusalName::SubstitutedEvidence)
    );
    // the honest exact zero: a consumer whose bound operand IS the zero form re-establishes it, and releases
    let r = verify(
        &o,
        &[],
        &[exact(zero_form(), Verdict::Holds)],
        &engine_window(),
        &replay_zero,
        true,
    )
    .unwrap();
    assert_eq!((r.obligations, r.holds), (1, 1));
}

/// ONE record buffer per certified invocation. (a) With process recording on, an ORDINARY prune of the input leaves
/// its record of one dropped class in the process's sink (only that one: the others taken); that record suppressed,
/// the certified prune of the same input and producers must refuse `UnaccountedDecision` naming it: it never borrows
/// the earlier record. (b) An invocation that records that class and then returns EARLY (an error before it takes
/// its record) leaves nothing behind: a second invocation in the same thread, the same record suppressed, is refused
/// alike. Unplanted, the certified prune passes with its own records.
#[test]
fn an_invocation_never_borrows_another_ones_records() {
    use feynkit_renorm::brst::{self, Brst};
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    certificate::plant_clear();
    certificate::set_producer_fields(&engine_window());
    let raw = Brst::new(&model).breaking_raw().unwrap().clone();
    let w = engine_window();
    let honest = brst::prune_certified(&model, &raw, &w).unwrap();
    let dropped = honest
        .records
        .first()
        .expect("the raw breaking drops a class by its record")
        .identity
        .clone();
    // the outcome of the certified prune with the dropped class's record suppressed
    let outcome = || {
        certificate::plant_suppress(dropped.clone());
        let e = brst::prune_certified(&model, &raw, &w)
            .map(|c| format!("ACCEPTED with {} records", c.records.len()))
            .unwrap_or_else(|e| e.to_string());
        certificate::plant_clear();
        e
    };
    let refused =
        |e: &str| e.contains("UnaccountedDecision") && e.contains(&format!("{:?}", dropped.class));
    // (a) the process's sink prepopulated by an ordinary prune of the same input: its record of the dropped class
    // (the same producers' fields: the process's declaration) left there alone
    certificate::set_recording(true);
    brst::prune(&model, &raw).unwrap();
    let stale = certificate::take()
        .into_iter()
        .find(|c| c.identity == dropped)
        .expect("the ordinary prune records the dropped class");
    certificate::record(stale.clone());
    certificate::set_recording(false);
    let a = outcome();
    let left_in_sink = certificate::take();
    // (b) an invocation that records the class, then returns early with an error before taking it
    let early = || -> Result<(), String> {
        let _invocation = certificate::ScopeGuard::hold_bound(&w);
        certificate::record(stale.clone());
        Err("an early error: the record was never taken".into())
    };
    assert!(early().is_err());
    let b = outcome();
    assert!(
        refused(&a) && refused(&b),
        "(a) the global sink prepopulated: {a}\n(b) an early error, then a second invocation in the same thread: {b}"
    );
    assert_eq!(
        left_in_sink,
        vec![stale],
        "the ordinary prune's record stayed in the process's sink, untaken by the certified invocation"
    );
    // unplanted: the certified prune passes with its own records, equal to the first
    let again = brst::prune_certified(&model, &raw, &w).unwrap();
    assert_eq!(again.records, honest.records);
    assert_eq!(again.invocation, honest.invocation);
}

/// Concurrent certified invocations on ONE input (here the raw breaking functional), bound to different producers'
/// fields, while a third thread changes the process's declaration: each invocation is serialised
/// (`certificate::exclusive`), keeps its own records and fields, and equals the serial invocation.
#[test]
fn concurrent_invocations_on_one_input_keep_their_own_records_and_fields() {
    use feynkit_renorm::brst::{self, Brst};
    let model = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    certificate::plant_clear();
    certificate::set_producer_fields(&engine_window());
    let b = Brst::new(&model);
    let raw = b.breaking_raw().unwrap().clone();
    let w0 = feynkit_renorm::certificate::engine_and_fit_window(0).unwrap();
    // a second window as a TEST declaration (production admits offset 0 only): the first eight primes and
    // indices 10 to 17 of the standard sequence, sorted and deduplicated, as the fits' window at offset 10 was
    let w10 = {
        let mut w: Vec<u64> = feynkit_renorm::exact::PrimeSequence::standard()
            .take(18)
            .enumerate()
            .filter(|(i, _)| *i < 8 || *i >= 10)
            .map(|(_, f)| f.p())
            .collect();
        w.sort_unstable();
        w.dedup();
        w
    };
    let serial = brst::prune_certified(&model, &raw, &w0).unwrap();
    assert!(!serial.records.is_empty());
    let (ra, rb) = std::thread::scope(|s| {
        let a = s.spawn(|| {
            (0..2)
                .map(|_| brst::prune_certified(&model, &raw, &w0).unwrap())
                .collect::<Vec<_>>()
        });
        let bb = s.spawn(|| {
            (0..2)
                .map(|_| brst::prune_certified(&model, &raw, &w10).unwrap())
                .collect::<Vec<_>>()
        });
        let flip = s.spawn(|| {
            for i in 0..40 {
                certificate::set_producer_fields(if i % 2 == 0 { &w0 } else { &w10 });
            }
        });
        flip.join().unwrap();
        (a.join().unwrap(), bb.join().unwrap())
    });
    for c in &ra {
        assert_eq!(c.records, serial.records);
        assert_eq!(c.invocation, serial.invocation);
    }
    for c in &rb {
        assert_eq!(c.records.len(), serial.records.len());
        assert!(
            c.records
                .iter()
                .all(|r| r.producer_fields.as_deref() == Some(&w10[..]))
        );
        assert_eq!(c.invocation.producer_fields, w10);
        assert_eq!(c.invocation.candidates, serial.invocation.candidates);
        assert_eq!(c.invocation.survivors, serial.invocation.survivors);
        assert_eq!(c.invocation.result_sha256, serial.invocation.result_sha256);
    }
}

/// `Identity.multiplicity` (k; 0 for a numeric model) is a TYPED coordinate of a decision, folded into neither `word`
/// nor `scope`: two identities that differ only by it are two decisions; a record of the current schema (/5) states
/// it as its own member and reads it back as a `u32`; a record without it, or with a value that is not a `u32`, does
/// not read. A record of schema /3 or /4 is refused by its schema, with or without the member (nothing is defaulted).
#[test]
fn the_multiplicity_is_a_typed_coordinate_folded_into_neither_word_nor_scope() {
    use serde_json::json;
    let a = id(Boundary::Prune, "prune", 0);
    assert_eq!(a.multiplicity, 0, "a numeric model's multiplicity");
    let mut b = a.clone();
    b.multiplicity = 3;
    assert_ne!(a, b, "two decisions");
    assert_eq!(
        (&a.scope, &a.word),
        (&b.scope, &b.word),
        "neither scope nor word carries it"
    );
    let c = Certificate {
        schema: certificate::CERTIFICATE_SCHEMA.to_owned(),
        identity: b.clone(),
        proposition: "x vanishes".to_owned(),
        disposition: Disposition::Discarded,
        verdict: Verdict::Holds,
        operand: None,
        producer_fields: Some(vec![]),
        evidence: Evidence::Exact {
            witness: "w".to_owned(),
        },
    };
    let v = c.to_json();
    assert_eq!(v["schema"], json!("gamma5-zero-cert/5"));
    assert_eq!(v["identity"]["multiplicity"], json!(3));
    assert_eq!(v["identity"]["scope"], json!(a.scope));
    assert_eq!(v["identity"]["word"], json!(null));
    assert_eq!(Certificate::from_json(&v).unwrap(), c);
    for bad in [
        json!("3"),
        json!(-1),
        json!(u64::from(u32::MAX) + 1),
        json!(null),
    ] {
        let mut w = v.clone();
        w["identity"]["multiplicity"] = bad.clone();
        let e = Certificate::from_json(&w).map(|_| ()).unwrap_err();
        assert!(e.contains("multiplicity"), "{bad}: {e}");
    }
    let mut w = v.clone();
    w["identity"]
        .as_object_mut()
        .unwrap()
        .remove("multiplicity");
    let e = Certificate::from_json(&w).map(|_| ()).unwrap_err();
    assert!(e.contains("multiplicity"), "{e}");
    // Records of schema /3 and /4 are refused by their schema, with the member or without it
    for schema in [
        certificate::CERTIFICATE_SCHEMA_R7,
        certificate::CERTIFICATE_SCHEMA_R8,
    ] {
        let mut old = Certificate {
            identity: a.clone(),
            ..c.clone()
        }
        .to_json();
        old["schema"] = json!(schema);
        let e = Certificate::from_json(&old).map(|_| ()).unwrap_err();
        assert!(e.contains("schema"), "{schema}: {e}");
        old["identity"]
            .as_object_mut()
            .unwrap()
            .remove("multiplicity");
        let e = Certificate::from_json(&old).map(|_| ()).unwrap_err();
        assert!(e.contains("schema"), "{schema}: {e}");
    }
}
