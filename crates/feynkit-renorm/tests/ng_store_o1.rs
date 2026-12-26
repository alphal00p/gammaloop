//! The production entry point of the order step for the symbolic model `sm_ng`: the port model at the step's
//! sampling size (`classes::step_model`), the basis files named for the model (`order_loop::BasesPaths::under`; the
//! one-family names unchanged), and the step's command line: a symbolic port model no longer exits `NoSamplingSize`,
//! reads `--sampling-margin`, and refuses the producer's comparison stores (`--compare-store`, `order1-step
//! --store`) before any file is opened; a numeric one refuses the margin.

use std::path::Path;
use std::process::Command;

use feynkit_renorm::{classes::step_model, order_loop::BasesPaths, spec::Model};

#[test]
fn the_step_model_of_sm_ng_is_sampled_at_the_step_minimum_plus_the_margin() {
    let (m, s) = step_model("sm_ng", 1, None).unwrap();
    let (step, size) = s.expect("sampled");
    let per: Vec<(i32, usize)> = step.per_ghost.iter().map(|g| (g.ghost_number, g.minimum)).collect();
    assert_eq!((per, step.minimum), (vec![(0, 4), (1, 5), (2, 6)], 6));
    assert_eq!((size.minimum, size.margin, m.generations()), (6, 0, 6));
    let (m2, s2) = step_model("sm_ng", 1, Some(2)).unwrap();
    assert_eq!((s2.unwrap().1.size(), m2.generations()), (8, 8));
    // a numeric model: as built, no record; a margin refused
    let (one, none) = step_model("sm_one_family", 1, None).unwrap();
    assert!(none.is_none());
    let built = Model::builtin("sm_one_family").unwrap();
    assert_eq!((one.name(), one.generations(), one.is_symbolic()), (built.name(), built.generations(), false));
    assert_eq!(one.spec().generations, built.spec().generations);
    let e = step_model("sm_one_family", 1, Some(0)).unwrap_err();
    assert!(e.contains("numeric multiplicity"), "{e}");
}

#[test]
fn the_basis_files_are_named_for_the_model() {
    let d = Path::new("D");
    let one = BasesPaths::under(d, &Model::builtin("sm_one_family").unwrap());
    // exactly the three names the step read before (bin/feynkit-mu-ladder.rs `bases_under`)
    assert_eq!(one.counterterm, d.join("bases/sm_one_family_counterterm_Q.json.gz"));
    assert_eq!(one.breaking, d.join("bases/sm_one_family_breaking_N.json.gz"));
    assert_eq!(one.singular, d.join("bases_rows/singular1.json.gz"));
    // sm_ng: the layout of `feynkit-bases write --order 1`
    let ng = BasesPaths::under(d, &step_model("sm_ng", 1, None).unwrap().0);
    assert_eq!(ng.counterterm, d.join("bases/sm_ng_counterterm_Q.json.gz"));
    assert_eq!(ng.breaking, d.join("bases/sm_ng_breaking_N.json.gz"));
    assert_eq!(ng.singular, d.join("bases_rows/singularN_g.json.gz"));
}

/// The step binary on paths that do not exist: its stderr and exit code.
fn step(args: &[&str]) -> (i32, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_feynkit-mu-ladder")).args(args).output().expect("the binary runs");
    (out.status.code().unwrap_or(-1), String::from_utf8_lossy(&out.stderr).into_owned())
}

fn common<'a>(port: &'a str, out: &'a str) -> Vec<&'a str> {
    vec![
        "--port-model", port, "--model", "/nonexistent/m.json", "--classes", "/nonexistent/classes", "--plan",
        "/nonexistent/plan.json", "--bases", "/nonexistent/bases", "--verdict", "/nonexistent/verdict.json",
        "--verdict-sha256", "00", "--out", out,
    ]
}

#[test]
fn the_step_command_line_of_a_symbolic_model() {
    let tmp = std::env::temp_dir().join(format!("ng_store_o1_cli_{}", std::process::id()));
    let out = tmp.join("out");
    let out = out.to_str().unwrap();
    // sm_ng --admission-only: past the model (no NoSamplingSize), refused at the binding file that does not exist
    let mut a = vec!["order-step", "--order", "1", "--target", "2", "--admission-only"];
    a.extend(common("sm_ng", out));
    let (rc, e) = step(&a);
    assert_eq!(rc, 2, "{e}");
    assert!(!e.contains("NoSamplingSize") && e.contains("/nonexistent/verdict.json"), "{e}");
    // with a margin: read (not refused as unread)
    let mut b = a.clone();
    b.extend(["--sampling-margin", "1"]);
    let (_, e) = step(&b);
    assert!(!e.contains("sampling-margin") && e.contains("/nonexistent/verdict.json"), "{e}");
    // the producer's comparison: refused before any file is opened
    let mut c = vec!["order-step", "--order", "1", "--target", "2", "--compare-store", "/nonexistent/s.json"];
    c.extend(common("sm_ng", out));
    let (rc, e) = step(&c);
    assert!(rc == 2 && e.contains("--compare-store: a store of a symbolic port model"), "{e}");
    let mut d = vec!["order1-step", "--store", "/nonexistent/s.json"];
    d.extend(common("sm_ng", out));
    let (rc, e) = step(&d);
    assert!(rc == 2 && e.contains("--store: a store of a symbolic port model"), "{e}");
    // order1-step of sm_ng without --store: past the options, refused at the binding file
    let mut f = vec!["order1-step"];
    f.extend(common("sm_ng", out));
    let (rc, e) = step(&f);
    assert!(rc == 2 && e.contains("/nonexistent/verdict.json"), "{e}");
    // a numeric model: the margin is refused (given and not read); order1-step still requires --store
    let mut g = vec!["order-step", "--order", "1", "--target", "2", "--admission-only", "--sampling-margin", "1"];
    g.extend(common("sm_one_family", out));
    let (rc, e) = step(&g);
    assert!(rc == 2 && e.contains("sampling-margin"), "{e}");
    let mut h = vec!["order1-step"];
    h.extend(common("sm_one_family", out));
    let (rc, e) = step(&h);
    assert!(rc == 2 && e.contains("--store"), "{e}");
    let _ = std::fs::remove_dir_all(tmp);
}

/// The step's admission of a symbolic model's bases against its sampling. A bases directory whose manifest records
/// the step's model, order and sampling and the three files' digests passes; each planted difference is refused
/// `BasesSampling` naming it: another margin, size, minimum, loop order of the sampling, order, port model, a file's
/// bytes, a file not named, no manifest.
#[test]
fn bases_generated_at_another_sampling_size_are_refused() {
    use feynkit_renorm::{classes::sampling_record, group_graphs::sha256_hex, order_loop::check_bases_sampling};
    let (m, s) = step_model("sm_ng", 1, None).unwrap();
    let (step, size) = s.unwrap();
    let rec = sampling_record(&step, &size);
    let dir = std::env::temp_dir().join(format!("ng_store_o1_bases_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let paths = BasesPaths::under(&dir, &m);
    let mut files = Vec::new();
    for (k, p) in [&paths.counterterm, &paths.breaking, &paths.singular].into_iter().enumerate() {
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        let bytes = format!("basis file {k}").into_bytes();
        std::fs::write(p, &bytes).unwrap();
        files.push(serde_json::json!({"path": p.strip_prefix(&dir).unwrap().to_str().unwrap(), "sha256": sha256_hex(&bytes)}));
    }
    let manifest = serde_json::json!({"port_model": "sm_ng", "order": 1, "sampling": rec, "files": files, "tool": "feynkit-bases write"});
    let write = |v: &serde_json::Value| std::fs::write(dir.join("manifest.json"), v.to_string()).unwrap();
    let check = || check_bases_sampling(&dir, &paths, "sm_ng", 1, &rec);
    write(&manifest);
    let ok = check().unwrap();
    assert_eq!(ok["sampling"]["size"], serde_json::json!(6));
    let refused = |v: serde_json::Value, what: &str| {
        write(&v);
        let e = check().unwrap_err();
        assert!(e.starts_with("BasesSampling:") && e.contains(what), "{what}: {e}");
    };
    let mut v = manifest.clone();
    v["sampling"]["margin"] = serde_json::json!(1);
    v["sampling"]["size"] = serde_json::json!(7);
    refused(v, "margin");
    let mut v = manifest.clone();
    v["sampling"]["size"] = serde_json::json!(7);
    refused(v, "size");
    let mut v = manifest.clone();
    v["sampling"]["minimum"] = serde_json::json!(5);
    refused(v, "minimum");
    let mut v = manifest.clone();
    v["sampling"]["loop_order"] = serde_json::json!(2);
    refused(v, "loop_order");
    let mut v = manifest.clone();
    v["order"] = serde_json::json!(2);
    refused(v, "loop order 2");
    let mut v = manifest.clone();
    v["port_model"] = serde_json::json!("sm");
    refused(v, "port model");
    let mut v = manifest.clone();
    v["files"].as_array_mut().unwrap().remove(2);
    refused(v, "does not name bases_rows/singularN_g.json.gz");
    write(&manifest);
    std::fs::write(&paths.breaking, b"another basis").unwrap();
    let e = check().unwrap_err();
    assert!(e.starts_with("BasesSampling:") && e.contains("sm_ng_breaking_N.json.gz has sha256"), "{e}");
    std::fs::remove_file(dir.join("manifest.json")).unwrap();
    let e = check().unwrap_err();
    assert!(e.starts_with("BasesSampling:") && e.contains("manifest.json"), "{e}");
    let _ = std::fs::remove_dir_all(dir);
}

mod ng_fits_support;
mod ng_reader_support;

/// The digests of the basis files the step DECODED are bound to those its admission found in the manifest: equal
/// passes; another digest of any role, a role missing or one more is refused `BasesSampling` naming it (a file
/// replaced between the admission and the decoding).
#[test]
fn the_decoded_bases_are_bound_to_the_manifest_digests() {
    use feynkit_renorm::order_loop::bind_bases_digests;
    use std::collections::BTreeMap;
    let roles = ["counterterm", "breaking", "singular"];
    let decoded: BTreeMap<String, String> = roles.iter().map(|r| ((*r).to_owned(), format!("{r}-sha"))).collect();
    let record = serde_json::json!({"files": decoded.clone()});
    bind_bases_digests(&record, &decoded).unwrap();
    for r in roles {
        let mut other = decoded.clone();
        other.insert(r.to_owned(), "another".into());
        let e = bind_bases_digests(&record, &other).unwrap_err();
        assert!(e.starts_with("BasesSampling:") && e.contains(&format!("the {r} basis")), "{e}");
    }
    let mut fewer = decoded.clone();
    fewer.remove("singular");
    let e = bind_bases_digests(&record, &fewer).unwrap_err();
    assert!(e.starts_with("BasesSampling:"), "{e}");
    let mut more = decoded.clone();
    more.insert("extra".into(), "x".into());
    let e = bind_bases_digests(&serde_json::json!({"files": more}), &decoded).unwrap_err();
    assert!(e.starts_with("BasesSampling:"), "{e}");
}


/// A fit of the symbolic model with its verification switched off is refused `EvidenceMissing` AT THE FIT on the step
/// path (`orders::match_local`), before the hook; the step's guard `order_l::refuse_unverified_fits` (called after
/// the fits and before the closing) stays as defence in depth. Planted on a REAL fit of sm_ng (the `B B` unit):
/// - the fit with its verification switched off: `EvidenceMissing` at the fit, the hook unchanged;
/// - the guard, reached by a HAND-BUILT fit (the real verified fit with its verification record set to
///   `Skipped`; the step path can no longer make one): `UnverifiedFit` by the fit's own record;
/// - the guard by the hook's count: `slow::the_guard_refuses_the_hook_count_of_the_measurement_path` (over a minute);
/// - the same fit verified passes; a fit whose verification did not run is refused.
#[test]
fn an_unverified_fit_is_refused_before_the_store() {
    use feynkit_renorm::functional::LocalFunctional;
    use feynkit_renorm::mu_ladder::order_l::{refuse_unverified_fits, unverified_fit_records};
    use feynkit_renorm::orders::{ClassSelection, FitOptions, OrderError, Verification, match_local};
    use symbolica::atom::Atom;
    let ng = ng_fits_support::sm_ng(1);
    let ctx = ng_fits_support::context(&ng, 1);
    let lead = feynkit_renorm::classes::canonical(&ng, &ng_fits_support::class(&["B", "B"]));
    let basis = feynkit_renorm::bases::all_order_basis_on(&ng, 0, 1, Some(std::slice::from_ref(&lead))).unwrap();
    let els = feynkit_renorm::orders::elements(&basis);
    let plain = basis
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|s| s.degree() == 0) && e.form == 'b')
        .expect("B B");
    let sel = ClassSelection::subset(std::slice::from_ref(&lead), "the planted B B unit");
    let ro = [feynkit_renorm::readout::Readout::kf(0, 1).unwrap()];
    let times = |f: &LocalFunctional, c: &Atom| LocalFunctional::integrate(f.density().scale(ng.fields(), c).unwrap()).unwrap();
    let good = times(&plain.functional, &ng_fits_support::monomial(&ctx, &plain.functional, 1));
    let data = ng_fits_support::pole_data(&ng, 1, &good);
    // verified: passes
    let before = unverified_fit_records();
    let ok = match_local(&ctx, &data, &ro, &els, &sel, &FitOptions::default()).unwrap();
    assert!(matches!(ok.dimensions.verification, Verification::Verified(_)));
    refuse_unverified_fits([("B B verified".to_owned(), &ok.dimensions.verification)], unverified_fit_records() - before).unwrap();
    // the plant: the same fit with its verification switched off is refused at the fit, before the hook
    let before = unverified_fit_records();
    match match_local(&ctx, &data, &ro, &els, &sel, &FitOptions::unverified("the plant")) {
        Err(OrderError::Invalid(m)) => assert!(m.starts_with("EvidenceMissing:") && m.contains("the plant"), "{m}"),
        Err(e) => panic!("expected EvidenceMissing at the fit, got {e}"),
        Ok(_) => panic!("an unverified fit of sm_ng was returned on the step path"),
    }
    assert_eq!(unverified_fit_records() - before, 0, "refused at the fit: the hook is not reached");
    // the guard by the fit's own record: a hand-built fit (the verified fit, its verification record switched off)
    let mut hand = ok.clone();
    hand.dimensions.verification = Verification::Skipped("hand-built".to_owned());
    let e = refuse_unverified_fits([("ghost 0 key (0, 1)".to_owned(), &hand.dimensions.verification)], 0).unwrap_err();
    assert!(e.starts_with("UnverifiedFit:") && e.contains("ghost 0 key (0, 1)") && e.contains("switched off (hand-built)"), "{e}");
    // a verification that did not run
    let e = refuse_unverified_fits([("x".to_owned(), &Verification::NotRun)], 0).unwrap_err();
    assert!(e.starts_with("UnverifiedFit:") && e.contains("not run"), "{e}");
}

/// Over a minute (the run's model file written by the multiplet writer, then real fits): the crate's `slow::`
/// convention (the gate runs it with `--ignore-default-filter`).
mod slow {
    use super::*;

    /// The step's guard by the hook's count (the guard stays as defence in depth): the measurement path
    /// (`fit_cost::record_fits` with `FitOptions::unverified`, the one entry that still fits a symbolic model without
    /// verification, counting `Unverified` at the hook) on the REAL record of `B B` of a run of order 1. The guard
    /// refuses `UnverifiedFit` by the hook's count although the step's own fit records all say verified.
    #[test]
    fn the_guard_refuses_the_hook_count_of_the_measurement_path() {
        use feynkit_renorm::mu_ladder::order_l::{refuse_unverified_fits, unverified_fit_records};
        use feynkit_renorm::orders::{FitOptions, Verification};
        let ng = ng_fits_support::sm_ng(1);
        let ctx = ng_fits_support::context(&ng, 1);
        let record = ng_reader_support::gz("tests/fixtures/ng_reader/B_B.class_record.json.gz");
        let model_text = ng_reader_support::model_text();
        let before = unverified_fit_records();
        let (read, fits) = feynkit_renorm::fit_cost::record_fits(
            &ctx,
            &model_text,
            &[("B_B".to_owned(), record)],
            2,
            &FitOptions::unverified("a measurement"),
        )
        .unwrap();
        let delta = unverified_fit_records() - before;
        assert!(read == 1 && !fits.is_empty() && delta > 0, "read {read}, {} fits, hook {delta}", fits.len());
        // the keys B B holds data for are fitted without verification; the others (no class of their ghost number in
        // this one record) are refused by the fit; none is verified
        let unverified = fits.iter().filter(|f| f.outcome == "fitted, not verified (a measurement)").count();
        let outcomes: Vec<String> = fits.iter().map(|f| format!("ghost {} key {:?}: {}", f.ghost, f.key, f.outcome)).collect();
        assert!(unverified > 0 && fits.iter().all(|f| f.outcome != "fitted and verified"), "{outcomes:#?}");
        println!("measurement path on B B: {unverified} of {} fits not verified, hook Unverified +{delta}", fits.len());
        for o in &outcomes {
            println!("  {}", o.chars().take(160).collect::<String>());
        }
        let verified = Verification::Verified(3);
        let e = refuse_unverified_fits([("B B".to_owned(), &verified)], delta).unwrap_err();
        assert!(e.starts_with("UnverifiedFit:") && e.contains("reached the hook as Unverified"), "{e}");
        refuse_unverified_fits([("B B".to_owned(), &verified)], 0).unwrap();
    }

    /// The LIBRARY's order step admits a symbolic model's bases itself, after the binding, the plan and the model file
    /// are verified (the committed verdict, plan and model file of a run of order 1): no bases directory, or a
    /// manifest of another sampling size, is refused `BasesSampling` before any record or basis is read; with another
    /// pin the binding is refused first and no manifest is opened. Slow: each call re-runs the plan's proofs (over 60
    /// s in all).
    #[test]
    fn the_library_step_admits_the_bases_after_the_chain() {
        use feynkit_renorm::mu_ladder::order_l::{BindingInput, Sampling, StepInputs, order_step};
        use super::ng_reader_support::{gz, model_text};
        let (model, _) = step_model("sm_ng", 1, None).unwrap();
        let tmp = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("ng_store_o1_lib_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();
        let (plan, mfile, bases_dir) = (tmp.join("plan.json"), tmp.join("model.json"), tmp.join("bases"));
        std::fs::write(&plan, gz("tests/fixtures/ng_reader/order1_plan.json.gz")).unwrap();
        std::fs::write(&mfile, model_text()).unwrap();
        let verdict = gz("tests/fixtures/ng_reader/order1_verdict.json.gz").into_bytes();
        let pin = feynkit_renorm::group_graphs::sha256_hex(&verdict);
        let classes = tmp.join("no_classes");
        let step = |dir: Option<&Path>, pin: &str| {
            order_step(&StepInputs {
                model: &model,
                model_file: &mfile,
                classes_dir: &classes,
                bases: BasesPaths::under(&bases_dir, &model),
                bases_dir: dir,
                order: 1,
                target: 2,
                lower: None,
                plan_file: &plan,
                row_form: "exact_rank",
                binding: BindingInput { bytes: &verdict, pin },
                component_model: None,
                // No component model at order 1, so no receipt (direct-run's field; `(None, None)`)
                component_model_receipt: None,
                admission_only: true,
                sampling: Sampling::default(),
            })
            .map(|_| ())
            .unwrap_err()
        };
        // no bases directory for a symbolic model: refused, after the chain
        let e = step(None, &pin);
        assert!(e.starts_with("BasesSampling:") && e.contains("no bases directory was given"), "{e}");
        // a manifest of another sampling size (the attack4: size 999)
        std::fs::create_dir_all(&bases_dir).unwrap();
        std::fs::write(
            bases_dir.join("manifest.json"),
            serde_json::json!({"port_model": "sm_ng", "order": 1, "files": [],
                "sampling": {"loop_order": 1, "minimum": 6, "margin": 993, "size": 999}})
            .to_string(),
        )
        .unwrap();
        let e = step(Some(&bases_dir), &pin);
        assert!(e.starts_with("BasesSampling:") && e.contains("margin"), "{e}");
        // another pin: the binding is refused first (no manifest opened: none exists at this path)
        let e = step(Some(&tmp.join("nonexistent")), &"0".repeat(64));
        assert!(e.starts_with("BindingNotThePin"), "{e}");
        let _ = std::fs::remove_dir_all(tmp);
    }
}
