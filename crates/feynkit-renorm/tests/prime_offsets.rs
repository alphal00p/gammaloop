//! The admitted prime offsets are EXACTLY {0}. Every own, legacy-lower and summary offset is checked BEFORE any window
//! is built, at every entry kind: the window and the union of the producers' fields, a producer report's statements,
//! the lower provenance and the step's producers, a step's sampling (the CLI's and a library caller's) and the public
//! steps. Offsets 2, 10 and `usize::MAX` are refused by name (`UnsupportedPrimeOffset`), never wrapped, dropped or
//! defaulted. The context's prime and the reconstruction: `tests/order_two_synthetic.rs`,
//! `the_synthetic_order_two_closes_alike_under_another_seed_and_another_prime_set_is_refused`.

use feynkit_renorm::certificate::{
    ADMITTED_PRIME_OFFSETS, admit_prime_offset, engine_and_fit_window,
};
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::mu_ladder::binding::BindingInput;
use feynkit_renorm::mu_ladder::order_l::{
    LowerBytes, PartialInputs, Sampling, StepInputs, lower_provenance, order_step, partial_step,
    producer_offsets, producer_union, step_producers,
};
use feynkit_renorm::order_loop::BasesPaths;
use feynkit_renorm::spec::Model;
use serde_json::json;
use std::path::{Path, PathBuf};

/// The offsets every entry must refuse: a small one, the old repeat's, and one whose window end overflows.
const BAD: [usize; 3] = [2, 10, usize::MAX];

fn refused(e: &str, what: &str) {
    assert!(e.starts_with("UnsupportedPrimeOffset"), "{what}: {e}");
}

#[test]
fn the_admitted_offsets_are_exactly_zero_and_the_window_refuses_every_other() {
    assert_eq!(ADMITTED_PRIME_OFFSETS, [0]);
    assert_eq!(admit_prime_offset(0, "the control").unwrap(), 0);
    assert!(!engine_and_fit_window(0).unwrap().is_empty(), "the control");
    for k in BAD {
        refused(&admit_prime_offset(k, "an offset").unwrap_err(), "admit");
        refused(&engine_and_fit_window(k).unwrap_err(), "the window");
        refused(&producer_union(&[k]).unwrap_err(), "the union alone");
        refused(&producer_union(&[0, k]).unwrap_err(), "the union with 0");
    }
}

#[test]
fn a_producer_report_states_only_admitted_offsets() {
    let ok = json!({"order": 3, "provenance": {"sampling": {"prime_offset": 0}, "producer_offsets": [0]}});
    assert_eq!(producer_offsets(&ok).unwrap(), vec![0], "the control");
    for k in BAD {
        let own = json!({"order": 1, "provenance": {"sampling": {"prime_offset": k}}});
        refused(&producer_offsets(&own).unwrap_err(), "its own");
        let legacy = json!({"order": 2, "provenance": {"sampling": {"prime_offset": 0}},
            "lower_store": {"provenance": {"producer_provenance": {"sampling": {"prime_offset": k}}}}});
        refused(
            &producer_offsets(&legacy).unwrap_err(),
            "its legacy lower producer's",
        );
        let summary = json!({"order": 3, "provenance": {"sampling": {"prime_offset": 0}, "producer_offsets": [0, k]}});
        refused(&producer_offsets(&summary).unwrap_err(), "its summary's");
    }
}

#[test]
fn the_lower_provenance_and_the_step_carry_the_refusal_never_a_window() {
    let text = "{\"store\": \"synthetic\"}";
    for k in BAD {
        let report = serde_json::to_vec(&json!({"order": 1, "target": 2, "store": {"sha256": sha256_hex(text.as_bytes())},
            "binding": {"kind": "gate verdict", "run_dir": "/runs/o1", "run_id": "o1", "pin": "p", "sha256": "s"},
            "provenance": {"final": true, "sampling": {"prime_offset": k}}}))
        .unwrap();
        let pin = sha256_hex(&report);
        let v = lower_provenance(
            &LowerBytes {
                store: text.as_bytes(),
                producer_report: &report,
                producer_pin: &pin,
            },
            2,
            2,
        )
        .unwrap();
        let carried = &v["producer_offsets"];
        refused(
            carried["refused"].as_str().unwrap_or("NOT REFUSED"),
            "lower_provenance",
        );
        // the step: the carried refusal propagates, at every order (nothing is dropped)
        for order in [1, 2, 3] {
            refused(
                &step_producers(order, 0, Some(&v)).unwrap_err(),
                "the carried refusal",
            );
        }
        refused(
            &step_producers(2, k, Some(&json!({"producer_offsets": [0]}))).unwrap_err(),
            "the step's own",
        );
        refused(
            &step_producers(2, 0, Some(&json!({"producer_offsets": [0, k]}))).unwrap_err(),
            "the lower chain's",
        );
    }
    let (offsets, union) = step_producers(2, 0, Some(&json!({"producer_offsets": [0]}))).unwrap();
    assert_eq!(
        (offsets, union),
        (vec![0], engine_and_fit_window(0).unwrap()),
        "the control"
    );
}

fn dummy_bases() -> BasesPaths {
    BasesPaths {
        counterterm: PathBuf::from("/nonexistent/counterterm"),
        breaking: PathBuf::from("/nonexistent/breaking"),
        singular: PathBuf::from("/nonexistent/singular"),
    }
}

#[test]
fn a_sampling_and_the_public_steps_refuse_every_other_offset_before_anything_is_read() {
    assert_eq!(
        Sampling::new(7919, 0).unwrap(),
        Sampling {
            seed: 7919,
            prime_offset: 0
        }
    );
    let model = Model::builtin("sm_one_family").unwrap();
    let none = Path::new("/nonexistent/input");
    let binding = BindingInput {
        bytes: b"{}",
        pin: "0",
    };
    for k in BAD {
        refused(&Sampling::new(0, k).unwrap_err(), "Sampling::new");
        let sampling = Sampling {
            seed: 0,
            prime_offset: k,
        };
        refused(&sampling.check().unwrap_err(), "Sampling::check");
        let e = order_step(&StepInputs {
            model: &model,
            model_file: none,
            classes_dir: none,
            bases: dummy_bases(),
            // Not read for a numeric model (the N_g line's field)
            bases_dir: None,
            order: 2,
            target: 2,
            lower: None,
            plan_file: none,
            row_form: "exact_rank",
            binding,
            component_model: None,
            component_model_receipt: None,
            admission_only: true,
            sampling,
        })
        .map(|_| ())
        .unwrap_err();
        refused(&e, "order_step");
        let e = partial_step(&PartialInputs {
            model: &model,
            model_file: none,
            classes_dir: none,
            classes: &[],
            bases: dummy_bases(),
            order: 2,
            target: 2,
            lower_store: none,
            lower_producer: None,
            plan_file: none,
            row_form: "exact_rank",
            binding,
            sampling,
        })
        .unwrap_err();
        refused(&e, "partial_step");
    }
}
