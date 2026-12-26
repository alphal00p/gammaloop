//! Which bindings of the inputs allow a final result. Every input here is SYNTHETIC (built in memory; no production
//! binding).

use feynkit_renorm::mu_ladder::binding::BindingKind;
use feynkit_renorm::mu_ladder::order_l::{admit_partial_form, inputs_allow_final, step_provenance_of_inputs};
use serde_json::json;

/// A final result needs BOTH the records' binding and the lower store's producer to allow it, at every order:
/// records whose binding does not allow it (the rehearsal index) over a final lower store are not final;
/// gate-bound records over a lower store whose producer was not final are not final; a gate-bound step over a
/// final lower store writes the object it wrote before (no added field). Before the fix the records' binding was
/// ignored at order >= 2.
#[test]
fn a_final_result_needs_both_the_records_binding_and_the_lower_producer() {
    let lower = |f: bool| {
        json!({"final": f, "lower_store_binding": "gate verdict",
            "note": "the lower store's producer was bound by a gate verdict", "producer_report_pin": "p"})
    };
    assert!(inputs_allow_final(BindingKind::GateVerdict, Some(&lower(true))));
    assert!(inputs_allow_final(BindingKind::GateVerdict, None));
    assert!(!inputs_allow_final(BindingKind::RehearsalIndex, Some(&lower(true))));
    assert!(!inputs_allow_final(BindingKind::RehearsalIndex, None));
    assert!(!inputs_allow_final(BindingKind::GateVerdict, Some(&lower(false))));
    assert_eq!(
        step_provenance_of_inputs(BindingKind::GateVerdict, Some(&lower(true)), true),
        json!({"final": true, "lower_store_binding": "gate verdict",
            "note": "the lower store's producer was bound by a gate verdict", "lower_producer_pin": "p"})
    );
}

/// The partial step's admission rule refuses direct data by name and admits tagged data; `partial_step` applies it
/// to the bound records' form.
#[test]
fn the_partial_step_admits_tagged_data_only() {
    use feynkit_renorm::direct::{DirectCertificate, DataForm, DirectOptionLabel};
    admit_partial_form(DataForm::Tagged).unwrap();
    for constant in [DirectCertificate::Complete, DirectCertificate::NotRequested] {
        let e = admit_partial_form(DataForm::Direct { option: DirectOptionLabel::C, constant, space: None }).unwrap_err();
        assert!(e.starts_with("PartialStepOnDirectData"), "{e}");
    }
}

// -------------------------------------------------------------------------------- the stamp at construction

mod f5 {
    use std::collections::BTreeMap;

    use feynkit_renorm::{
        direct::{DirectCertificate, DataForm, DirectOptionLabel},
        exact::PrimeField,
        brst::Brst,
        laurent_data::ParametricLaurent,
        matching::MatchingError,
        params::ParameterSpace,
        readout::{Kind, Laurent, RATIONAL, Readout},
        spec::Model,
    };

    const fn direct(constant: DirectCertificate) -> DataForm {
        DataForm::Direct { option: DirectOptionLabel::A, constant, space: None }
    }

    fn lau(
        field: &PrimeField,
        form: DataForm,
        keys: &[((i32, i32), u64)],
    ) -> Result<Laurent, feynkit_renorm::readout::ReadoutError> {
        let c: BTreeMap<(i32, i32), Vec<u64>> = keys.iter().map(|(k, v)| (*k, vec![*v])).collect();
        Laurent::new_stamped(2, field.clone(), 1, c, false, form)
    }

    fn at(r: Result<Laurent, feynkit_renorm::readout::ReadoutError>) -> Result<Laurent, MatchingError> {
        r.map_err(|e| MatchingError::Layer(e.to_string()))
    }

    /// Interpolation admits every point by its own stamp before anything is joined, and requires one stamp for every
    /// evaluation of the object: a constant 1 at every point with the first point falsely stamped
    /// `zero_convergent_root` was certified `complete` with constant 1; points stamped `complete` and
    /// `zero_convergent_root` alternately (no key) were joined to `complete`.
    #[test]
    fn interpolation_admits_every_point_and_requires_one_stamp() {
        let model = Model::builtin("sm_one_family").unwrap();
        let action = Brst::new(&model).action().unwrap().clone();
        let space = ParameterSpace::new(&model, &action, &[]).unwrap();
        let field = PrimeField::new(1_000_003).unwrap();
        let support = vec![Vec::new()];
        let zcr = direct(DirectCertificate::ZeroConvergentRoot);
        let complete = direct(DirectCertificate::Complete);
        let mut calls = 0;
        let r = ParametricLaurent::interpolate(
            |_| {
                calls += 1;
                at(lau(&field, if calls == 1 { zcr } else { complete }, &[((0, 0), 1)]))
            },
            &support,
            &space,
            &field,
            7,
            2,
        );
        let e = r.map(|p| p.form()).unwrap_err().to_string();
        assert!(e.contains("ZeroConvergentRootWithKey"), "{e}");
        let mut calls = 0;
        let r = ParametricLaurent::interpolate(
            |_| {
                calls += 1;
                at(lau(&field, if calls % 2 == 1 { zcr } else { complete }, &[]))
            },
            &support,
            &space,
            &field,
            7,
            2,
        );
        let e = r.map(|p| p.form()).unwrap_err().to_string();
        assert!(e.contains("InconsistentStamps"), "{e}");
        // the control: one stamp at every point
        let ok = ParametricLaurent::interpolate(
            |_| at(lau(&field, complete, &[((0, 0), 1)])),
            &support,
            &space,
            &field,
            7,
            2,
        )
        .unwrap();
        assert_eq!(ok.form(), complete);
    }

    /// The public raw reads are refused on direct data (crate-internal there), and a `Pole(j)` with `j < 1` built
    /// through the public field is refused at admission (it read the constant diagonal on empty pole-only data).
    #[test]
    fn raw_reads_of_direct_data_and_pole_zero_are_refused() {
        let field = PrimeField::new(1_000_003).unwrap();
        // The class rule of the data (rational data: no constant channel consulted)
        let none = feynkit_renorm::constants::ClassAdmission { order: 2, scheme: feynkit_renorm::constants::Scheme::Direct, ghost: feynkit_renorm::constants::Ghost::One };
        let nr = lau(&field, direct(DirectCertificate::NotRequested), &[]).unwrap();
        for e in [nr.coefficient(0, 0).unwrap_err(), nr.tagged_channels().unwrap_err()] {
            assert!(e.to_string().contains("RawReadOfDirectData"), "{e}");
        }
        let tagged = lau(&field, DataForm::Tagged, &[((0, 1), 5)]).unwrap();
        // the invariant at construction: direct data that contradict their stamp cannot be built
        let e = lau(&field, direct(DirectCertificate::NotRequested), &[((0, 0), 1)]).unwrap_err().to_string();
        assert!(e.contains("ConstantWithoutCertificate"), "{e}");
        let e = lau(&field, direct(DirectCertificate::ZeroConvergentRoot), &[((0, 1), 1)]).unwrap_err().to_string();
        assert!(e.contains("ZeroConvergentRootWithKey"), "{e}");
        assert!(nr.admitted_channels().is_ok());
        assert_eq!(tagged.coefficient(0, 1).unwrap(), vec![5], "the tagged control");
        let pole0 = Readout { kind: Kind::Pole(0), monomial: RATIONAL.to_owned() };
        let e = pole0.value(&nr, &none).unwrap_err().to_string();
        assert!(e.contains("pole(0) needs j >= 1"), "{e}");
        let e = pole0.value(&tagged, &none).unwrap_err().to_string();
        assert!(e.contains("pole(0) needs j >= 1"), "{e}");
    }
}

/// `step_provenance_of_inputs` (order_l.rs) and the inline provenance object of `order_step` (its two arms that
/// use no private constant, copied here VERBATIM) write the same JSON bytes for one input per arm. A difference
/// is a STOP.
#[test]
fn the_step_provenance_equals_the_inline_object_byte_for_byte() {
    let p_inline = |kind: BindingKind, lower_prov: Option<&serde_json::Value>, store_final: bool| match lower_prov {
        Some(p) => {
            json!({"final": store_final, "lower_store_binding": p["lower_store_binding"], "note": p["note"],
            "lower_producer_pin": p["producer_report_pin"]})
        }
        None => json!({"final": store_final, "records_binding": kind.as_str(),
            "note": "order 1 on records bound by a gate verdict"}),
    };
    let lower = json!({"final": true, "lower_store_binding": "gate verdict",
        "note": "the lower store's producer was bound by a gate verdict", "producer_report_pin": "p"});
    for (lp, f) in [(Some(&lower), true), (None, false)] {
        let dc = serde_json::to_string(&step_provenance_of_inputs(BindingKind::GateVerdict, lp, f)).unwrap();
        let p = serde_json::to_string(&p_inline(BindingKind::GateVerdict, lp, f)).unwrap();
        assert_eq!(dc, p, "the closing's function and the inline object differ");
    }
}
