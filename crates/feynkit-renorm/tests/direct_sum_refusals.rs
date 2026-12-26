//! Every input here is SYNTHETIC (built in memory).

// ------------------------------------------------------------------------------------------ the engine sets

mod f3 {
    use std::collections::BTreeMap;

    use feynkit_renorm::{
        direct::{DirectCertificate, DataForm, DirectOptionLabel},
        exact::PrimeField,
        laurent_data::ParametricLaurent,
        readout::{Laurent, Readout},
    };

    const fn direct(constant: DirectCertificate) -> DataForm {
        DataForm::Direct { option: DirectOptionLabel::A, constant, space: None }
    }
    const ZCR: DataForm = direct(DirectCertificate::ZeroConvergentRoot);
    const COMPLETE: DataForm = direct(DirectCertificate::Complete);
    const NOT_REQUESTED: DataForm = direct(DirectCertificate::NotRequested);

    fn field() -> PrimeField {
        PrimeField::new(1_000_003).unwrap()
    }

    fn try_lau(form: DataForm, keys: &[((i32, i32), u64)]) -> Result<Laurent, feynkit_renorm::readout::ReadoutError> {
        let c: BTreeMap<(i32, i32), Vec<u64>> = keys.iter().map(|(k, v)| (*k, vec![*v])).collect();
        Laurent::new_stamped(2, field(), 1, c, false, form)
    }

    fn lau(form: DataForm, keys: &[((i32, i32), u64)]) -> Laurent {
        try_lau(form, keys).unwrap()
    }

    /// A convergent root carrying a constant, added to an empty complete datum (in both orders), is refused BEFORE the
    /// sum replaces its certificate. Before the fix the sum was `complete` with constant 1.
    #[test]
    fn a_convergent_root_with_a_key_is_refused_before_a_sum_in_both_orders() {
        // such an operand cannot even be built (the stamp is admitted at construction); valid operands
        // still sum in both orders. The class rule of the data (rational data: no constant channel
        // consulted)
        let none = feynkit_renorm::constants::ClassAdmission { order: 2, scheme: feynkit_renorm::constants::Scheme::Direct, ghost: feynkit_renorm::constants::Ghost::One };
        let e = try_lau(ZCR, &[((0, 0), 1)]).unwrap_err().to_string();
        assert!(e.contains("ZeroConvergentRootWithKey"), "{e}");
        let (zero, full) = (lau(ZCR, &[]), lau(COMPLETE, &[((0, 0), 3)]));
        for (a, b) in [(&zero, &full), (&full, &zero)] {
            let s = a.add(b).unwrap();
            assert_eq!(s.form(), COMPLETE);
            assert_eq!(Readout::constant().value(&s, &none).unwrap(), vec![3]);
        }
    }

    /// Parametric data: a convergent term with a key is refused when added (both orders of the terms); a complete
    /// term added to convergent data makes them complete (the joined stamp kept), and their evaluation reads the
    /// constant. Before the fix the bad term was accepted and the stamp stayed convergent.
    #[test]
    fn parametric_data_keep_the_joined_stamp_and_refuse_a_bad_term() {
        let good = || lau(COMPLETE, &[((0, 0), 5), ((0, 1), 3)]);
        let mut d = ParametricLaurent::zero_of(ZCR, 2, field(), 1);
        d.add_term(vec![], good()).unwrap();
        assert_eq!(d.form(), COMPLETE, "the joined stamp");
        let at = d.at(&[]).unwrap();
        assert_eq!(at.form(), COMPLETE);
        assert_eq!(Readout::constant().value(&at, &feynkit_renorm::constants::ClassAdmission { order: 2, scheme: feynkit_renorm::constants::Scheme::Direct, ghost: feynkit_renorm::constants::Ghost::One }).unwrap(), vec![5]);
        // the bad term cannot be built
        let e = try_lau(ZCR, &[((0, 0), 1)]).unwrap_err().to_string();
        assert!(e.contains("ZeroConvergentRootWithKey"), "{e}");
    }

    /// The checked constant accessor: an empty `not_requested` datum and tagged data are refused; an empty complete
    /// datum reads zero (the raw `coefficient(0, 0)` is refused on direct data).
    #[test]
    fn the_checked_constant_refuses_what_the_raw_coefficient_reads() {
        // The class rule of the data (rational data: no constant channel consulted)
        let none = feynkit_renorm::constants::ClassAdmission { order: 2, scheme: feynkit_renorm::constants::Scheme::Direct, ghost: feynkit_renorm::constants::Ghost::One };
        let e = lau(NOT_REQUESTED, &[]).coefficient(0, 0).unwrap_err().to_string();
        assert!(e.contains("RawReadOfDirectData"), "{e}");
        let e = lau(NOT_REQUESTED, &[]).checked_constant(&none).unwrap_err().to_string();
        assert!(e.contains("ConstantNotCertified"), "{e}");
        let e = lau(DataForm::Tagged, &[]).checked_constant(&none).unwrap_err().to_string();
        assert!(e.contains("DirectReadoutOnTaggedData"), "{e}");
        assert_eq!(lau(COMPLETE, &[]).checked_constant(&none).unwrap(), vec![0]);
        assert_eq!(lau(COMPLETE, &[((0, 0), 7)]).checked_constant(&none).unwrap(), vec![7]);
    }
}
