//! The external space of direct data : `direct::ExternalSpace` is a field of `DataForm::Direct`,
//! compared by `join` within a sum and by `same_sector` between the records of one ghost number, never by `same_run`;
//! the reader states the space its object states (lifted on `direct-ext4-carrier`).

use feynkit_renorm::direct::{
    DirectCertificate, D_DIMENSIONAL, DataForm, DirectOptionLabel, EXTERNAL_SPACE_FIELD, ExternalSpace, FOUR_DIMENSIONAL, join,
    same_form, same_run, same_sector, stamp_of,
};
use serde_json::json;

const FULL: Option<ExternalSpace> = Some(ExternalSpace::DDimensional);
const PHYSICAL: Option<ExternalSpace> = Some(ExternalSpace::FourDimensional);

fn direct(constant: DirectCertificate, space: Option<ExternalSpace>) -> DataForm {
    DataForm::Direct {
        option: DirectOptionLabel::A,
        constant,
        space,
    }
}

#[test]
fn the_space_is_read_by_its_two_names_and_anything_else_is_refused_by_name() {
    for s in [ExternalSpace::DDimensional, ExternalSpace::FourDimensional] {
        assert_eq!(ExternalSpace::from_json(&json!(s.as_str())).unwrap(), s);
    }
    assert_eq!(ExternalSpace::DDimensional.as_str(), D_DIMENSIONAL);
    assert_eq!(ExternalSpace::FourDimensional.as_str(), FOUR_DIMENSIONAL);
    assert!(ExternalSpace::FourDimensional.is_physical_only());
    assert!(!ExternalSpace::DDimensional.is_physical_only());
    for bad in [json!("FourDimensional"), json!("d"), json!(null), json!(4)] {
        let e = ExternalSpace::from_json(&bad).unwrap_err();
        assert_eq!(e.name(), "UnknownExternalSpace", "{bad}");
        assert!(e.to_string().starts_with("UnknownExternalSpace: external_space"), "{e}");
    }
    assert_eq!(ExternalSpace::describe(None), "unattested");
    assert_eq!(EXTERNAL_SPACE_FIELD, "external_space");
}

#[test]
fn the_reader_states_the_space_its_object_states_and_the_written_stamp_and_text_are_unchanged() {
    // stamp_of is the reader's (lifted on `direct-ext4-carrier`): the space the object states, `None` when it
    // states none (unattested); a spelling other than the two names is refused by name
    let rec = json!({"direct_option": "A", "constant": "complete", "external_space": "four_dimensional"});
    let form = stamp_of(|f| rec.get(f).cloned()).unwrap();
    assert_eq!(form, direct(DirectCertificate::Complete, PHYSICAL));
    assert_eq!(form.space(), PHYSICAL);
    let none = json!({"direct_option": "A", "constant": "complete"});
    let bare = stamp_of(|f| none.get(f).cloned()).unwrap();
    assert_eq!(bare, direct(DirectCertificate::Complete, None));
    assert_eq!(bare.space(), None);
    let bad = json!({"direct_option": "A", "constant": "complete", "external_space": "d"});
    assert_eq!(stamp_of(|f| bad.get(f).cloned()).unwrap_err().name(), "UnknownExternalSpace");
    // the describe text without a space is the text of before; with one, it names it
    assert_eq!(
        bare.describe(),
        "bmhv_direct/1 (direct_option A, constant complete)"
    );
    assert_eq!(
        form.describe(),
        "bmhv_direct/1 (direct_option A, constant complete, external_space four_dimensional)"
    );
    assert_eq!(bare.with_space(PHYSICAL), form);
    // the written stamp never carries the space (records and headers keep their bytes)
    assert_eq!(bare.with_space(FULL).fields(), bare.fields());
    assert_eq!(form.fields(), bare.fields());
    // tagged data have no space and take none
    assert_eq!(DataForm::Tagged.with_space(FULL), DataForm::Tagged);
    assert_eq!(DataForm::Tagged.space(), None);
}

#[test]
fn a_sum_keeps_one_space_and_two_spaces_in_one_sum_are_refused_by_name() {
    let s = join(direct(DirectCertificate::Complete, PHYSICAL), direct(DirectCertificate::ZeroConvergentRoot, PHYSICAL)).unwrap();
    assert_eq!(s, direct(DirectCertificate::Complete, PHYSICAL));
    for (a, b) in [(FULL, PHYSICAL), (None, PHYSICAL), (FULL, None)] {
        let e = join(direct(DirectCertificate::Complete, a), direct(DirectCertificate::Complete, b)).unwrap_err();
        assert_eq!(e.name(), "MixedExternalSpace", "{a:?} {b:?}");
        assert!(e.to_string().contains(ExternalSpace::describe(a)), "{e}");
        let e = same_form([direct(DirectCertificate::Complete, a), direct(DirectCertificate::Complete, b)]).unwrap_err();
        assert_eq!(e.name(), "MixedExternalSpace");
    }
    // no space on either side: the sum of before
    assert_eq!(
        join(direct(DirectCertificate::NotRequested, None), direct(DirectCertificate::NotRequested, None)).unwrap(),
        direct(DirectCertificate::NotRequested, None)
    );
}

#[test]
fn the_space_is_compared_within_one_ghost_number_never_across_the_run() {
    // ghost zero full beside ghost one physical-only is ONE run
    let ghost0 = direct(DirectCertificate::NotRequested, FULL);
    let ghost1 = direct(DirectCertificate::Complete, PHYSICAL);
    same_run(ghost0, ghost1).unwrap();
    // within one ghost number the space is one
    same_sector(ghost1, direct(DirectCertificate::ZeroConvergentRoot, PHYSICAL)).unwrap();
    let e = same_sector(ghost1, direct(DirectCertificate::Complete, FULL)).unwrap_err();
    assert_eq!(e.name(), "MixedExternalSpace");
    let e = same_sector(ghost1, direct(DirectCertificate::Complete, None)).unwrap_err();
    assert_eq!(e.name(), "MixedExternalSpace");
    assert!(e.to_string().contains("unattested"), "{e}");
    // same_sector is same_run first: the options and the forms keep their own names
    let c = DataForm::Direct {
        option: DirectOptionLabel::C,
        constant: DirectCertificate::Complete,
        space: PHYSICAL,
    };
    assert_eq!(same_sector(ghost1, c).unwrap_err().name(), "DirectOptionMix");
    assert_eq!(same_sector(ghost1, DataForm::Tagged).unwrap_err().name(), "MixedKeyForms");
}
