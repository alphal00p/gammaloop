//! the diagnostic (A and C fits with marks; proved-empty classes ghost-aware).

use std::collections::BTreeMap;

use super::{EmptyStamp, WithProvedEmpty, declared_space, read_ghost_one_space, subset_fit, subset_readouts};
use crate::direct::{DirectCertificate, DataForm, DirectOptionLabel, ExternalSpace};
use crate::direct_closing::close::tests::{Case, ctx_of, equal_value, neg, sum};
use crate::direct_closing::close::{Fits, readouts};
use crate::direct_closing::step::Carrier;
use crate::functional::LocalFunctional;
use crate::laurent_data::{LaurentSource, ParametricLaurent};
use crate::matching::MatchingError;
use crate::mu_ladder::binding::DirectRunEvidence;
use crate::orders::KeyData;

const FULL: ExternalSpace = ExternalSpace::DDimensional;
const PHYSICAL: ExternalSpace = ExternalSpace::FourDimensional;

fn direct(option: DirectOptionLabel) -> DataForm {
    DataForm::Direct { option, constant: DirectCertificate::Complete, space: Some(FULL) }
}

/// The named classes: per ghost number the classes in which `f` lives (canonical leg order).
fn classes_of(f: &LocalFunctional, ghost: i32, case: &Case) -> Vec<Vec<String>> {
    f.by_class()
        .unwrap()
        .into_keys()
        .filter(|c| crate::matching::ghost_number(&case.model, c).unwrap() == ghost)
        .collect()
}

/// the fits on NAMED classes under option A and option C are marked, keep their form, read `deltaS` and `c1[0, 0]`
/// back, and never enter the closing (its readouts refuse a subset fit); a tagged control is fitted and marked too.
#[test]
fn subset_fits_on_a_and_c_keep_the_mark_and_the_form() {
    let case = Case::new();
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let pole = sum(&[&f, &neg(m, &tm1)]);
    let loop_part = sum(&[&x, &neg(m, &t0)]);
    let ctx = ctx_of(m, 1);
    let named = [classes_of(&pole, 0, &case), classes_of(&loop_part, 1, &case)];
    assert!(!named[0].is_empty() && !named[1].is_empty(), "{named:?}");
    let reason = "the diagnostic test's named classes";
    let mut read = Vec::new();
    for option in [DirectOptionLabel::A, DirectOptionLabel::C] {
        let keys = BTreeMap::from([((0, 1), pole.clone()), ((0, 0), loop_part.clone())]);
        let data = KeyData::new_stamped(1, keys, BTreeMap::new(), false, BTreeMap::new(), direct(option)).unwrap();
        let fits = subset_fit(&ctx, &data, [&named[0], &named[1]], reason, FULL).expect("subset fits");
        assert_eq!(fits.form, direct(option));
        for g in 0..2 {
            assert!(!fits.fits[g].is_empty());
            assert!(fits.fits[g].values().all(|lm| lm.subset.as_deref().is_some_and(|s| s.contains(reason))), "{option:?} {g}");
        }
        let ro = subset_readouts(&ctx, &fits).expect("subset readouts");
        assert_eq!(ro.form, direct(option));
        assert!(ro.marks.iter().all(|mk| !mk.is_empty() && mk.iter().all(|s| s.contains(reason))), "{:?}", ro.marks);
        // the ghost-zero part of the pole data is F (its tree part [T]_(eps^-1) is ghost one): deltaS^(1) = -F
        assert!(equal_value(m, &ro.singular[&1], &neg(m, &f)), "{option:?}: deltaS = -c0[0, 1] = -F");
        let c1 = &ro.channels[1]["1"];
        assert!(equal_value(m, &c1[&(0, 0)], &loop_part), "{option:?}: c1[0, 0]");
        // a subset fit is never the content of a closing: step 7 refuses it
        let closing = Fits { g0: fits.fits[0].clone(), g1: fits.fits[1].clone(), report: serde_json::Value::Null, selections: [crate::orders::ClassSelection::Enumeration, crate::orders::ClassSelection::Enumeration] };
        let e = readouts(&ctx, &closing, direct(option)).err().expect("refused");
        assert_eq!(e.name(), "Layer", "{e}");
        read.push((ro.singular[&1].clone(), c1[&(0, 0)].clone()));
    }
    assert!(equal_value(m, &read[0].0, &read[1].0) && equal_value(m, &read[0].1, &read[1].1), "A and C read alike");
    // the tagged control: fitted as the tagged step fits it, marked, its deltaS read by the tagged readout
    let data = KeyData::new(1, BTreeMap::from([((0, 1), pole.clone())]), BTreeMap::new(), false, BTreeMap::new()).unwrap();
    let fits = subset_fit(&ctx, &data, [&named[0], &named[1]], reason, FULL).expect("tagged subset fits");
    assert_eq!(fits.form, DataForm::Tagged);
    let ro = subset_readouts(&ctx, &fits).expect("tagged readouts");
    assert!(!ro.marks[0].is_empty());
    assert!(equal_value(m, &ro.singular[&1], &neg(m, &f)), "tagged deltaS = -F");
    // a missing pole key of direct data is refused by name, never read as zero
    let data = KeyData::new_stamped(
        1,
        BTreeMap::from([((0, 0), loop_part.clone())]),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
        direct(DirectOptionLabel::A),
    )
    .unwrap();
    let mut fits = subset_fit(&ctx, &data, [&named[0], &named[1]], reason, FULL).unwrap();
    fits.fits[0].remove(&(0, 1));
    assert_eq!(subset_readouts(&ctx, &fits).unwrap_err().name(), "MissingPoleFit");
}

/// The PUBLIC `subset_readouts` (production: `feynkit-direct-qual`, `direct_qual/run.rs`) refuses a named constant in a
/// pole key of direct data `NamedConstantInPole`, by name. From order 3 the glue admits zeta3 and the readout names it;
/// below order 3 the glue refuses the channel itself (`Layer`). The fits: an order-1 subset fit of the chiral-QED
/// pieces (order-1 data), its pole fit read at order 3's pole keys (0, 1), (0, 2), (0, 3), each with its own key's
/// readout; the readout is the subject, not the fit. The same fits without the named channel are read (the control).
#[test]
fn subset_readouts_refuse_a_named_constant_in_a_pole_key_by_name() {
    let case = Case::new();
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let pole = sum(&[&f, &neg(m, &tm1)]);
    let loop_part = sum(&[&x, &neg(m, &t0)]);
    let named = [classes_of(&pole, 0, &case), classes_of(&loop_part, 1, &case)];
    let reason = "the diagnostic test's named classes";
    let form = direct(DirectOptionLabel::A);
    let keys = BTreeMap::from([((0, 1), pole.clone()), ((0, 0), loop_part.clone())]);
    let data = KeyData::new_stamped(1, keys, BTreeMap::new(), false, BTreeMap::new(), form).unwrap();
    let fitted = subset_fit(&ctx_of(m, 1), &data, [&named[0], &named[1]], reason, FULL).expect("subset fits");
    let plant = |fits: &mut super::SubsetFits, k: (u32, u32)| {
        let lm = fits.fits[0].get_mut(&k).expect("a fitted pole key");
        let rational = lm.channels["1"].clone();
        lm.channels.insert("zeta3".to_owned(), rational);
    };
    // order 3: the pole fit read at each pole key
    let ctx = ctx_of(m, 3);
    let mut fits = fitted.clone();
    for k in [2, 3] {
        let mut lm = fits.fits[0][&(0, 1)].clone();
        lm.readouts = vec![crate::readout::Readout::of_key(form, 0, k).unwrap()];
        fits.fits[0].insert((0, k as u32), lm);
    }
    let ro = subset_readouts(&ctx, &fits).expect("no named constant: read");
    assert_eq!(ro.singular.keys().copied().collect::<Vec<_>>(), [1, 2, 3]);
    let mut planted = fits.clone();
    plant(&mut planted, (0, 2));
    let e = subset_readouts(&ctx, &planted).unwrap_err();
    assert_eq!(e.name(), "NamedConstantInPole", "{e}");
    assert!(e.detail().contains("zeta3"), "{e}");
    // order 1: the glue refuses the same plant first, naming the channel
    let mut planted = fitted.clone();
    plant(&mut planted, (0, 1));
    let e = subset_readouts(&ctx_of(m, 1), &planted).unwrap_err();
    assert_eq!(e.name(), "Layer", "{e}");
    assert!(e.to_string().contains("\"zeta3\" is not admitted at order 1"), "{e}");
}

/// An inner source with records of one form (no data are read here).
struct Records(Vec<Vec<String>>, DataForm);

impl LaurentSource for Records {
    fn classes(&self) -> Vec<Vec<String>> {
        self.0.clone()
    }

    fn laurent(
        &self,
        class: &[String],
        _fp: &crate::fingerprint::Fingerprinter,
        _names: &[String],
        _samples: &crate::fingerprint::Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        Err(MatchingError::Layer(format!("no data for {class:?} in the test source")))
    }

    fn has_key_text(&self) -> bool {
        true
    }

    fn form(&self) -> Result<DataForm, MatchingError> {
        Ok(self.1)
    }
}

/// Contract step 3: a proved-empty class is stamped by its ghost number. Ghost zero is `not_requested` in the full
/// space; ghost one is `complete` in the DECLARED space. This is also the case of a full ghost zero with every ghost-one
/// class proved empty under a physical-only declaration. A tagged run gets tagged zero data, and records of another
/// form or option are refused.
#[test]
fn proved_empty_classes_are_stamped_by_ghost_number_and_the_declaration() {
    let case = Case::new();
    let m = &case.model;
    let ctx = ctx_of(m, 1);
    let every = [crate::orders::fit_classes(&ctx, 0).unwrap(), crate::orders::fit_classes(&ctx, 1).unwrap()];
    let (zero, one) = (every[0][0].clone(), every[1].clone());
    let records = Records(every[0].clone(), DataForm::Direct {
        option: DirectOptionLabel::C,
        constant: DirectCertificate::NotRequested,
        space: Some(FULL),
    });
    let stamp = EmptyStamp::Direct { option: DirectOptionLabel::C, ghost_one: PHYSICAL };
    let w = WithProvedEmpty::new(m, &records, &one, 1, stamp).expect("every ghost-one class proved empty");
    for c in &one {
        assert_eq!(
            w.empty_form(c),
            Some(DataForm::Direct { option: DirectOptionLabel::C, constant: DirectCertificate::Complete, space: Some(PHYSICAL) }),
            "{c:?}"
        );
    }
    assert_eq!(w.classes().len(), every[0].len() + one.len());
    assert_eq!(w.empty_form(&zero), None, "a record class is the inner source's");
    let no_records = Records(Vec::new(), DataForm::Tagged);
    let w = WithProvedEmpty::new(m, &no_records, &[zero.clone()], 1, stamp).unwrap();
    assert_eq!(
        w.empty_form(&zero),
        Some(DataForm::Direct { option: DirectOptionLabel::C, constant: DirectCertificate::NotRequested, space: Some(FULL) }),
        "ghost zero: not_requested, full (R's remap stamped it complete)"
    );
    let w = WithProvedEmpty::new(m, &no_records, &[zero.clone()], 1, EmptyStamp::Tagged).unwrap();
    assert_eq!(w.empty_form(&zero), Some(DataForm::Tagged));
    // records of another option, or tagged records under a direct stamp: refused
    let other = EmptyStamp::Direct { option: DirectOptionLabel::A, ghost_one: FULL };
    assert_eq!(WithProvedEmpty::new(m, &records, &one, 1, other).err().expect("refused").name(), "MixedForms");
    let tagged = Records(every[0].clone(), DataForm::Tagged);
    assert_eq!(WithProvedEmpty::new(m, &tagged, &one, 1, stamp).err().expect("refused").name(), "MixedForms");
    assert_eq!(WithProvedEmpty::new(m, &records, &one, 1, EmptyStamp::Tagged).err().expect("refused").name(), "MixedForms");
}

fn evidence(space: Option<&str>) -> DirectRunEvidence {
    DirectRunEvidence { ghost_one_external_space: space.map(str::to_owned), ..DirectRunEvidence::default() }
}

/// The declared ghost-one space: present, readable, equal to the records', physical-only only through an attested
/// carrier; every ghost-one record states one.
#[test]
fn the_declared_ghost_one_space_is_verified() {
    let full = evidence(Some("d_dimensional"));
    assert_eq!(declared_space(&full, None, Carrier::Reader).unwrap(), FULL);
    assert_eq!(declared_space(&full, Some(FULL), Carrier::Reader).unwrap(), FULL);
    assert_eq!(declared_space(&full, Some(PHYSICAL), Carrier::Reader).unwrap_err().name(), "MixedExternalSpace");
    assert_eq!(declared_space(&evidence(None), None, Carrier::Reader).unwrap_err().name(), "RunEvidenceMissing");
    assert_eq!(declared_space(&evidence(Some("three")), None, Carrier::Reader).unwrap_err().name(), "RunEvidenceMissing");
    let physical = evidence(Some("four_dimensional"));
    // the lift: a physical-only declaration through the reader is read like the fixture's, and against full records
    // it is still MixedExternalSpace
    assert_eq!(declared_space(&physical, None, Carrier::Reader).unwrap(), PHYSICAL);
    assert_eq!(declared_space(&physical, Some(PHYSICAL), Carrier::Reader).unwrap(), PHYSICAL);
    assert_eq!(declared_space(&physical, Some(FULL), Carrier::Reader).unwrap_err().name(), "MixedExternalSpace");
    assert_eq!(declared_space(&physical, None, Carrier::Fixture).unwrap(), PHYSICAL);
    let c = |s: &str| vec![s.to_owned()];
    assert_eq!(read_ghost_one_space(&full, &[(c("a"), Some(FULL)), (c("b"), Some(FULL))]).unwrap(), FULL);
    assert_eq!(read_ghost_one_space(&full, &[]).unwrap(), FULL);
    assert_eq!(
        read_ghost_one_space(&full, &[(c("a"), Some(FULL)), (c("b"), Some(PHYSICAL))]).unwrap_err().name(),
        "MixedExternalSpace"
    );
    assert_eq!(read_ghost_one_space(&full, &[(c("a"), None)]).unwrap_err().name(), "ExternalSpaceUnattested");
}
