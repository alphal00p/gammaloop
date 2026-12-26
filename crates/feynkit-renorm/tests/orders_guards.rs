//! The guards of the order-l fits on their missing or wrong inputs, each with a
//! test that fails when the guard is weakened: a declaration below another in
//! `h` alone, a provider declaration without its attribution, a caller below the
//! provider, a declaration over data that carry a bound of their own, a blank
//! skip reason, a channel named by a prefix, the bound of the lower-loop data
//! and of the quadratic pieces, and the second sample set of the pole identity.

mod orders_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    brst::Brst,
    fingerprint::{Fingerprinter, Samples},
    functional::{LocalFunctional, heads},
    matching::{ClassData, Element, FunctionalData, MatchingError, OrderContext},
    orders::{
        DataBound, Declaration, DeclaredData, FitOptions, KeyData, OrderError, TermBound, Verify,
        known_channel, match_local, resolve_bound,
    },
    params::{GaussianRational, ParameterSpace, ParametricMatrix},
    readout::Readout,
};
use orders_support::*;
use symbolica::atom::{Atom, AtomCore};

fn coupling(ctx: &OrderContext, f: &LocalFunctional) -> Atom {
    let e = ctx.support(f).unwrap()[0].clone();
    ctx.space
        .expression(&[(e, GaussianRational::real(rational("1")))].into())
}

fn x4(model: &feynkit_renorm::spec::Model) -> Vec<Element> {
    let c = vec!["X".to_owned(); 4];
    pinned_g0(model)
        .into_iter()
        .filter(|e| e.classes == vec![c.clone()])
        .collect()
}

/// Numbers with a declaration of their provider (wrapping functional data, so
/// that the values are those of the functionals).
struct Provider<'a>(&'a KeyData, Declaration);

impl ClassData for Provider<'_> {
    fn has_key_text(&self) -> bool {
        false
    }

    fn order(&self) -> Option<u32> {
        self.0.order()
    }
    fn parametric(
        &self,
        r: &Readout,
        c: &[String],
        fp: &Fingerprinter,
        s: &ParameterSpace,
        sa: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        self.0.parametric(r, c, fp, s, sa)
    }
    fn values(
        &self,
        r: &Readout,
        c: &[String],
        fp: &Fingerprinter,
        sa: &Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        self.0.values(r, c, fp, sa)
    }
    fn term_bound(&self, _c: &[Vec<String>]) -> Result<Option<DataBound>, MatchingError> {
        Ok(Some(DataBound::Declared(self.1.clone())))
    }
}

fn tb(h: usize, t: usize) -> TermBound {
    TermBound { h, t, hatted: true }
}

fn decl(h: usize, t: usize, by: &str, from: &str) -> Declaration {
    Declaration {
        bound: tb(h, t),
        by: by.into(),
        from: from.into(),
    }
}

/// The element `b1` of `X X X X` at order 2, the data `3 c b1` and the planted
/// `c (d - 6)(d - 8)(d - 10) b1`.
struct Setup {
    model: feynkit_renorm::spec::Model,
}

impl Setup {
    fn new() -> Self {
        Setup {
            model: chiral_qed(),
        }
    }
    fn pieces(&self, ctx: &OrderContext) -> (Vec<Element>, LocalFunctional, LocalFunctional) {
        let els = x4(&self.model);
        let b1 = els.iter().find(|e| e.name == "X_X_X_X_b1").unwrap().clone();
        let c = coupling(ctx, &b1.functional);
        let d = Atom::var(heads().d);
        let base = scale(&self.model, &b1.functional, &(c.clone() * Atom::num(3)));
        let mut fac = c;
        for z in [6, 8, 10] {
            fac *= d.clone() - Atom::num(z);
        }
        let hidden = scale(&self.model, &b1.functional, &fac.expand());
        (els, base, hidden)
    }
}

/// A declaration is below another when it is below in `h` OR in `t`; a
/// provider's declaration must say who made it and from what; a caller's
/// declaration below the provider's is refused.
#[test]
fn declarations_are_compared_in_h_and_t_and_need_their_attribution() {
    let s = Setup::new();
    let ctx = context(&s.model, 2);
    let (_, base, _) = s.pieces(&ctx);
    let data = KeyData::new(
        2,
        [((0, 1), amplitude(&s.model, &base, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let cls = vec![vec!["X".to_owned(); 4]];
    let p = Provider(
        &data,
        decl(3, 1, "provider", "the gamma matrices of the graphs"),
    );
    let ok = resolve_bound(&p, None, &cls, &FitOptions::default(), "test").unwrap();
    assert_eq!(ok.data.as_single(), Some(tb(3, 1)));
    // a caller below the provider in h alone, in t alone, in both: refused
    for (h, t) in [(2, 1), (3, 0), (0, 0)] {
        let r = resolve_bound(
            &p,
            None,
            &cls,
            &FitOptions::declared(tb(h, t), "caller", "its graphs"),
            "test",
        );
        assert!(
            matches!(&r, Err(OrderError::Bound { why, .. }) if why.contains("below the provider's")),
            "({h}, {t}): {r:?}"
        );
    }
    // a caller at or above: accepted, the larger used
    let r = resolve_bound(
        &p,
        None,
        &cls,
        &FitOptions::declared(tb(4, 1), "caller", "its graphs"),
        "test",
    )
    .unwrap();
    assert_eq!(r.data.as_single(), Some(tb(4, 1)));
    // a provider without its attribution
    for (by, from) in [("", "x"), ("x", ""), ("  ", "x"), ("x", "\t\n")] {
        let p = Provider(&data, decl(3, 1, by, from));
        let r = resolve_bound(&p, None, &cls, &FitOptions::default(), "test");
        assert!(
            matches!(&r, Err(OrderError::Bound { why, .. }) if why.contains("provider's declaration does not say")),
            "{by:?} {from:?}: {r:?}"
        );
    }
}

/// A declaration over data that carry a bound of their own (functionals, or a
/// provider's declaration) never lowers it: the planted `(d-6)(d-8)(d-10)`
/// term declared `(0, 0)` is refused, not dropped.
#[test]
fn a_declaration_never_lowers_the_bound_of_the_data_it_wraps() {
    let s = Setup::new();
    let ctx = context(&s.model, 2);
    let (els, base, hidden) = s.pieces(&ctx);
    let total = sum(&[&base, &hidden]);
    let data = KeyData::new(
        2,
        [((0, 1), amplitude(&s.model, &total, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let cls = vec![vec!["X".to_owned(); 4]];
    let own = match data.term_bound(&cls).unwrap() {
        Some(DataBound::Derived(b)) => b,
        other => panic!("{other:?}"),
    };
    assert!(own.t > 0, "{own:?}");
    let dd = DeclaredData {
        data: &data,
        declaration: decl(0, 0, "provider", "graphs"),
    };
    let r = match_local(
        &ctx,
        &dd,
        &[Readout::kf(0, 1).unwrap()],
        &els,
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        &FitOptions::default(),
    );
    assert!(
        matches!(&r, Err(OrderError::Matching(MatchingError::Layer(m))) if m.contains("below the bound derived")),
        "{:?}",
        r.as_ref().err()
    );
    // a declaration over a provider's declaration: the same rule
    let p = Provider(&data, decl(2, 0, "provider", "graphs"));
    let dd = DeclaredData {
        data: &p,
        declaration: decl(1, 0, "wrapper", "graphs"),
    };
    let err = dd.term_bound(&cls).unwrap_err();
    assert!(err.to_string().contains("declared by the wrapped"), "{err}");
    // at or above the data's own bound: the declaration is kept
    let dd = DeclaredData {
        data: &data,
        declaration: decl(own.h, own.t, "provider", "graphs"),
    };
    assert!(matches!(
        dd.term_bound(&cls).unwrap(),
        Some(DataBound::Declared(d)) if d.bound.h == own.h && d.bound.t == own.t
    ));
}

/// The derived bound of the data counts every group the data are read from:
/// the lower-loop groups of `KeyData`, the quadratic pieces `S_j` of
/// `FunctionalData`.
#[test]
fn the_derived_bound_counts_the_lower_loop_data_and_the_quadratic_pieces() {
    let s = Setup::new();
    let ctx = context(&s.model, 2);
    let (_, base, hidden) = s.pieces(&ctx);
    let cls = vec![vec!["X".to_owned(); 4]];
    let bound = |d: &dyn ClassData| match d.term_bound(&cls).unwrap() {
        Some(DataBound::Derived(b)) => b,
        other => panic!("{other:?}"),
    };
    let plain = KeyData::new(
        2,
        [((0, 1), amplitude(&s.model, &base, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let lower = KeyData::new(
        2,
        [((0, 1), amplitude(&s.model, &base, 2))].into(),
        BTreeMap::new(),
        false,
        [(1u32, [((0, 1), amplitude(&s.model, &hidden, 1))].into())].into(),
    )
    .unwrap();
    let (b0, b1) = (bound(&plain), bound(&lower));
    assert!(b1.t > b0.t, "the planted lower-loop term: {b0:?} vs {b1:?}");
    let brst = Brst::new(&s.model);
    let without = FunctionalData::new(
        &brst,
        2,
        [(1, base.clone())].into(),
        None,
        BTreeMap::new(),
        BTreeMap::new(),
    )
    .unwrap();
    let with = FunctionalData::new(
        &brst,
        2,
        [(1, base.clone())].into(),
        None,
        BTreeMap::new(),
        [(1, hidden.clone())].into(),
    )
    .unwrap();
    let (f0, f1) = (bound(&without), bound(&with));
    assert!(f1.t > f0.t, "the planted quadratic piece: {f0:?} vs {f1:?}");
}

/// A verification is switched off only with a reason that is not blank; a
/// channel is admitted by its exact name, never by a prefix.
#[test]
fn skip_reasons_and_channel_names_are_read_exactly() {
    let s = Setup::new();
    let ctx = context(&s.model, 2);
    let (els, base, _) = s.pieces(&ctx);
    let data = KeyData::new(
        2,
        [((0, 1), amplitude(&s.model, &base, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let cls = vec![vec!["X".to_owned(); 4]];
    for reason in ["", " ", "\n\t"] {
        let o = FitOptions {
            verify: Verify::Skip(reason.into()),
            ..FitOptions::default()
        };
        let r = match_local(
            &ctx,
            &data,
            &[Readout::kf(0, 1).unwrap()],
            &els,
            &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
            &o,
        );
        assert!(
            matches!(&r, Err(OrderError::Invalid(m)) if m.contains("needs its reason")),
            "{reason:?}: {:?}",
            r.as_ref().err()
        );
    }
    assert!(known_channel(3, "zeta3").is_ok());
    assert!(known_channel(3, "1").is_ok());
    for ch in ["", "zeta", "z", "zeta3 ", "ZETA3", "zeta_3"] {
        assert!(known_channel(3, ch).is_err(), "{ch:?}");
    }
    assert!(known_channel(2, "zeta3").is_err());
}

/// Numbers without any bound of their own (wrapping functional data, so that
/// the values are those of the functionals).
struct Bare<'a>(&'a KeyData);

impl ClassData for Bare<'_> {
    fn has_key_text(&self) -> bool {
        false
    }

    fn order(&self) -> Option<u32> {
        self.0.order()
    }
    fn parametric(
        &self,
        r: &Readout,
        c: &[String],
        fp: &Fingerprinter,
        s: &ParameterSpace,
        sa: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        self.0.parametric(r, c, fp, s, sa)
    }
    fn values(
        &self,
        r: &Readout,
        c: &[String],
        fp: &Fingerprinter,
        sa: &Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        self.0.values(r, c, fp, sa)
    }
}

/// Numbers whose key text their run produced (a forest run), without a bound.
struct ForestNumbers<'a>(&'a KeyData);

impl ClassData for ForestNumbers<'_> {
    fn order(&self) -> Option<u32> {
        self.0.order()
    }
    fn parametric(
        &self,
        r: &Readout,
        c: &[String],
        fp: &Fingerprinter,
        s: &ParameterSpace,
        sa: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        self.0.parametric(r, c, fp, s, sa)
    }
    fn values(
        &self,
        r: &Readout,
        c: &[String],
        fp: &Fingerprinter,
        sa: &Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        self.0.values(r, c, fp, sa)
    }
    fn has_key_text(&self) -> bool {
        true
    }
}

/// N2 and N7: data whose key text the run produced are refused by name when
/// delivered without it (bare with a caller's declaration, or under a
/// provider's declaration); delivered with it they are accepted and every
/// per-key fit record names the rule that decided ("dimensions; exact not run:
/// keys"); data without key text carry no such record.
#[test]
fn key_text_data_are_refused_without_their_text_and_recorded_as_decided_by_dimensions() {
    use feynkit_renorm::orders::{
        ClassKeyBound, DimensionSet, KEYS_BY_DIMENSIONS, KeyTextBound, KeyTextData, MAX_DIMENSION,
    };
    let s = Setup::new();
    let ctx = context(&s.model, 2);
    let (_, base, _) = s.pieces(&ctx);
    let data = KeyData::new(
        2,
        [((0, 1), amplitude(&s.model, &base, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let forest = ForestNumbers(&data);
    let xxxx = vec!["X".to_owned(); 4];
    let cls = vec![xxxx.clone()];
    let high = decl(9, 9, "caller", "its graphs");
    for (what, r) in [
        (
            "bare, declared by the caller",
            resolve_bound(
                &forest,
                Some(&s.model),
                &cls,
                &FitOptions {
                    declared: Some(high.clone()),
                    ..FitOptions::default()
                },
                "test",
            ),
        ),
        (
            "under a provider's declaration",
            resolve_bound(
                &DeclaredData {
                    data: &forest,
                    declaration: high.clone(),
                },
                Some(&s.model),
                &cls,
                &FitOptions::default(),
                "test",
            ),
        ),
    ] {
        assert!(
            matches!(&r, Err(OrderError::Bound { why, .. }) if why.contains("delivered without it")),
            "{what}: {r:?}"
        );
    }
    // the fit's own path refuses them before any sample
    let r = match_local(
        &ctx,
        &forest,
        &[Readout::kf(0, 1).unwrap()],
        &x4(&s.model),
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        &FitOptions::declared(tb(9, 9), "caller", "its graphs"),
    );
    // the refusal names the caller's declaration the data came with
    assert!(
        matches!(&r, Err(OrderError::Bound { why, .. }) if why.contains("delivered without it") && why.contains("a declaration by caller")),
        "{r:?}"
    );
    // with the key text: accepted, the decision recorded
    let k = KeyTextData {
        data: &forest,
        bound: KeyTextBound {
            classes: [(xxxx.clone(), ClassKeyBound::single(tb(2, 1), 1, None))].into(),
            by: "the test's key text".into(),
        },
    };
    let rec = resolve_bound(&k, Some(&s.model), &cls, &FitOptions::default(), "test").unwrap();
    assert_eq!(rec.decision(), Some(KEYS_BY_DIMENSIONS));
    assert_eq!(KEYS_BY_DIMENSIONS, "dimensions; exact not run: keys");
    let mut dims = DimensionSet::derive(&[6, 8], rec.data.clone(), MAX_DIMENSION, "test").unwrap();
    dims.data_bound = Some(rec);
    let d = dims.record("per-key fit");
    assert_eq!(d.decision.as_deref(), Some(KEYS_BY_DIMENSIONS));
    let j = serde_json::to_string(&d.to_json().to_serde()).unwrap();
    assert!(j.contains("dimensions; exact not run: keys"), "{j}");
    // data without key text: no such record
    let p = Provider(&data, decl(9, 9, "provider", "its graphs"));
    let rec = resolve_bound(&p, Some(&s.model), &cls, &FitOptions::default(), "test").unwrap();
    assert_eq!(rec.decision(), None);
}

/// Numbers delivered with their key text: the bound of the fit is the
/// text's, recorded with its source "key text", and the legs-and-degree bound
/// of rule 1 (iii) does not apply to them (it does to bare numbers: a
/// declaration below it is refused, and `X X`'s needs `D = 12`); a class whose
/// key-text bound the dimensions up to the fingerprinter's limit do not decide
/// is refused by name (with its worst key), a class without a recorded bound is
/// refused, never zero; a key-text bound over data that carry one of their own
/// is refused; a caller's declaration below the key-text bound is refused.
#[test]
fn a_key_text_bound_is_recorded_with_its_source_and_refuses_what_it_does_not_decide() {
    use feynkit_renorm::orders::{
        BoundSource, ClassKeyBound, DimensionSet, KeyTextBound, KeyTextData, MAX_DIMENSION,
        number_bound,
    };
    let s = Setup::new();
    let ctx = context(&s.model, 2);
    let (_, base, _) = s.pieces(&ctx);
    let data = KeyData::new(
        2,
        [((0, 1), amplitude(&s.model, &base, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let bare = Bare(&data);
    let xxxx = vec!["X".to_owned(); 4];
    let cls = vec![xxxx.clone()];
    let kt = |class: &[String], h: usize, t: usize| KeyTextBound {
        classes: [(
            class.to_vec(),
            ClassKeyBound::single(tb(h, t), 3, Some("record 0, key (0, 1)".into())),
        )]
        .into(),
        by: "the test's key text".into(),
    };
    // the legs-and-degree bound of X X X X is above the key text's (2, 1)
    let legs = number_bound(&s.model, &xxxx).unwrap();
    assert!(legs.h > 2, "{legs:?}");
    // bare numbers declared (2, 1) with the model: refused by rule 1 (iii)
    let p = Provider(&data, decl(2, 1, "provider", "its graphs"));
    let r = resolve_bound(&p, Some(&s.model), &cls, &FitOptions::default(), "test");
    assert!(
        matches!(&r, Err(OrderError::Bound { why, .. }) if why.contains("legs and superficial degree")),
        "{r:?}"
    );
    // the same (2, 1) from the key text: accepted, recorded with its source
    let k = KeyTextData {
        data: &bare,
        bound: kt(&xxxx, 2, 1),
    };
    let r = resolve_bound(&k, Some(&s.model), &cls, &FitOptions::default(), "test").unwrap();
    assert_eq!(r.data.as_single(), Some(tb(2, 1)));
    assert_eq!(r.source(), BoundSource::KeyText);
    assert_eq!(r.key_text.as_ref().map(|k| k.classes.len()), Some(1));
    assert!(r.derived.is_none() && r.declared.is_none(), "{r:?}");
    assert!(
        r.origin().starts_with("computed by the test's key text")
            && r.origin().ends_with("source: key text"),
        "{}",
        r.origin()
    );
    // a caller below the key text in t alone: refused
    let r = resolve_bound(
        &k,
        Some(&s.model),
        &cls,
        &FitOptions::declared(tb(2, 0), "caller", "its graphs"),
        "test",
    );
    assert!(
        matches!(&r, Err(OrderError::Bound { why, .. }) if why.contains("computed from the data's key text")),
        "{r:?}"
    );
    // (8, 1) is not decided by D <= 14 (rule 1 needs D = 16): refused naming the class, its worst
    // key and the dimension it would need
    let k41 = KeyTextData {
        data: &bare,
        bound: kt(&xxxx, 8, 1),
    };
    let r = resolve_bound(&k41, Some(&s.model), &cls, &FitOptions::default(), "test");
    assert!(
        matches!(&r, Err(OrderError::Bound { why, .. })
            if why.contains("not decided") && why.contains("X X X X (h = 8, t = 1, record 0, key (0, 1); rule 1 needs D up to 16)")),
        "{r:?}"
    );
    // the fit's own path: the same refusal, before any sample
    let els = x4(&s.model);
    let r = match_local(
        &ctx,
        &k41,
        &[Readout::kf(0, 1).unwrap()],
        &els,
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        &FitOptions::default(),
    );
    assert!(
        matches!(&r, Err(OrderError::Bound { why, .. }) if why.contains("not decided")),
        "{r:?}"
    );
    // a class without a recorded key-text bound: refused, never zero
    let other = KeyTextData {
        data: &bare,
        bound: kt(&["X".to_owned(), "X".to_owned()], 0, 0),
    };
    let r = resolve_bound(&other, Some(&s.model), &cls, &FitOptions::default(), "test");
    assert!(
        matches!(&r, Err(OrderError::Bound { why, .. }) if why.contains("no key-text bound recorded") && why.contains("X X X X")),
        "{r:?}"
    );
    // over data that carry a bound of their own: refused
    let own = KeyTextData {
        data: &data,
        bound: kt(&xxxx, 2, 1),
    };
    assert!(own.term_bound(&cls).is_err());
    // bare numbers of X X keep the generic bound (4, 1), which needs D = 12: verified in 10, 12
    let xx = number_bound(&s.model, &["X".to_owned(), "X".to_owned()]).unwrap();
    assert_eq!((xx.h, xx.t), (4, 1));
    let r = DimensionSet::derive(&[6, 8], xx, MAX_DIMENSION, "test").unwrap();
    assert_eq!(r.check, vec![10, 12]);
}

/// ("the largest" as the set of maximal bounds) the bound of keys is the SET of
/// their maximal bounds, never the componentwise maximum: keys at (1, 2) and
/// (2, 1) give {(1, 2), (2, 1)}, not (2, 2), which no key has. They are decided
/// by the dimensions that decide both ((6, 8, 10)) and refused by a set that
/// decides only one, naming that element and the key that carries it; a planted
/// key at (2, 2) is refused at D <= 10 by name; the store's rule-1 record reads
/// back the set (and a record whose dimensions do not decide an element of it
/// is refused); an old record with a single bound still reads.
#[test]
fn the_bound_of_several_keys_is_the_set_of_their_maximal_bounds() {
    use feynkit_renorm::orders::{
        BoundSet, ClassKeyBound, DimensionRecord, DimensionSet, KeyTextBound, KeyTextData,
        MAX_DIMENSION, decides,
    };
    use feynkit_renorm::store::{ClassRecord, ClassStatus};
    let tbh = |h: usize, t: usize, hatted: bool| TermBound { h, t, hatted };
    // the set: maximal elements only, each with its first carrier
    let mut set = BoundSet::default();
    assert!(set.insert(tb(1, 1), Some("k11".into())));
    assert!(set.insert(tb(1, 2), Some("k12".into())));
    assert!(set.insert(tb(2, 1), Some("k21".into())));
    assert!(!set.insert(tb(0, 2), Some("k02".into())));
    assert!(!set.insert(tb(2, 1), Some("again".into())));
    assert_eq!(set.elements(), vec![tb(1, 2), tb(2, 1)]);
    assert_eq!(set.maximal[&tb(2, 1)].as_deref(), Some("k21"));
    assert_eq!(set.describe(), "h = 1, t = 2; h = 2, t = 1");
    // a hatted element is above an unhatted one of the same (h, t), never below it
    let mut mixed = BoundSet::single(tbh(2, 1, false));
    assert!(mixed.insert(tbh(2, 1, true), None));
    assert_eq!(mixed.elements(), vec![tbh(2, 1, true)]);
    // (6, 8, 10) decides each key, not their componentwise maximum (2, 2)
    let d10 = [6, 8, 10];
    assert!(decides(&d10, tb(1, 2)) && decides(&d10, tb(2, 1)) && !decides(&d10, tb(2, 2)));
    let dims = DimensionSet::derive(&[6, 8], set.clone(), MAX_DIMENSION, "test").unwrap();
    assert_eq!(
        (dims.all(), dims.bounds.elements()),
        (vec![6, 8, 10], vec![tb(1, 2), tb(2, 1)])
    );
    // a set that decides only one element is refused naming it and its key: without hatted objects
    // (4, 6, 8) decides (2, 1) and not (1, 2)
    let (a, b) = (tbh(1, 2, false), tbh(2, 1, false));
    assert!(decides(&[4, 6, 8], b) && !decides(&[4, 6, 8], a));
    let mut un = BoundSet::default();
    un.insert(a, Some("record 1, key (1, 2)".into()));
    un.insert(b, Some("record 2, key (2, 1)".into()));
    assert!(DimensionSet::derive(&[4, 6], BoundSet::single(b), 8, "test").is_ok());
    match DimensionSet::derive(&[4, 6], un.clone(), 8, "test") {
        Err(OrderError::DimensionBound {
            h: 1,
            t: 2,
            hatted: false,
            needed: 10,
            bound: 8,
            carrier,
            ..
        }) => assert!(
            carrier.contains("carried by record 1, key (1, 2)")
                && carrier.contains("{h = 1, t = 2; h = 2, t = 1}"),
            "{carrier}"
        ),
        r => panic!("{r:?}"),
    }
    assert!(DimensionSet::derive(&[4, 6], un, 10, "test").is_ok());
    // through the key text of one class: keys at (1, 2) and (2, 1)
    let s = Setup::new();
    let ctx = context(&s.model, 2);
    let (_, base, _) = s.pieces(&ctx);
    let data = KeyData::new(
        2,
        [((0, 1), amplitude(&s.model, &base, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let bare = Bare(&data);
    let xxxx = vec!["X".to_owned(); 4];
    let cls = vec![xxxx.clone()];
    let class_of = |keys: &[(usize, usize)]| {
        let mut cb = ClassKeyBound {
            bounds: BoundSet::default(),
            keys: 0,
        };
        for (i, &(h, t)) in keys.iter().enumerate() {
            cb.bounds
                .insert(tb(h, t), Some(format!("record {i}, key ({h}, {t})")));
            cb.keys += 1;
        }
        KeyTextBound {
            classes: [(xxxx.clone(), cb)].into(),
            by: "the test's key text".into(),
        }
    };
    let k = KeyTextData {
        data: &bare,
        bound: class_of(&[(1, 2), (0, 1), (2, 1)]),
    };
    let rec = resolve_bound(&k, Some(&s.model), &cls, &FitOptions::default(), "test").unwrap();
    assert_eq!(rec.data.elements(), vec![tb(1, 2), tb(2, 1)]);
    assert!(
        rec.origin().contains("(h = 1, t = 2; h = 2, t = 1)"),
        "{}",
        rec.origin()
    );
    let mut dims = DimensionSet::derive(&[6, 8], rec.data.clone(), MAX_DIMENSION, "test").unwrap();
    assert_eq!(dims.all(), vec![6, 8, 10]);
    dims.data_bound = Some(rec);
    dims.verification = feynkit_renorm::orders::Verification::Verified(2);
    // the store record names the set and reads it back; a single bound keeps its "h", "t"
    let d = dims.record("per-key fit");
    assert_eq!(
        (d.bounds.clone(), d.decided),
        (vec![tb(1, 2), tb(2, 1)], true)
    );
    let j = d.to_json().to_serde();
    assert!(j.get("h").is_none() && j.get("t").is_none(), "{j}");
    assert_eq!(
        DimensionRecord::bounds_of(&j).unwrap().unwrap(),
        vec![tb(1, 2), tb(2, 1)]
    );
    let class = |rule1: serde_json::Value| ClassRecord {
        fit_dimensions: vec![6, 8],
        verification_dimension: Some(10),
        status: ClassStatus::Verified,
        rule1: Some(rule1),
    };
    assert_eq!(class(j.clone()).rule1_problem(), None);
    // a record whose own dimensions do not decide an element of its set: refused naming it
    let mut planted = j.clone();
    planted["bounds"]
        .as_array_mut()
        .unwrap()
        .push(serde_json::json!({"h": 2, "t": 2, "hatted": true}));
    let p = class(planted).rule1_problem().unwrap_or_default();
    assert!(
        p.contains("(h = 2, t = 2)") && p.contains("not decided"),
        "{p}"
    );
    // one element: written as before
    let one = DimensionSet::derive(&[6, 8], tb(2, 1), MAX_DIMENSION, "test")
        .unwrap()
        .record("one")
        .to_json()
        .to_serde();
    assert_eq!((one["h"].as_u64(), one["t"].as_u64()), (Some(2), Some(1)));
    // an old record (a single "h", "t", no "bounds") still reads, and stays admissible
    let mut old = j.clone();
    old.as_object_mut().unwrap().remove("bounds");
    old["h"] = 2.into();
    old["t"] = 1.into();
    assert_eq!(
        DimensionRecord::bounds_of(&old).unwrap().unwrap(),
        vec![tb(2, 1)]
    );
    assert_eq!(class(old).rule1_problem(), None);
    // a planted key at (2, 4): not decided by D <= 14 (rule 1 needs 16), refused naming the class,
    // the element and the key ((2, 2) needs D = 12 and is decided since the maximum is 14)
    let k22 = KeyTextData {
        data: &bare,
        bound: class_of(&[(1, 2), (2, 4), (2, 1)]),
    };
    let r = resolve_bound(&k22, Some(&s.model), &cls, &FitOptions::default(), "test");
    assert!(
        matches!(&r, Err(OrderError::Bound { why, .. })
            if why.contains("not decided") && why.contains("X X X X (h = 2, t = 4, record 1, key (2, 4); rule 1 needs D up to 16)")),
        "{r:?}"
    );
    let r = match_local(
        &ctx,
        &k22,
        &[Readout::kf(0, 1).unwrap()],
        &x4(&s.model),
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        &FitOptions::default(),
    );
    assert!(
        matches!(&r, Err(OrderError::Bound { why, .. }) if why.contains("record 1, key (2, 4)")),
        "{r:?}"
    );
    // and in a fit's set: (2, 2) verified in 10, 12; (2, 4) refused by name at D <= 14
    let mut s22 = set.clone();
    s22.insert(tb(2, 2), Some("class X X X X, record 1, key (2, 2)".into()));
    assert_eq!(
        DimensionSet::derive(&[6, 8], s22.clone(), MAX_DIMENSION, "test")
            .unwrap()
            .check,
        vec![10, 12]
    );
    s22.insert(tb(2, 4), Some("class X X X X, record 1, key (2, 4)".into()));
    match DimensionSet::derive(&[6, 8], s22, MAX_DIMENSION, "test") {
        Err(OrderError::DimensionBound {
            h: 2,
            t: 4,
            needed: 16,
            bound: 14,
            carrier,
            ..
        }) => assert!(carrier.contains("record 1, key (2, 4)"), "{carrier}"),
        r => panic!("{r:?}"),
    }
}

/// The class-list guard: a run reads the model's enumeration. The counts of fit
/// classes (ghost 0 + ghost 1) are 85 + 171 = 256 for the one-family model
/// (THREE_FAMILY_COUNTS for three families, measured); a class list handed to a
/// run entry point that differs from the enumeration is refused naming the
/// missing and the extra classes (the same set in another order is the
/// enumeration); an inner fit takes an explicit selection, a subset needs its
/// reason and its result says so; and such a result never closes an order
/// (`form_order` refuses it by name).
#[test]
fn a_run_reads_the_enumeration_and_a_named_subset_never_closes_an_order() {
    feynkit_renorm::certificate::bd_prunes_not_carried("tests/orders_guards.rs:a_run_reads_the_enumeration_and_a_named_subset_never_closes_an_order", || {
        a_run_reads_the_enumeration_and_a_named_subset_never_closes_an_order_body();
        Ok::<(), std::convert::Infallible>(())
    })
    .unwrap();
}

/// The body of `a_run_reads_the_enumeration_and_a_named_subset_never_closes_an_order`, inside its not-carried scope
/// (a non-closing entry).
fn a_run_reads_the_enumeration_and_a_named_subset_never_closes_an_order_body() {
    use feynkit_renorm::{
        orders::{ClassSelection, fit_classes, run_classes},
        spec::Model,
        store::OrderStore,
        tree_side::form_order,
    };
    let sm1 = Model::builtin("sm_one_family").unwrap();
    let c1 = context(&sm1, 2);
    let (g0, g1) = (fit_classes(&c1, 0).unwrap(), fit_classes(&c1, 1).unwrap());
    assert_eq!((g0.len(), g1.len(), g0.len() + g1.len()), (85, 171, 256));
    let sm3 = Model::builtin("sm").unwrap();
    let c3 = context(&sm3, 2);
    let (h0, h1) = (fit_classes(&c3, 0).unwrap(), fit_classes(&c3, 1).unwrap());
    eprintln!(
        "CLASS_COUNTS sm_one_family {} + {} = {}; sm {} + {} = {}",
        g0.len(),
        g1.len(),
        g0.len() + g1.len(),
        h0.len(),
        h1.len(),
        h0.len() + h1.len()
    );
    assert_eq!((h0.len(), h1.len()), THREE_FAMILY_COUNTS);
    // the three hatted-only five-leg classes are in both enumerations
    for c in ["G G W W gh_W", "W W W W gh_W", "W W gh_W B B"] {
        let mut want: Vec<&str> = c.split(' ').collect();
        want.sort_unstable();
        for (name, list) in [("sm_one_family", &g1), ("sm", &h1)] {
            assert!(
                list.iter().any(|x| {
                    let mut v: Vec<&str> = x.iter().map(String::as_str).collect();
                    v.sort_unstable();
                    v == want
                }),
                "{c} not in the ghost-number-1 enumeration of {name}"
            );
        }
    }
    assert_eq!(
        run_classes(&c1, 0, None).unwrap(),
        ClassSelection::Enumeration
    );
    let mut reordered = g0.clone();
    reordered.reverse();
    assert_eq!(
        run_classes(&c1, 0, Some(&reordered)).unwrap(),
        ClassSelection::Enumeration
    );
    let mut changed = g0[1..].to_vec();
    changed.push(g1[0].clone());
    let err = run_classes(&c1, 0, Some(&changed)).unwrap_err().to_string();
    assert!(
        err.contains(&format!("missing [{}]", g0[0].join(" ")))
            && err.contains(&format!("extra [{}]", g1[0].join(" ")))
            && err.contains("85 classes"),
        "{err}"
    );
    // one class removed, one added, one renamed: each refused naming exactly that class
    let removed = g0[1..].to_vec();
    let err = run_classes(&c1, 0, Some(&removed)).unwrap_err().to_string();
    assert!(
        err.contains(&format!("missing [{}], extra []", g0[0].join(" "))),
        "{err}"
    );
    let mut added = g0.clone();
    added.push(g1[0].clone());
    let err = run_classes(&c1, 0, Some(&added)).unwrap_err().to_string();
    assert!(
        err.contains(&format!("missing [], extra [{}]", g1[0].join(" "))),
        "{err}"
    );
    let mut renamed = g0.clone();
    renamed[0][0] = format!("{}_renamed", renamed[0][0]);
    let err = run_classes(&c1, 0, Some(&renamed)).unwrap_err().to_string();
    let renamed_name = feynkit_renorm::classes::canonical(&sm1, &renamed[0]).join(" ");
    assert!(
        err.contains(&format!(
            "missing [{}], extra [{renamed_name}]",
            g0[0].join(" ")
        )),
        "{err}"
    );
    // an inner fit on a named subset: its record says so; without a reason: refused
    let s = Setup::new();
    let ctx = context(&s.model, 2);
    let (_, base, _) = s.pieces(&ctx);
    let data = KeyData::new(
        2,
        [((0, 1), amplitude(&s.model, &base, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let cls = vec![vec!["X".to_owned(); 4]];
    let els = x4(&s.model);
    let ro = [Readout::kf(0, 1).unwrap()];
    let nameless = match_local(
        &ctx,
        &data,
        &ro,
        &els,
        &ClassSelection::subset(&cls, " "),
        &FitOptions::default(),
    );
    assert!(
        matches!(&nameless, Err(OrderError::Invalid(m)) if m.contains("needs its reason")),
        "{:?}",
        nameless.as_ref().err()
    );
    let m = match_local(
        &ctx,
        &data,
        &ro,
        &els,
        &ClassSelection::subset(&cls, "the X X X X class alone"),
        &FitOptions::default(),
    )
    .unwrap();
    assert_eq!(
        m.subset.as_deref(),
        Some("subset of 1 classes: the X X X X class alone")
    );
    let store = OrderStore::new(s.model.name(), 2).unwrap();
    let err = form_order(
        &ctx,
        &[((0, 1), m.clone())].into(),
        &BTreeMap::new(),
        &store,
        None,
        None,
        2,
    )
    .unwrap_err()
    .to_string();
    assert!(
        err.contains("cannot close an order") && err.contains("the X X X X class alone"),
        "{err}"
    );
    // the same subset result offered as the channels of a complete store: refused by name
    let err = feynkit_renorm::tree_side::key_channels(&ctx, &[((0, 1), m)].into())
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("not a complete store") && err.contains("the X X X X class alone"),
        "{err}"
    );
}

/// The three-family counts of fit classes (ghost number 0, ghost number 1).
const THREE_FAMILY_COUNTS: (usize, usize) = (85, 171);
