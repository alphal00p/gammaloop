//! The DIRECT order step's closer on synthetic direct data, through the synthetic door
//! `mu_ladder::order_l::solve_order` (the fits, the tree side, the closer; the entry's binding and model admission are
//! exercised by a run).
//!
//! Chiral QED with the crate's bases, order 1 at target 1 (`L = T`). From a ghost-number-0 element `F` (with a
//! non-zero, purely evanescent `b_d` image) and a b-exact `X = -b(c Q_k)`, with the tree side `T` of the order
//! (`tree_series` with `deltaS^(1) = -F`, no restoring vertex):
//! - TAGGED data: `c[0, 1] = F - [T]_(eps^-1)` (ghost 0 and 1), `c1[1, 1] = X - [T]_(eps^0)`;
//! - DIRECT data (the same functionals; option A, then C): `c[0, 1]` the same, the constant `c1[0, 0] = X - [T]_0`.
//!
//! The synthetic door of the TAGGED step refuses direct data by name (`DirectRecordsInTaggedStep`). The tagged data
//! close as before. The comparison (both forms close with `deltaS^(1) = -F` and the SAME `DeltaS^(1)`) runs in the
//! module (`direct_closing::restore::tests::the_module_closes_order_one_like_the_tagged_step_for_a_and_c`), its pole
//! identity in `direct_closing::close::tests`. The planted direct cases are refused at the tagged door.

mod orders_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    bases::{breaking_basis, counterterm_basis},
    direct::{DirectCertificate, DataForm, DirectOptionLabel},
    exact::PrimeField,
    fingerprint::Fingerprinter,
    functional::LocalFunctional,
    matching::{Basis, OrderContext},
    mu_ladder::order_l::{Solved, solve_order},
    orders::{ClassSelection, KeyData, all_order},
    params::GaussianRational,
    spec::Model,
    store::OrderStore,
    tree_side::tree_series,
};
use orders_support::{amplitude, chiral_qed, equal_value, rational, scale, sum};
use symbolica::atom::Atom;

fn q_of(model: &Model, order: u32) -> Basis {
    let fp = Fingerprinter::new(model, PrimeField::standard(), 4).unwrap();
    Basis::from_operator_basis(&counterterm_basis(model, &fp, order).unwrap())
}

fn ctx_of(model: &Model, order: u32) -> OrderContext<'_> {
    let fp = Fingerprinter::new(model, PrimeField::standard(), 4).unwrap();
    let n = Basis::from_operator_basis(&breaking_basis(model, &fp, order).unwrap());
    OrderContext::new(model, order, q_of(model, order), Some(n), None).unwrap()
}

/// A ghost-number-0 all-order element (times its first coupling monomial) whose `b_d` image is non-zero and purely
/// evanescent (as `order_two_synthetic.rs`). A test is a non-closing entry: the not-carried scope, its producers'
/// fields bound as `main` binds them (`engine_and_fit_window(0)`), for the whole of `f`.
fn not_carried<R>(f: impl FnOnce() -> R) -> R {
    let _bound = feynkit_renorm::certificate::bind_producers(
        &feynkit_renorm::certificate::engine_and_fit_window(0).expect("offset 0"),
    );
    feynkit_renorm::certificate::bd_prunes_not_carried("tests/direct_closer.rs", || -> Result<R, ()> { Ok(f()) })
        .expect("a test body returns Ok")
}

fn graded_ghost0(ctx: &OrderContext) -> LocalFunctional {
    let basis = all_order(ctx, 0).unwrap();
    basis
        .elements
        .iter()
        .find_map(|e| {
            let mono = ctx.support(&e.functional).unwrap().first()?.clone();
            let c = ctx
                .space
                .expression(&[(mono, GaussianRational::real(rational("1")))].into());
            let f = scale(ctx.model, &e.functional, &c);
            // a test is a non-closing entry: the not-carried scope, its producers' fields bound as `main` does
            let _bound = feynkit_renorm::certificate::bind_producers(&feynkit_renorm::certificate::engine_and_fit_window(0).expect("offset 0"));
            let img = feynkit_renorm::certificate::bd_prunes_not_carried("tests/direct_closer.rs", || ctx.brst.bd_image(&f))
                .unwrap();
            let four = LocalFunctional::integrate(
                img.density()
                    .four_dimensional_limit(ctx.model.fields())
                    .unwrap(),
            )
            .unwrap();
            (!img.is_zero() && four.is_zero()).then_some(f)
        })
        .expect("a ghost-0 element with a purely evanescent b_d image")
}

/// `X = -c b(Q_k)`: the first counterterm element with a non-zero image (b-exact).
fn restorable(ctx: &OrderContext) -> LocalFunctional {
    let q = q_of(ctx.model, ctx.order);
    let (qe, img) = q
        .elements
        .iter()
        .filter(|qe| !ctx.support(&qe.functional).unwrap().is_empty())
        .map(|qe| (qe, ctx.image("b", &qe.name, &qe.functional).unwrap()))
        .find(|(_, img)| !img.is_zero())
        .expect("a counterterm element with a b image");
    let c = ctx.space.expression(
        &[(
            ctx.support(&qe.functional).unwrap()[0].clone(),
            GaussianRational::real(rational("-1")),
        )]
        .into(),
    );
    scale(ctx.model, &img, &c)
}

fn neg(model: &Model, f: &LocalFunctional) -> LocalFunctional {
    scale(model, f, &Atom::num(-1))
}

/// [`data`] stamped once at construction (the one public stamp, `KeyData::new_stamped`).
fn data_as(
    model: &Model,
    keys: Vec<((i32, i32), LocalFunctional)>,
    form: DataForm,
) -> Result<KeyData, feynkit_renorm::orders::OrderError> {
    KeyData::new_stamped(
        1,
        keys.into_iter().map(|(k, f)| (k, amplitude(model, &f, 1))).collect(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
        form,
    )
}

fn data(model: &Model, keys: Vec<((i32, i32), LocalFunctional)>) -> KeyData {
    KeyData::new(
        1,
        keys.into_iter()
            .map(|(k, f)| (k, amplitude(model, &f, 1)))
            .collect(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap()
}

struct Case {
    model: Model,
}

impl Case {
    /// `(F, X, [T]_(eps^-1), [T]_0)` of the order (module docs).
    fn pieces(&self) -> (LocalFunctional, LocalFunctional, LocalFunctional, LocalFunctional) {
        let m = &self.model;
        let c1 = ctx_of(m, 1);
        let f = graded_ghost0(&c1);
        let empty = OrderStore::new(m.name(), 1).unwrap();
        let sing = BTreeMap::from([(1u32, neg(m, &f))]);
        let tree = tree_series(m, &c1.brst, 1, &empty, Some(&sing), None, 0).unwrap();
        (
            f,
            restorable(&c1),
            tree.get(-1).unwrap(),
            tree.get(0).unwrap(),
        )
    }

    fn solve(&self, d: &KeyData, target: u32) -> Result<Solved, String> {
        let c1 = ctx_of(&self.model, 1);
        let empty = OrderStore::new(self.model.name(), target).unwrap();
        let all = ClassSelection::Enumeration;
        solve_order(&c1, d, [&all, &all], &empty, target)
    }
}

fn direct(option: DirectOptionLabel) -> DataForm {
    DataForm::Direct {
        option,
        constant: DirectCertificate::Complete,
        space: None,
    }
}

/// the tagged synthetic door closes the tagged data and refuses the direct data of the same functionals by name for A
/// and C (the module closes those, `direct_closing::restore::tests`).
#[test]
fn the_tagged_door_closes_the_tagged_data_and_refuses_direct_data_for_a_and_c() {
    not_carried(the_tagged_door_body);
}

fn the_tagged_door_body() {
    let case = Case {
        model: chiral_qed(),
    };
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    assert!(!tm1.is_zero() && !x.is_zero(), "a non-zero tree pole and a non-zero breaking");
    let pole = sum(&[&f, &neg(m, &tm1)]);
    let loop_part = sum(&[&x, &neg(m, &t0)]);
    let tagged = data(m, vec![((0, 1), pole.clone()), ((1, 1), loop_part.clone())]);
    let t = case
        .solve(&tagged, 1)
        .unwrap_or_else(|e| panic!("tagged: {e}"));
    assert!(equal_value(m, &t.order.singular[&1], &neg(m, &f)), "deltaS^(1) = -F");
    assert!(!t.restoring.functional.is_zero());
    for option in [DirectOptionLabel::A, DirectOptionLabel::C] {
        let d = data_as(m, vec![((0, 1), pole.clone()), ((0, 0), loop_part.clone())], direct(option))
            .unwrap();
        let e = case.solve(&d, 1).err().expect("refused");
        assert!(e.starts_with("DirectRecordsInTaggedStep: order_l::solve_order"), "{option:?}: {e}");
    }
}

/// The restoring input of the direct closer is `c1[0, 0] + [T]_0` with a NON-ZERO tree side (told apart from the
/// constant alone), equal to the tagged input from `c1[1, 1]`.
#[test]
fn the_direct_restoring_input_adds_a_non_zero_tree_side() {
    not_carried(the_direct_restoring_input_body);
}

fn the_direct_restoring_input_body() {
    use feynkit_renorm::order_loop::{restoring_input, restoring_input_direct};
    let case = Case {
        model: chiral_qed(),
    };
    let m = &case.model;
    let ctx = ctx_of(m, 1);
    let lower = OrderStore::new(m.name(), 1).unwrap();
    // the singular counterterm F d (an explicit dimension d = 4 - 2 eps): its tree side at eps^0 is 2 b_d F, NOT zero
    let (f0, _, _, _) = case.pieces();
    let f = scale(m, &f0, &Atom::var(feynkit_renorm::functional::heads().d));
    let sing = BTreeMap::from([(1u32, neg(m, &f))]);
    let t0 = tree_series(m, &ctx.brst, 1, &lower, Some(&sing), None, 0)
        .unwrap()
        .get(0)
        .unwrap();
    assert!(!t0.is_zero(), "a non-zero tree side at eps^0");
    let x = restorable(&ctx);
    let singular = BTreeMap::from([(1u32, neg(m, &f))]);
    let constant = sum(&[&x, &neg(m, &t0)]);
    let xd = restoring_input_direct(&ctx, &lower, &BTreeMap::from([((0u32, 0u32), constant.clone())]), &singular)
        .unwrap();
    assert!(equal_value(m, &xd, &x), "X = (X - [T]_0) + [T]_0");
    assert!(!equal_value(m, &xd, &constant), "the tree side is in X");
    let xt = restoring_input(&ctx, &lower, &BTreeMap::from([((1u32, 1u32), constant)]), &singular).unwrap();
    assert!(equal_value(m, &xd, &xt), "the tagged input from c1[1, 1]");
}

/// The planted direct cases (a pole residual in `c1[0, 1]`; the direct step below the target) are refused at the
/// tagged door by name before any check (the module's C2, `PoleIdentityFails`, is tested in `direct_closing::close`).
#[test]
fn the_planted_direct_cases_are_refused_at_the_tagged_door() {
    not_carried(the_planted_direct_cases_body);
}

fn the_planted_direct_cases_body() {
    let case = Case {
        model: chiral_qed(),
    };
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let pole = sum(&[&f, &neg(m, &tm1), &x]);
    let d = data_as(m, vec![((0, 1), pole), ((0, 0), sum(&[&x, &neg(m, &t0)]))], direct(DirectOptionLabel::A))
        .unwrap();
    for target in [1, 2] {
        let e = case.solve(&d, target).err().expect("refused");
        assert!(e.starts_with("DirectRecordsInTaggedStep"), "target {target}: {e}");
    }
}

/// No public restamping at all (`KeyData::with_form` is crate-private; its Restamp guard is tested inside the crate,
/// `orders::restamp`): the one public stamp is at construction, and admits every key there (a double pole at order 1
/// is refused).
#[test]
fn key_data_are_stamped_only_at_construction() {
    let m = chiral_qed();
    data_as(&m, vec![((0, 1), LocalFunctional::default())], direct(DirectOptionLabel::A)).unwrap();
    match data_as(&m, vec![((0, 2), LocalFunctional::default())], direct(DirectOptionLabel::A)) {
        Ok(_) => panic!("a double pole admitted at order 1"),
        Err(e) => assert!(e.to_string().contains("PoleOutsideWindow"), "{e}"),
    }
}
