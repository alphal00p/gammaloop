//! Gate (iii): a SYNTHETIC ORDER-2 CASE through `loop_order_step_solving` with a NON-EMPTY lower store, reached the way
//! the class-record entry reaches it ([`feynkit_renorm::mu_ladder::order_l::solve_order`]: the fits, the tree sides of
//! the lower orders, the existing chain unchanged), and the planted errors of the checks C6, C10 (b), C4 and of the
//! model admission, each refused by its name.
//!
//! Chiral QED with the bases the crate computes (no oracle file), target `T = 2`:
//!
//! 1. Ghost-number-0 data `c[0, 1] = F` (an all-order element with a coupling monomial of the order and a non-zero,
//!    purely evanescent `b_d` image: C3 at order 1), so `deltaS^(1) = -F`; ghost-number-1 data made from the tree side
//!    of the order (`tree_series` with `deltaS^(1)`, no restoring vertex): `c1[0, 1] = -[T]_(eps^-1)` (the pole
//!    identity holds), `c1[1, 1] = X - [T]_(eps^0)` with `X = -b(c Q_k)` b-exact (so `X_1 = X` and the restoring solve
//!    exists), `c1[2, 1] = 0`. The step forms `E1`, `deltaS1_eta`, `hatDelta1`, `Lambda1` and solves `DeltaS^(1)`: the
//!    lower store of order 2, NON-EMPTY.
//! 2. ORDER 2 (`L = T = 2`) on that store: ghost-number-0 data `c[0, 1] = G` (order-2 monomial), so `deltaS^(2) = -G`
//!    at `eps^-1`, zero at `eps^-2`; ghost-number-1 data from the order-2 tree side (which now holds `[S_q(C)]^(2)` of
//!    the lower counterterms): `c1[0, 1] + c1[1, 2] = -[T]_(eps^-1)` with its physical (four-dimensional) part in the
//!    tagged key `c1[1, 2]` (`P c1[0, k] = 0`), `c1[0, 2] = -[T]_(eps^-2)`, `c1[1, 1] = X' - [T]_(eps^0)`, `c1[2, 2] =
//!    0`. The step must close with C6, C10 (b) (the order-1 tree side from the lower store, `order_l::trees_below`) and
//!    C4, and solve `DeltaS^(2)` with the rule (N1)-(N4) named.
//! 3. PLANTS on the lower store (each refused by name, the unplanted run passing): C6 (`E1[0]` shifted), C10 (b)
//!    (`hatDelta1[0]` shifted on a recorded class by a hatted element; and the order-1 tree side withheld), C4 (the
//!    normalisation record of `DeltaS1` removed: the admission's C4; `hatDelta1` without bookkeeping B: the step's key
//!    check `check_bstar_keys`), and the model admission (`order_l::admit_run_model`: the model written from the
//!    lower store against itself passes, against a copy with one coupling doubled is `ForeignModel`).

mod orders_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    bases::{breaking_basis, counterterm_basis},
    exact::PrimeField,
    fingerprint::Fingerprinter,
    functional::LocalFunctional,
    matching::{Basis, OrderContext},
    mu_ladder::order_l::{admit_run_model, solve_order},
    order_loop::wess_zumino_check,
    orders::{ClassSelection, KeyData, all_order},
    params::GaussianRational,
    spec::Model,
    store::{Bookkeeping, OrderStore, StoreEntry},
    tree_side::tree_series,
};
use orders_support::{amplitude, chiral_qed, equal_value, rational, scale, sum};
use symbolica::atom::Atom;

/// The producers' fields of the synthetic lower store: the fits' window at offset 0, as the tests declare it.
fn w0() -> Vec<u64> {
    feynkit_renorm::certificate::engine_and_fit_window(0).unwrap()
}

/// The writing `w` published as the run's component model, as the writer CLI publishes it
/// (`writer::receipt::Publication`: the gated text itself, read back), under the scratch name `name`; returns the text
/// and its receipt's text.
fn published(w: &feynkit_renorm::writer::WrittenModel, name: &str) -> (String, String) {
    use feynkit_renorm::writer::receipt::{Base, Publication};
    let text = w.json_text();
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("synthetic_receipts");
    std::fs::create_dir_all(&dir).expect("the scratch directory");
    let mut p = Publication::new(&w.certificate.invocation);
    p.publish(
        "component",
        &dir.join(format!("{name}.json")),
        Base::Gated(&text),
        &[],
    )
    .unwrap_or_else(|e| panic!("the publication: {e}"));
    (text, p.receipt_text().expect("the receipt"))
}

/// A receipt edited to name `text` as published from the gated text by a `provenance` step: a FORGED receipt (a
/// receipt binds, it proves no value; M13 (A) compares the values).
fn forged(receipt: &str, text: &str) -> String {
    let mut v: serde_json::Value = serde_json::from_str(receipt).expect("a receipt");
    let sha = feynkit_renorm::certificate::sha256_hex(text.as_bytes());
    let f = &mut v["files"][0];
    f["sha256"] = sha.clone().into();
    f["bytes"] = text.len().into();
    f["steps"] = serde_json::json!([{"step": "provenance", "sha256": sha}]);
    v.to_string()
}

fn q_of(model: &Model, order: u32) -> Basis {
    let fp = Fingerprinter::new(model, PrimeField::standard(), 4).unwrap();
    Basis::from_operator_basis(&counterterm_basis(model, &fp, order).unwrap())
}

fn ctx_of(model: &Model, order: u32) -> OrderContext<'_> {
    let fp = Fingerprinter::new(model, PrimeField::standard(), 4).unwrap();
    let n = Basis::from_operator_basis(&breaking_basis(model, &fp, order).unwrap());
    OrderContext::new(model, order, q_of(model, order), Some(n), None).unwrap()
}

/// The first ghost-number-0 all-order element with a coupling monomial of the order and a non-zero `b_d` image,
/// times that monomial (skipping `skip` such elements).
fn graded_ghost0(ctx: &OrderContext, skip: usize) -> LocalFunctional {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/order_two_synthetic.rs:graded_ghost0",
        || Ok::<_, std::convert::Infallible>(graded_ghost0_body(ctx, skip)),
    )
    .unwrap()
}

/// The body of `graded_ghost0`, inside its not-carried scope (a non-closing entry).
fn graded_ghost0_body(ctx: &OrderContext, skip: usize) -> LocalFunctional {
    let basis = all_order(ctx, 0).unwrap();
    basis
        .elements
        .iter()
        .filter_map(|e| {
            let mono = ctx.support(&e.functional).unwrap().first()?.clone();
            let c = ctx
                .space
                .expression(&[(mono, GaussianRational::real(rational("1")))].into());
            let f = scale(ctx.model, &e.functional, &c);
            (!ctx.brst.bd_image(&f).unwrap().is_zero()).then_some(f)
        })
        .nth(skip)
        .expect("a graded ghost-0 element with a b_d image")
}

/// [`graded_ghost0`] restricted to the elements whose leg class satisfies `pred` and whose `b_d` image is purely
/// evanescent (its four-dimensional part zero): at order 1 of a target-2 run the physical part of the tree pole lands
/// in the untagged key `c1[0, 1]`, which C3 requires physically zero.
fn graded_ghost0_where(
    ctx: &OrderContext,
    pred: impl Fn(&[String]) -> bool,
) -> Option<LocalFunctional> {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/order_two_synthetic.rs:graded_ghost0_where",
        || Ok::<_, std::convert::Infallible>(graded_ghost0_where_body(ctx, pred)),
    )
    .unwrap()
}

/// The body of `graded_ghost0_where`, inside its not-carried scope (a non-closing entry).
fn graded_ghost0_where_body(
    ctx: &OrderContext,
    pred: impl Fn(&[String]) -> bool,
) -> Option<LocalFunctional> {
    let basis = all_order(ctx, 0).unwrap();
    basis
        .elements
        .iter()
        .filter(|e| pred(&e.leg_class))
        .find_map(|e| {
            let mono = ctx.support(&e.functional).unwrap().first()?.clone();
            let c = ctx
                .space
                .expression(&[(mono, GaussianRational::real(rational("1")))].into());
            let f = scale(ctx.model, &e.functional, &c);
            let img = ctx.brst.bd_image(&f).unwrap();
            let four = LocalFunctional::integrate(
                img.density()
                    .four_dimensional_limit(ctx.model.fields())
                    .unwrap(),
            )
            .unwrap();
            (!img.is_zero() && four.is_zero()).then_some(f)
        })
}

/// `X = -c b(Q_k)`: the first counterterm element with a non-zero image, `c` its first coupling monomial
/// (b-exact: the restoring solve exists and is unique).
fn restorable(ctx: &OrderContext) -> LocalFunctional {
    restorable_where(ctx, |_| true).expect("a counterterm element with a b image")
}

/// [`restorable`] on the counterterm elements whose classes satisfy `pred`.
fn restorable_where(
    ctx: &OrderContext,
    pred: impl Fn(&[Vec<String>]) -> bool,
) -> Option<LocalFunctional> {
    let q = q_of(ctx.model, ctx.order);
    let (qe, img) = q
        .elements
        .iter()
        .filter(|qe| pred(&qe.classes) && !ctx.support(&qe.functional).unwrap().is_empty())
        .map(|qe| (qe, ctx.image("b", &qe.name, &qe.functional).unwrap()))
        .find(|(_, img)| !img.is_zero())?;
    let c = ctx.space.expression(
        &[(
            ctx.support(&qe.functional).unwrap()[0].clone(),
            GaussianRational::real(rational("-1")),
        )]
        .into(),
    );
    Some(scale(ctx.model, &img, &c))
}

fn neg(model: &Model, f: &LocalFunctional) -> LocalFunctional {
    scale(model, f, &Atom::num(-1))
}

/// The class data of one order: per key the functional (ghost numbers 0 and 1 together), as amplitudes.
fn data(model: &Model, order: u32, keys: Vec<((i32, i32), LocalFunctional)>) -> KeyData {
    KeyData::new(
        order,
        keys.into_iter()
            .map(|(k, f)| (k, amplitude(model, &f, order)))
            .collect(),
        BTreeMap::new(),
        true,
        BTreeMap::new(),
    )
    .unwrap()
}

/// `s` with the entry `name` replaced by `f(entry)`; class lists, fit records, normalisations and rules copied.
fn with_entry(
    model: &Model,
    s: &OrderStore,
    name: &str,
    f: impl Fn(&StoreEntry) -> StoreEntry,
) -> OrderStore {
    let mut out = OrderStore::new(s.model(), s.target()).unwrap();
    for e in s.entries() {
        out.add(if e.name == name { f(e) } else { e.clone() })
            .unwrap();
    }
    copy_records(model, s, out, true)
}

fn copy_records(
    model: &Model,
    s: &OrderStore,
    mut out: OrderStore,
    normalisation: bool,
) -> OrderStore {
    for (n, cs) in s.remainder_classes() {
        out.record_classes(n, cs, model.fields()).unwrap();
        for c in cs {
            if let Some(r) = s.class_record(n, c).unwrap() {
                out.set_class_record(n, c, &r).unwrap();
            }
        }
    }
    if normalisation {
        for e in s.entries() {
            if let Some(n) = s.restoring_normalisation(&e.name) {
                out.set_restoring_normalisation(&e.name, n.clone()).unwrap();
            }
            if let Some(r) = s.restoring_rule(&e.name) {
                out.set_restoring_rule(&e.name, r).unwrap();
            }
        }
    }
    out
}

fn shifted(e: &StoreEntry, key: (u32, i32), by: &LocalFunctional) -> StoreEntry {
    let mut x = e.clone();
    let old = x.laurent.get(&key).cloned().unwrap_or_default();
    x.laurent.insert(key, sum(&[&old, by]));
    x
}

struct Case {
    model: Model,
}

impl Case {
    /// Order 1 at target 2: the lower store of order 2 (module docs, 1).
    fn order1(&self) -> (OrderStore, LocalFunctional) {
        let c1 = ctx_of(&self.model, 1);
        let f = graded_ghost0_where(&c1, |_| true)
            .expect("a ghost-0 element with a purely evanescent b_d image");
        self.order1_from(f)
    }
    /// Order 1 at target 2 with the ghost-number-0 data `c[0, 1] = f`.
    fn order1_from(&self, f: LocalFunctional) -> (OrderStore, LocalFunctional) {
        let m = &self.model;
        let s = self
            .order1_try(&f, None)
            .unwrap_or_else(|e| panic!("order 1: {e}"));
        assert!(
            equal_value(m, &s.order.singular[&1], &neg(m, &f)),
            "deltaS^(1) = -F"
        );
        (s.order.store, f)
    }

    /// Order 1 at target 2 with `c[0, 1] = f`, the refusal as it comes (C3 on the branch `L < T`).
    fn order1_try(
        &self,
        f: &LocalFunctional,
        x: Option<&LocalFunctional>,
    ) -> Result<feynkit_renorm::mu_ladder::order_l::Solved, String> {
        feynkit_renorm::certificate::bd_prunes_not_carried(
            "tests/order_two_synthetic.rs:Case::order1_try",
            || self.order1_try_body(f, x),
        )
    }

    /// The body of `order1_try`, inside its not-carried scope (a non-closing entry).
    fn order1_try_body(
        &self,
        f: &LocalFunctional,
        x: Option<&LocalFunctional>,
    ) -> Result<feynkit_renorm::mu_ladder::order_l::Solved, String> {
        let m = &self.model;
        let c1 = ctx_of(m, 1);
        let empty = OrderStore::new(m.name(), 2).unwrap();
        let sing = BTreeMap::from([(1u32, neg(m, f))]);
        let tree = tree_series(m, &c1.brst, 1, &empty, Some(&sing), None, 1).unwrap();
        let x = x.cloned().unwrap_or_else(|| restorable(&c1));
        let d = data(
            m,
            1,
            vec![
                ((0, 1), sum(&[f, &neg(m, &tree.get(-1).unwrap())])),
                ((1, 1), sum(&[&x, &neg(m, &tree.get(0).unwrap())])),
                ((2, 1), LocalFunctional::default()),
            ],
        );
        let all = ClassSelection::Enumeration;
        solve_order(&c1, &d, [&all, &all], &empty, 2)
    }

    /// The order-2 data on `lower` (module docs, 2).
    fn order2_data(&self, lower: &OrderStore) -> (KeyData, LocalFunctional) {
        self.order2_data_split(lower, true)
    }

    /// `split = false`: the construction with all of `-[T]_(eps^-1)` in the key (0, 1): its physical part
    /// violates C3 on `X gh_X` (kept as a planted case).
    fn order2_data_split(&self, lower: &OrderStore, split: bool) -> (KeyData, LocalFunctional) {
        self.order2_data_planted(lower, split, &LocalFunctional::default())
    }

    /// [`Case::order2_data_split`] with `extra` added to the eps^0 key `c1[1, 1]` (so to `X_2` and nothing else):
    /// the D-4 plant.
    fn order2_data_planted(
        &self,
        lower: &OrderStore,
        split: bool,
        extra: &LocalFunctional,
    ) -> (KeyData, LocalFunctional) {
        feynkit_renorm::certificate::bd_prunes_not_carried(
            "tests/order_two_synthetic.rs:Case::order2_data_planted",
            || {
                Ok::<_, std::convert::Infallible>(
                    self.order2_data_planted_body(lower, split, extra),
                )
            },
        )
        .unwrap()
    }

    /// The body of `order2_data_planted`, inside its not-carried scope (a non-closing entry).
    fn order2_data_planted_body(
        &self,
        lower: &OrderStore,
        split: bool,
        extra: &LocalFunctional,
    ) -> (KeyData, LocalFunctional) {
        let m = &self.model;
        let c2 = ctx_of(m, 2);
        let g = graded_ghost0(&c2, 0);
        let sing = BTreeMap::from([(1u32, neg(m, &g)), (2u32, LocalFunctional::default())]);
        let tree = tree_series(m, &c2.brst, 2, lower, Some(&sing), None, 0).unwrap();
        let x = restorable(&c2);
        let t1 = neg(m, &tree.get(-1).unwrap());
        let phys = if split {
            LocalFunctional::integrate(t1.density().four_dimensional_limit(m.fields()).unwrap())
                .unwrap()
        } else {
            LocalFunctional::default()
        };
        let d = data(
            m,
            2,
            vec![
                ((0, 1), sum(&[&g, &t1, &neg(m, &phys)])),
                ((0, 2), neg(m, &tree.get(-2).unwrap())),
                ((1, 2), phys),
                ((1, 1), sum(&[&x, &neg(m, &tree.get(0).unwrap()), extra])),
                ((2, 2), LocalFunctional::default()),
            ],
        );
        (d, g)
    }

    fn order2(
        &self,
        lower: &OrderStore,
        d: &KeyData,
    ) -> Result<feynkit_renorm::mu_ladder::order_l::Solved, String> {
        let c2 = ctx_of(&self.model, 2);
        let all = ClassSelection::Enumeration;
        solve_order(&c2, d, [&all, &all], lower, 2)
    }
}

#[test]
fn order_two_with_a_non_empty_lower_store_closes_and_every_plant_is_refused_by_name() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let case = Case {
        model: chiral_qed(),
    };
    let m = &case.model;
    // 1. the lower store
    let (lower, _f) = case.order1();
    for n in [
        "deltaS1",
        "DeltaS1",
        "E1",
        "deltaS1_eta",
        "hatDelta1",
        "Lambda1",
    ] {
        assert!(lower.entry(n).is_some(), "the lower store holds {n}");
    }
    assert!(
        lower
            .entries()
            .iter()
            .any(|e| e.name.starts_with("hatDelta") && e.laurent.values().any(|f| !f.is_zero())),
        "a NON-EMPTY lower store: hatDelta1 has a non-zero coefficient"
    );
    // the native format round trip of the lower store
    let text = lower.to_native_json().unwrap();
    assert!(!text.contains("hepkit_renorm"));
    let back = OrderStore::from_native_json(m, &text).unwrap();
    assert!(lower.same_values(&back), "native round trip");
    // 2. order 2 closes
    let (d, g) = case.order2_data(&lower);
    let s = case
        .order2(&lower, &d)
        .unwrap_or_else(|e| panic!("order 2 on the unplanted lower store: {e}"));
    for c in ["C6", "C10 (b)", "C4 (key windows)"] {
        assert!(
            s.order.checks.iter().any(|x| x == c),
            "check {c} ran: {:?}",
            s.order.checks
        );
    }
    // The closing's Wess-Zumino records are complete (checked inside the step against the image's classes
    // computed apart; a dropped record refuses the step)
    eprintln!("Wess-Zumino classes of the closing: {}", s.order.wz_classes.len());
    assert_eq!(s.order.wz_classes.len(), s.order.zero_decisions.len());
    assert!(
        s.order
            .checks
            .iter()
            .any(|x| x.contains("pole identity eps^-1..eps^-2 (L = T)")),
        "{:?}",
        s.order.checks
    );
    assert!(
        equal_value(m, &s.order.singular[&1], &neg(m, &g)),
        "deltaS^(2) = -G at eps^-1"
    );
    assert!(
        s.order.singular[&2].is_zero()
            || equal_value(m, &s.order.singular[&2], &LocalFunctional::default())
    );
    assert!(
        s.restoring.normalisation_rule.starts_with("(N1)-(N4) of the report, unchanged at order 2"),
        "{}",
        s.restoring.normalisation_rule
    );
    assert!(s.restoring.result.unique() && s.restoring.result.flag().is_none());
    assert!(
        !s.restoring.functional.is_zero(),
        "DeltaS^(2) non-zero (X' is)"
    );
    assert_eq!(
        s.trees_below.keys().copied().collect::<Vec<_>>(),
        vec![1],
        "the order-1 tree side handed to C10 (b)"
    );
    for n in ["deltaS2", "DeltaS2"] {
        assert!(s.order.store.entry(n).is_some(), "{n}");
    }
    // the order-2 store in the native format, read back equal
    let o2 = s.order.store.to_native_json().unwrap();
    assert!(
        s.order
            .store
            .same_values(&OrderStore::from_native_json(m, &o2).unwrap())
    );

    // 3. the plants, each refused by name
    let refused = |store: &OrderStore| case.order2(store, &d).map(|_| ()).unwrap_err();
    // C6: E1[0] shifted by a ghost-0 local functional on one of its classes
    let e1 = lower.entry("E1").unwrap();
    let c2 = ctx_of(m, 2);
    let shift0 = scale(m, &graded_ghost0(&c2, 0), &Atom::num(1));
    let lf = feynkit_renorm::tree_side::with_loop_factor(m, &shift0, 1).unwrap();
    let plant = with_entry(m, &lower, "E1", |e| shifted(e, (0, 0), &lf));
    assert!(!e1.laurent.is_empty());
    let err = refused(&plant);
    assert!(err.contains("C6") && err.contains("E1"), "C6 plant: {err}");

    // C10 (b): hatDelta1[0] shifted on a recorded class by a hatted (evanescent) ghost-1 element
    let classes = lower.remainder_classes()["hatDelta1"].clone();
    let canon = |c: &[String]| feynkit_renorm::classes::canonical(m, c);
    let recorded: Vec<Vec<String>> = classes.iter().map(|c| canon(c)).collect();
    let b1 = all_order(&c2, 1).unwrap();
    // the hatted part of a ghost-1 all-order element on a recorded class (non-zero)
    let hatted = |f: &LocalFunctional| {
        LocalFunctional::integrate(f.density().evanescent(m.fields()).unwrap()).unwrap()
    };
    let hat = b1
        .elements
        .iter()
        .filter(|e| e.classes.iter().any(|c| recorded.contains(&canon(c))))
        .map(|e| hatted(&e.functional))
        .find(|h| !h.is_zero())
        .expect("a ghost-1 element with a hatted part on a recorded hatDelta1 class");
    let c1ctx = ctx_of(m, 1);
    let mono = c1ctx.support(&hat).unwrap().first().cloned();
    let hf = match mono {
        Some(mo) => scale(
            m,
            &hat,
            &c1ctx
                .space
                .expression(&[(mo, GaussianRational::real(rational("1")))].into()),
        ),
        None => hat.clone(),
    };
    let hlf = feynkit_renorm::tree_side::with_loop_factor(m, &hf, 1).unwrap();
    let plant = with_entry(m, &lower, "hatDelta1", |e| shifted(e, (0, 0), &hlf));
    let err = refused(&plant);
    assert!(
        err.contains("C10 (b)") && err.contains("hatted part"),
        "C10 (b) plant: {err}"
    );
    // C10 (b) without its input (the order-1 tree side withheld) is no longer a call a caller can make: the closer is
    // crate-private and the entry computes the tree sides itself (`order_l::trees_below`)

    // C4 at admission: DeltaS1 without its strict normalisation record
    let mut bare = OrderStore::new(lower.model(), lower.target()).unwrap();
    for e in lower.entries() {
        bare.add(e.clone()).unwrap();
    }
    let bare = copy_records(m, &lower, bare, false);
    let err = refused(&bare);
    assert!(
        err.contains("C4") && err.contains("normalisation"),
        "C4 (admission) plant: {err}"
    );
    // C4, the key windows: no store that reaches the step can hold a key outside a window (the store refuses it at
    // `add`, and reading a store file goes through `add`), so the step's own key check (check_bstar_keys on the
    // skeleton) re-checks what the store guarantees. Planted (i) through the API: an auxiliary bookkeeping-B entry with
    // the key (0, 0), outside (r, -k), 1 <= k <= 1; (ii) in a NATIVE store file: hatDelta1 with the key (2, 0), outside
    // (n, 0), n <= T - L = 1. Both refused by the window rule, by name.
    let mut aux = StoreEntry::new(
        "Xaux1",
        1,
        feynkit_renorm::store::Role::Breaking,
        [((0u32, 0i32), hlf.clone())],
        "planted: an auxiliary entry with a key outside its window",
    )
    .unwrap();
    aux.bookkeeping = Bookkeeping::B;
    aux.vertex = false;
    let mut plant = OrderStore::new(lower.model(), lower.target()).unwrap();
    let err = plant.add(aux).unwrap_err().to_string();
    assert!(
        err.contains("Xaux1") && err.contains("outside the window"),
        "C4 (API) plant: {err}"
    );
    let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    let hd = doc["entries"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|e| e["name"] == "hatDelta1")
        .unwrap();
    let v = hd["laurent"]["0"].clone();
    hd["laurent"]["2,0"] = v;
    let err = OrderStore::from_native_json(m, &serde_json::to_string(&doc).unwrap())
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("hatDelta1") && err.contains("outside the window"),
        "C4 (file) plant: {err}"
    );

    // the model admission: the model written from the lower store against itself, then a planted copy; each
    // component model with its publication receipt
    let (written, receipt) = {
        let sub = feynkit_renorm::writer::full_store(m, &lower).unwrap();
        let opts = feynkit_renorm::writer::index_rules::layout_options(m, "component").unwrap();
        published(
            &feynkit_renorm::writer::insertion_model(m, &sub, &opts).unwrap(),
            "admission_c4",
        )
    };
    let ok = admit_run_model(m, &lower, &written, &written, Some(&receipt), &w0())
        .unwrap_or_else(|e| panic!("model admission: {e}"));
    assert_eq!(ok["A"]["failures"], 0);
    // The admission itself refuses a component model without its receipt that is no pinned file, before anything is
    // written or compared
    let err = admit_run_model(m, &lower, &written, &written, None, &w0()).unwrap_err();
    assert!(err.starts_with("ReceiptMissing"), "{err}");
    assert!(ok["A"]["comparisons"].as_u64().unwrap() > 0, "{ok}");
    let mut doc: serde_json::Value = serde_json::from_str(&written).unwrap();
    let coupling = doc["couplings"]
        .as_array_mut()
        .expect("couplings")
        .iter_mut()
        .find(|c| {
            c["expression"]
                .as_str()
                .is_some_and(|v| !v.trim().is_empty() && v.trim() != "0")
        })
        .expect("a coupling with an expression");
    let v = coupling["expression"].as_str().unwrap().to_owned();
    coupling["expression"] = serde_json::Value::from(format!("2*({v})"));
    let planted = serde_json::to_string(&doc).unwrap();
    let err = admit_run_model(
        m,
        &lower,
        &planted,
        &planted,
        Some(&forged(&receipt, &planted)),
        &w0(),
    )
    .unwrap_err();
    assert!(err.starts_with("ForeignModel (A)"), "model plant: {err}");

    // (A) in the companion family, every group recorded and verified; the comparison model's writer
    // certificate bound to the text compared
    assert_eq!(
        ok["A"]["family"].as_array().map(Vec::len),
        Some(2),
        "{}",
        ok["A"]
    );
    assert!(
        ok["A"]["groups_certified"].as_u64().unwrap() > 0,
        "{}",
        ok["A"]
    );
    assert_eq!(
        ok["A"]["writer"]["result_sha256"].as_str(),
        Some(feynkit_renorm::certificate::sha256_hex(written.as_bytes()).as_str())
    );
    // PLANT: ONE SHARED CANDIDATE OMISSION, otherwise equal models. A candidate the writer decided non-zero and kept
    // is dropped without a decision in EVERY writing (the published model's and the admission's comparison model's:
    // the same writer, the same plant): the published writing refuses, and the admission refuses even given two
    // equal (honest) texts, because its own writing's gate finds the candidate unaccounted for.
    let sub = feynkit_renorm::writer::full_store(m, &lower).unwrap();
    let opts = feynkit_renorm::writer::index_rules::layout_options(m, "component").unwrap();
    let honest = feynkit_renorm::writer::insertion_model(m, &sub, &opts).unwrap();
    let kept = honest
        .certificate
        .records
        .iter()
        .find(|c| {
            c.identity.boundary == feynkit_renorm::certificate::Boundary::WriterNonzero
                && c.verdict == feynkit_renorm::certificate::Verdict::Fails
        })
        .expect("a kept candidate with its record")
        .identity
        .clone();
    feynkit_renorm::certificate::plant_skip(kept);
    let err = feynkit_renorm::writer::insertion_model(m, &sub, &opts)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("UnaccountedDecision"),
        "the published writing: {err}"
    );
    let err = admit_run_model(m, &lower, &written, &written, Some(&receipt), &w0()).unwrap_err();
    assert!(
        err.starts_with("ModelAdmission: writer: certificate: UnaccountedDecision"),
        "the shared omission: {err}"
    );
    feynkit_renorm::certificate::plant_clear();
    admit_run_model(m, &lower, &written, &written, Some(&receipt), &w0())
        .expect("the unplanted admission passes again");
}

/// The admission binds the component model's FINAL bytes by their publication receipt. The honest publication is
/// admitted and its receipt reported. PLANTS: the same values in other bytes (a trailing newline: M13 (A) alone would
/// admit them, as the forged receipt naming them shows) refused `ReceiptMismatch`; a receipt whose invocation used a
/// producers' field outside the admission's; a receipt of no component file; a component file made by a library step
/// instead of from the gated text.
#[test]
fn the_admission_binds_the_published_bytes_by_their_receipt() {
    use feynkit_renorm::certificate::sha256_hex;
    feynkit_renorm::certificate::set_producer_fields(&w0());
    let case = Case {
        model: chiral_qed(),
    };
    let m = &case.model;
    let (lower, _) = case.order1();
    let (written, receipt) = {
        let sub = feynkit_renorm::writer::full_store(m, &lower).unwrap();
        let opts = feynkit_renorm::writer::index_rules::layout_options(m, "component").unwrap();
        published(
            &feynkit_renorm::writer::insertion_model(m, &sub, &opts).unwrap(),
            "admission_honest",
        )
    };
    let ok = admit_run_model(m, &lower, &written, &written, Some(&receipt), &w0())
        .unwrap_or_else(|e| panic!("the honest publication: {e}"));
    assert_eq!(ok["receipt"]["sha256"], sha256_hex(receipt.as_bytes()));
    assert_eq!(
        ok["receipt"]["file"]["sha256"],
        sha256_hex(written.as_bytes())
    );
    assert_eq!(
        ok["receipt"]["same_composition_as_the_comparison_writing"],
        true
    );
    assert!(
        ok["pin"].is_null(),
        "a receipt's admission states no pin"
    );
    // (a) the same values in other bytes
    let other = format!("{written}\n");
    let err = admit_run_model(m, &lower, &other, &other, Some(&receipt), &w0()).unwrap_err();
    assert!(
        err.starts_with("ModelAdmission (receipt): ReceiptMismatch"),
        "(a) other bytes under the honest receipt: {err}"
    );
    admit_run_model(
        m,
        &lower,
        &other,
        &other,
        Some(&forged(&receipt, &other)),
        &w0(),
    )
    .expect("(a) the values are equal: only the receipt tells the bytes apart");
    // (b) the publication's decisions in a field outside the admission's
    let mut v: serde_json::Value = serde_json::from_str(&receipt).unwrap();
    v["invocation"]["producer_fields"]
        .as_array_mut()
        .unwrap()
        .push(12.into());
    let err =
        admit_run_model(m, &lower, &written, &written, Some(&v.to_string()), &w0()).unwrap_err();
    assert!(
        err.starts_with(
            "ModelAdmission (receipt): the publication's decisions used the producers' field 12"
        ),
        "(b): {err}"
    );
    // (c) no component file in the receipt
    let mut v: serde_json::Value = serde_json::from_str(&receipt).unwrap();
    v["files"][0]["form"] = "physical".into();
    let err =
        admit_run_model(m, &lower, &written, &written, Some(&v.to_string()), &w0()).unwrap_err();
    assert!(
        err.contains("ReceiptRefused: 0 files of the form component"),
        "(c): {err}"
    );
    // (d) a component file made by a library step
    let mut v: serde_json::Value = serde_json::from_str(&receipt).unwrap();
    v["files"][0]["made_by"] = "finish(basis)".into();
    let err =
        admit_run_model(m, &lower, &written, &written, Some(&v.to_string()), &w0()).unwrap_err();
    assert!(
        err.contains("not published from the writer's gated text itself"),
        "(d): {err}"
    );
}

/// C3 is a check of the closing call: the construction with one key (all of `-[T]_(eps^-1)` in the untagged key (0,
/// 1)) has a physical untagged pole on `X gh_X` and is refused by C3 by name; the split construction closes with C3
/// among its checks.
#[test]
fn the_closing_call_refuses_a_physical_untagged_pole_by_c3() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let case = Case {
        model: chiral_qed(),
    };
    let (lower, _) = case.order1();
    let (old, _) = case.order2_data_split(&lower, false);
    let err = case.order2(&lower, &old).map(|_| ()).unwrap_err();
    assert!(
        err.contains("C3 fails on") && err.contains("gh_X") && err.contains("P c1[0, 1]"),
        "{err}"
    );
    let (d, _) = case.order2_data(&lower);
    let s = case.order2(&lower, &d).unwrap_or_else(|e| panic!("{e}"));
    assert!(
        s.order
            .checks
            .iter()
            .any(|c| c.contains("C3, P c1[0, k] = 0")),
        "{:?}",
        s.order.checks
    );
}

/// A ghost-number-1 functional of order 2 that is NOT b-closed: the first breaking-basis element (times its first
/// coupling monomial) that [`wess_zumino_check`] refuses on its own, returned with its name, which the test PINS. A
/// choice by the symbolic image alone is not enough: `N3[X gh_X]` has a symbolically non-zero four-dimensional `b`
/// image that is zero by value (RUN), and D-4 rightly does not refuse it.
fn not_closed(ctx: &OrderContext) -> (String, LocalFunctional) {
    let n = ctx.n().unwrap();
    n.elements
        .iter()
        .filter_map(|e| {
            let mono = ctx.support(&e.functional).unwrap().first()?.clone();
            let c = ctx
                .space
                .expression(&[(mono, GaussianRational::real(rational("1")))].into());
            let y = scale(ctx.model, &e.functional, &c);
            wess_zumino_check(ctx, &y)
                .is_err()
                .then(|| (e.name.clone(), y))
        })
        .next()
        .expect("a breaking element with b P Y != 0")
}

/// The closing call computes `b P X_2` before the restoring solve. The corrected construction (`X_2 = -c b(Q_k)`)
/// closes with D-4 among its checks and the check passes on the solve's own `X_2`; the FAILING CONTROL adds a
/// non-closed ghost-number-1 functional `Y` to `c1[1, 1]` (so to `X_2` only): refused by D-4 by name, directly and
/// through the closing call (no store).
#[test]
fn the_closing_call_computes_b_x2_and_refuses_a_breaking_that_is_not_closed() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let case = Case {
        model: chiral_qed(),
    };
    let (lower, _) = case.order1();
    let (d, _) = case.order2_data(&lower);
    let s = case.order2(&lower, &d).unwrap_or_else(|e| panic!("{e}"));
    assert!(
        s.order
            .checks
            .iter()
            .any(|c| c.contains("D-4, b P X_2 = 0")),
        "{:?}",
        s.order.checks
    );
    let c2 = ctx_of(&case.model, 2);
    let passed = wess_zumino_check(&c2, &s.restoring.breaking).unwrap();
    eprintln!(
        "D-4 control, not refused: b P X_2 on the synthetic X_2: {} ghost-number-2 classes, each decided zero",
        passed.len()
    );
    let (name, y) = not_closed(&c2);
    eprintln!("D-4 plant: the breaking element {name} (refused by D-4 on its own; pinned)");
    assert_eq!(
        name, D4_ELEMENT,
        "the pinned element of the failing control"
    );
    let planted_x = sum(&[&s.restoring.breaking, &y]);
    let e = wess_zumino_check(&c2, &planted_x).unwrap_err().to_string();
    assert!(
        e.contains("order 2: D-4 fails on") && e.contains("b P X_2 != 0"),
        "{e}"
    );
    let (planted, _) = case.order2_data_planted(&lower, true, &y);
    let err = case.order2(&lower, &planted).map(|_| ()).unwrap_err();
    assert!(
        err.contains("order 2: D-4 fails on"),
        "through the closing call: {err}"
    );
    eprintln!("D-4 plant refused: {err}");
}

/// The breaking element of the D-4 failing control (pinned by name).
const D4_ELEMENT: &str = "N5[X X gh_X]";

/// The independent repeat: the synthetic order 2 closed under the default seed and primes and under ANOTHER SEED
/// (`OrderContext::seed`) at the one admitted prime offset: the two stores are equal on every coefficient by the
/// store comparison; whether they are also byte-equal is printed (and asserted: the stores carry no seed or prime,
/// and their coefficients are exact rationals). The repeat at ANOTHER PRIME SET (`OrderContext::prime_offset` 2, 10,
/// `usize::MAX`) is refused by name before any window is built: by the context's prime, by the reconstruction, and
/// through the solve.
#[test]
fn the_synthetic_order_two_closes_alike_under_another_seed_and_another_prime_set_is_refused() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let case = Case {
        model: chiral_qed(),
    };
    let m = &case.model;
    let (lower, _) = case.order1();
    let (d, _) = case.order2_data(&lower);
    let s0 = case
        .order2(&lower, &d)
        .unwrap_or_else(|e| panic!("default: {e}"));
    let mut c2 = ctx_of(m, 2);
    c2.seed = 7919;
    let all = ClassSelection::Enumeration;
    // Another prime set is refused before any window is built (2, 10 and usize::MAX)
    for k in [2, 10, usize::MAX] {
        let mut c3 = ctx_of(m, 2);
        c3.prime_offset = k;
        let e = c3.prime(0).map(|f| f.p()).unwrap_err().to_string();
        assert!(e.contains("UnsupportedPrimeOffset"), "{k}: {e}");
        let e = feynkit_renorm::params::reconstruct(
            |_, _, _| Ok(Vec::new()),
            &[],
            &c3.space,
            false,
            1,
            c3.seed,
            k,
            3,
        )
        .map(|_| ())
        .unwrap_err()
        .to_string();
        assert!(e.contains("UnsupportedPrimeOffset"), "{k}: {e}");
        if k == 10 {
            let e = solve_order(&c3, &d, [&all, &all], &lower, 2)
                .map(|_| ())
                .unwrap_err();
            assert!(e.contains("UnsupportedPrimeOffset"), "{k}: {e}");
        }
    }
    let s1 = solve_order(&c2, &d, [&all, &all], &lower, 2)
        .unwrap_or_else(|e| panic!("seed 7919, offset 0: {e}"));
    let cmp =
        feynkit_renorm::mu_ladder::order1::compare_stores(m, &s0.order.store, &s1.order.store)
            .unwrap();
    assert_eq!(cmp["pass"], true, "{cmp}");
    assert!(cmp["differ"].as_array().is_some_and(Vec::is_empty), "{cmp}");
    assert!(
        cmp["undecided"].as_array().is_some_and(Vec::is_empty),
        "{cmp}"
    );
    let (b0, b1) = (
        s0.order.store.to_native_json().unwrap(),
        s1.order.store.to_native_json().unwrap(),
    );
    let first_difference = b0.lines().zip(b1.lines()).position(|(x, y)| x != y);
    eprintln!(
        "seed/prime repeat: {} coefficients equal by value; byte-equal stores: {} (first differing line: {first_difference:?})",
        cmp["equal"],
        b0 == b1
    );
    assert_eq!(
        b0, b1,
        "the stores differ in bytes (first differing line {first_difference:?})"
    );
}

/// C3 at the LOWER order: at order 1 of a target-2 run the pole identity has the one key `c1[0, 1]`, so the physical
/// part of the order-1 tree pole `[T]_(eps^-1) = [b_d deltaS^(1)]_(eps^-1)` lands in the untagged pole. The
/// simpler construction (`deltaS^(1) = -F`, `F` the first element with a non-zero `b_d` image: `X_X_b1`,
/// whose four-dimensional image is not zero) is refused by C3 by name on the branch `L < T`; the corrected construction
/// (`F` with a purely evanescent `b_d` image, `graded_ghost0_where`) closes with C3 among its checks.
#[test]
fn the_lower_order_refuses_a_physical_untagged_pole_by_c3() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let case = Case {
        model: chiral_qed(),
    };
    let c1 = ctx_of(&case.model, 1);
    let old = graded_ghost0(&c1, 0);
    let err = case.order1_try(&old, None).map(|_| ()).unwrap_err();
    assert!(
        err.contains("order 1: C3 fails on") && err.contains("gh_X") && err.contains("P c1[0, 1]"),
        "{err}"
    );
    eprintln!("C3 on the lower order, the old construction refused: {err}");
    let f = graded_ghost0_where(&c1, |_| true)
        .expect("a ghost-0 element with a purely evanescent b_d image");
    let s = case.order1_try(&f, None).unwrap_or_else(|e| panic!("{e}"));
    assert!(
        s.order
            .checks
            .iter()
            .any(|c| c.contains("C3, P c1[0, k] = 0") && c.contains("(L < T)")),
        "{:?}",
        s.order.checks
    );
}

/// A lower store with a SOURCE-dependent counterterm (`DeltaS^(1)` on a class with the source `src_X`) closes order 2
/// through `solve_order` with C6, C10 (b), C4. The order-1 data must have no physical untagged pole, so `deltaS^(1)`
/// has a purely evanescent `b_d` image; on every such lower store tried in chiral QED (the two evanescent source
/// elements as `deltaS^(1)`, and `DeltaS^(1)` on a source class) `[S_q(C)]^(2)` is ZERO at eps^-2..eps^0: it is
/// computed and printed, not asserted non-zero; and the lower store's `deltaS1` doubled with the order-2 data held
/// fixed, refused by name through that insertion, is ADMITTED here (`deltaS1` enters the order-2 identities only
/// through it): printed, the refusal asserted only when it comes.
#[test]
fn a_source_dependent_lower_counterterm_closes_order_two() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/order_two_synthetic.rs:a_source_dependent_lower_counterterm_closes_order_two",
        || {
            a_source_dependent_lower_counterterm_closes_order_two_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `a_source_dependent_lower_counterterm_closes_order_two`, inside its not-carried scope (a
/// non-closing entry).
fn a_source_dependent_lower_counterterm_closes_order_two_body() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let case = Case {
        model: chiral_qed(),
    };
    let m = &case.model;
    let c1 = ctx_of(m, 1);
    let is_source = |c: &[String]| {
        c.iter()
            .any(|x| m.fields().field(x).map(|i| i.is_source()).unwrap_or(false))
    };
    // deltaS^(1) must have a purely evanescent b_d image, and the evanescent source elements of chiral QED have no
    // quadratic insertion (RUN: gh_X_src_X_e1, X_gh_X_src_X_e1, both zero at eps^-2..eps^0); the source dependence
    // enters through DeltaS^(1) instead: X_1 = -c b(Q_k) with Q_k a counterterm element on a class with a source leg,
    // so DeltaS^(1) = c Q_k
    let zeroed = |s0: &OrderStore, n: &str| {
        with_entry(m, s0, n, |e| {
            let mut x = e.clone();
            for v in x.laurent.values_mut() {
                *v = LocalFunctional::default();
            }
            x
        })
    };
    let f = graded_ghost0_where(&c1, |_| true)
        .expect("a ghost-0 element with a purely evanescent b_d image");
    let x = restorable_where(&c1, |classes| {
        classes
            .iter()
            .any(|c| is_source(c) && c.iter().any(|f| f == "src_X"))
    })
    .expect("a counterterm element with a source leg and a b image");
    let s1 = case
        .order1_try(&f, Some(&x))
        .unwrap_or_else(|e| panic!("order 1 with a source-dependent DeltaS^(1): {e}"));
    let lower = s1.order.store;
    let (d, g) = case.order2_data(&lower);
    let c2 = ctx_of(m, 2);
    let sing2 = BTreeMap::from([(1u32, neg(m, &g)), (2u32, LocalFunctional::default())]);
    let with = tree_series(m, &c2.brst, 2, &lower, Some(&sing2), None, 0).unwrap();
    let bare = zeroed(&zeroed(&lower, "deltaS1"), "DeltaS1");
    let without = tree_series(m, &c2.brst, 2, &bare, Some(&sing2), None, 0).unwrap();
    let differs: Vec<i32> = (-2..=0)
        .filter(|e| !equal_value(m, &with.get(*e).unwrap(), &without.get(*e).unwrap()))
        .collect();
    // RUN: zero at eps^-2..eps^0 on this C3-valid lower store (the report says so); printed, not asserted
    eprintln!(
        "[S_q(C)]^(2) non-zero at eps^{differs:?} (DeltaS^(1) on a source class; not refused)"
    );
    let s = case
        .order2(&lower, &d)
        .unwrap_or_else(|e| panic!("order 2 on the source-dependent lower store: {e}"));
    for c in ["C6", "C10 (b)", "C4 (key windows)"] {
        assert!(
            s.order.checks.iter().any(|x| x == c),
            "check {c}: {:?}",
            s.order.checks
        );
    }
    let plant = with_entry(m, &lower, "deltaS1", |e| {
        let mut x = e.clone();
        for v in x.laurent.values_mut() {
            *v = scale(m, v, &Atom::num(2));
        }
        x
    });
    // RUN: ADMITTED on this lower store (deltaS1 enters the order-2 identities only through [S_q(C)]^(2),
    // zero here; the report says so); printed, the refusal asserted only when it comes
    match case.order2(&plant, &d) {
        Ok(_) => eprintln!(
            "deltaS1 doubled: admitted at order 2 ([S_q(C)]^(2) zero on this lower store; not refused)"
        ),
        Err(err) => {
            eprintln!("deltaS1 doubled: {err}");
            assert!(
                err.contains("pole identity")
                    || err.contains("not b-exact")
                    || err.contains("C10 (b)")
                    || err.contains("C6"),
                "deltaS1 plant: {err}"
            );
        }
    }
}

/// The synthetic door carries no provenance forward. Every store `solve_order` returns is stamped synthetic and not
/// final, whatever its lower store said: here a lower store relabelled final (as a run's would be) closes order 2,
/// and the order-2 store says synthetic, not final.
#[test]
fn the_synthetic_door_stamps_every_store_it_returns_as_synthetic() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    use feynkit_renorm::mu_ladder::order_l::SYNTHETIC_STORE;
    let case = Case {
        model: chiral_qed(),
    };
    let stamp = serde_json::json!({"final": false, "synthetic": true, "note": SYNTHETIC_STORE});
    let (mut lower, _) = case.order1();
    assert_eq!(
        lower.provenance(),
        Some(&stamp),
        "the order-1 store of the synthetic door"
    );
    // the lower store relabelled as a run's final store: nothing of that label reaches the order-2 store
    lower.set_provenance(serde_json::json!({"final": true, "lower_store_binding": "gate verdict", "note": "a label"}));
    let (d, _) = case.order2_data(&lower);
    let s = case
        .order2(&lower, &d)
        .unwrap_or_else(|e| panic!("order 2: {e}"));
    assert_eq!(
        s.order.store.provenance(),
        Some(&stamp),
        "the order-2 store of the synthetic door"
    );
    let text = s.order.store.to_native_json().unwrap();
    assert!(
        text.contains(SYNTHETIC_STORE) && !text.contains("a label"),
        "{}",
        &text[..text.len().min(600)]
    );
}

/// TWO PUBLIC CALLS of the model admission (M13, `order_l::admit_run_model`) with DIFFERENT producers' windows on
/// ONE lower store, INTERLEAVED: the second runs completely, and moves the process's declaration to its window,
/// between the first call's declaration and its writer and M13 (the qualification hook
/// `certificate::plant_after_declaration`, taken by the first call's binding). Each call's writer invocation and its
/// admission report carry its OWN window.
#[test]
fn two_admissions_with_different_windows_interleaved_keep_their_own_producers() {
    use feynkit_renorm::certificate::{self, engine_and_fit_window};
    use std::sync::mpsc::channel;
    use std::time::Duration;
    certificate::set_producer_fields(&w0());
    let case = Case {
        model: chiral_qed(),
    };
    let m = &case.model;
    let (lower, _) = case.order1();
    let (written, receipt) = {
        let sub = feynkit_renorm::writer::full_store(m, &lower).unwrap();
        let opts = feynkit_renorm::writer::index_rules::layout_options(m, "component").unwrap();
        published(
            &feynkit_renorm::writer::insertion_model(m, &sub, &opts).unwrap(),
            "interleaved_windows",
        )
    };
    // the second window as a TEST declaration (production admits offset 0 only), sorted and deduplicated, as the
    // fits' window at offset 10 was
    let (wa, wb) = (engine_and_fit_window(0).unwrap(), {
        let mut w: Vec<u64> = feynkit_renorm::exact::PrimeSequence::standard()
            .take(18)
            .enumerate()
            .filter(|(i, _)| *i < 8 || *i >= 10)
            .map(|(_, f)| f.p())
            .collect();
        w.sort_unstable();
        w.dedup();
        w
    });
    assert_ne!(wa, wb);
    let (declared_tx, declared_rx) = channel::<()>();
    let (done_tx, done_rx) = channel::<()>();
    certificate::plant_after_declaration(Box::new(move || {
        declared_tx.send(()).expect("the second call waits");
        done_rx
            .recv_timeout(Duration::from_secs(1800))
            .expect("the second call finished");
    }));
    let (lower, written, receipt, wa, wb) = (
        &lower,
        written.as_str(),
        receipt.as_str(),
        wa.as_slice(),
        wb.as_slice(),
    );
    let (a, b) = std::thread::scope(|s| {
        let second = s.spawn(move || {
            declared_rx
                .recv_timeout(Duration::from_secs(1800))
                .expect("the first call declared its window");
            // the process's declaration moved to the second window too (the old path's global setter)
            certificate::set_producer_fields(wb);
            let r = admit_run_model(m, lower, written, written, Some(receipt), wb);
            done_tx.send(()).expect("the first call waits");
            r
        });
        let first = s.spawn(move || admit_run_model(m, lower, written, written, Some(receipt), wa));
        (first.join().unwrap(), second.join().unwrap())
    });
    certificate::plant_clear();
    let a = a.unwrap_or_else(|e| panic!("the first call: {e}"));
    let b = b.unwrap_or_else(|e| panic!("the second call: {e}"));
    assert_eq!(
        a["producer_fields"],
        serde_json::json!(wa),
        "the first call's report"
    );
    assert_eq!(
        a["A"]["writer"]["producer_fields"],
        serde_json::json!(wa),
        "the first call's writer"
    );
    assert_eq!(
        b["producer_fields"],
        serde_json::json!(wb),
        "the second call's report"
    );
    assert_eq!(
        b["A"]["writer"]["producer_fields"],
        serde_json::json!(wb),
        "the second call's writer"
    );
    // both admitted the same model by the same records' count; only the producers differ
    assert_eq!(a["A"]["comparisons"], b["A"]["comparisons"]);
    assert_eq!(a["A"]["groups_certified"], b["A"]["groups_certified"]);
}

/// PLANT THROUGH PRODUCTION: the model admission's one certified entry (`order_l::M13_SCOPE`: D = 4, 6, 8, seeds 1,
/// 2, the union of all groups), reached by the run admission, compares by value a group that only the run's
/// component model has: a copy of the first rule under a new operator, its one coupling the rational literal `1` (a
/// SUPPORTED expression: no syntax refusal can stand in for the comparison), against the written model's absent
/// group (0): REFUSED `ForeignModel (A)` naming that group. Controls: the honest publication and the same copy with
/// the literal `0` (equal by value) are admitted.
#[test]
fn the_one_m13_entry_refuses_1_against_0_on_a_supported_expression_through_production() {
    feynkit_renorm::certificate::set_producer_fields(&w0());
    let case = Case {
        model: chiral_qed(),
    };
    let m = &case.model;
    let (lower, _) = case.order1();
    let (written, receipt) = {
        let sub = feynkit_renorm::writer::full_store(m, &lower).unwrap();
        let opts = feynkit_renorm::writer::index_rules::layout_options(m, "component").unwrap();
        published(
            &feynkit_renorm::writer::insertion_model(m, &sub, &opts).unwrap(),
            "m13_honest",
        )
    };
    admit_run_model(m, &lower, &written, &written, Some(&receipt), &w0())
        .unwrap_or_else(|e| panic!("the honest publication: {e}"));
    // the component model with one group more, its value the literal `value` times one (colour, Lorentz) cell of the
    // first rule
    let planted = |value: &str| -> String {
        let mut v: serde_json::Value = serde_json::from_str(&written).expect("the written model");
        let mut rule = v["vertex_rules"][0].clone();
        let (i, j) = rule["couplings"]
            .as_array()
            .unwrap()
            .iter()
            .enumerate()
            .find_map(|(i, row)| {
                row.as_array()
                    .unwrap()
                    .iter()
                    .position(|g| g.as_str().is_some_and(|g| !g.is_empty()))
                    .map(|j| (i, j))
            })
            .expect("a coupling of the first rule");
        for (r, row) in rule["couplings"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .enumerate()
        {
            for (c, g) in row.as_array_mut().unwrap().iter_mut().enumerate() {
                *g = if (r, c) == (i, j) {
                    "GC_r85".into()
                } else {
                    serde_json::Value::Null
                };
            }
        }
        rule["name"] = "V_r85".into();
        rule["operator"] = "r85_plant".into();
        v["vertex_rules"].as_array_mut().unwrap().push(rule);
        let mut gc = v["couplings"][0].clone();
        gc["name"] = "GC_r85".into();
        gc["expression"] = value.into();
        if let Some(o) = gc.as_object_mut() {
            o.remove("laurent");
        }
        v["couplings"].as_array_mut().unwrap().push(gc);
        serde_json::to_string(&v).unwrap()
    };
    let one = planted("1");
    match admit_run_model(m, &lower, &one, &one, Some(&forged(&receipt, &one)), &w0()) {
        Ok(_) => panic!(
            "M13 (A) ADMITTED a component model with a group of value 1 that the written model does not have (0)"
        ),
        Err(e) => assert!(
            e.starts_with("ForeignModel (A)") && e.contains("\"r85_plant\""),
            "1 against 0: {e}"
        ),
    }
    let zero = planted("0");
    admit_run_model(
        m,
        &lower,
        &zero,
        &zero,
        Some(&forged(&receipt, &zero)),
        &w0(),
    )
    .unwrap_or_else(|e| panic!("the copy with the value 0 is equal by value: {e}"));
}
