//! The zero decision of the port on every route:
//!
//! - A Lorentz `delta` is the full metric in the evaluator and is counted
//!   like `g` by rule 1 (its trace as `d`); a head that carries a Lorentz label
//!   and has no counting rule is refused by the count and by the evaluator (one
//!   list, `functional::lorentz_heads`). Eight non-zero objects with such a head
//!   are decided NOT zero on every route: `orders::certified_zero`,
//!   `baction::certified_zero`, `brst::vanishes`, `brst::prune`, and with a size
//!   refusal of the exact reduction planted.
//! - One function evaluates a functional to decide a zero
//!   (`orders::recorded_zero_decision`); a source scan fails on a second one;
//!   a construction (pruning) keeps an object whose decision refused and
//!   records it.
//! - The order loop refuses a decision the dimensions took alone; a
//!   disagreement of the two primes is refused by name.
//! - the class-list guard refuses a class listed twice; the order step's entry
//!   runs it and records every omitted class with its reason.

use feynkit_renorm::{
    baction, brst,
    dirac_basis::with_state_limit,
    exact::PrimeField,
    fields::Space,
    functional::{Density, LocalFunctional, LorentzCount, Occurrence, fresh, heads, lorentz_heads},
    order_loop::check_selection,
    orders::{self, ClassSelection, TermBound},
    spec::Model,
    tree_side::TreeSeries,
};
use symbolica::atom::{Atom, AtomCore};

fn lor() -> Atom {
    fresh(&Space::Lorentz)
}

fn mono(model: &Model, c: Atom, occ: Vec<Occurrence>) -> LocalFunctional {
    LocalFunctional::integrate(Density::monomial(model.fields(), c.expand(), occ).unwrap()).unwrap()
}

fn bb(a: &Atom, b: &Atom) -> Vec<Occurrence> {
    vec![
        Occurrence::new("B", vec![a.clone()]),
        Occurrence::new("B", vec![b.clone()]),
    ]
}

fn bbd(a: &Atom, b: &Atom, m: Vec<Atom>, n: Vec<Atom>) -> Vec<Occurrence> {
    vec![
        Occurrence::new("B", vec![a.clone()]).with_derivatives(m),
        Occurrence::new("B", vec![b.clone()]).with_derivatives(n),
    ]
}

/// Eight objects X1, X1', X2, X3, X4, X5, X6, X14 (non-zero; each
/// written with a Lorentz `delta`), by name.
fn hidden_delta_objects(model: &Model) -> Vec<(&'static str, LocalFunctional)> {
    let f = model.fields();
    let h = heads();
    let d = Atom::var(h.d);
    let dm = |z: i64| &d - Atom::num(z);
    let (a, b, c) = (lor(), lor(), lor());
    let dg = |x: &Atom, y: &Atom| h.delta.call((x, y)) - h.gbar.call((x, y));
    let (m1, m2, m3) = (lor(), lor(), lor());
    let tr = |m: &Atom| h.delta.call((m, m));
    let (m, n) = (lor(), lor());
    let adj = f
        .field("G")
        .unwrap()
        .slots
        .iter()
        .find(|s| !matches!(s.space, Space::Lorentz))
        .unwrap()
        .space
        .clone();
    let (x, y) = (fresh(&adj), fresh(&adj));
    let gslots = |l: &Atom, col: &Atom| {
        if matches!(f.field("G").unwrap().slots[0].space, Space::Lorentz) {
            vec![l.clone(), col.clone()]
        } else {
            vec![col.clone(), l.clone()]
        }
    };
    let (c2, e2) = (lor(), lor());
    vec![
        ("X1", mono(model, dm(6) * dm(8) * dg(&a, &b), bb(&a, &b))),
        (
            "X1'",
            mono(
                model,
                dm(6) * dm(8) * dm(10) * dm(12) * dg(&a, &b),
                bb(&a, &b),
            ),
        ),
        (
            "X2",
            mono(
                model,
                (tr(&m1) - Atom::num(4))
                    * (tr(&m2) - Atom::num(6))
                    * (tr(&m3) - Atom::num(8))
                    * h.gbar.call((&a, &b)),
                bb(&a, &b),
            ),
        ),
        (
            "X3",
            mono(
                model,
                dm(6) * dm(8) * dg(&m, &n) * h.gbar.call((&a, &b)),
                bbd(&a, &b, vec![m.clone()], vec![n.clone()]),
            ),
        ),
        (
            "X4",
            mono(
                model,
                dm(6) * dm(8) * dg(&m, &b) * h.gbar.call((&a, &c)),
                bbd(&a, &b, vec![m.clone()], vec![c.clone()]),
            ),
        ),
        (
            "X5",
            mono(
                model,
                dm(6) * dm(8) * h.delta.call((&x, &y)) * dg(&a, &b),
                vec![
                    Occurrence::new("G", gslots(&a, &x)),
                    Occurrence::new("G", gslots(&b, &y)),
                ],
            ),
        ),
        (
            "X6",
            mono(
                model,
                dm(6) * dm(8) * (h.delta.call((&a, &c)) + h.gbar.call((&a, &c))) * dg(&c, &b),
                bb(&a, &b),
            ),
        ),
        (
            "X14",
            mono(
                model,
                dm(6) * dm(8) * dm(10) * dg(&a, &b) * dg(&c2, &e2),
                bbd(&a, &b, vec![c2.clone()], vec![e2.clone()]),
            ),
        ),
    ]
}

/// The controls X7 (a Lorentz `delta` projected away by barred
/// gammas: truly zero) and X8 (spinor traces: zero in the scheme's
/// normalisation).
fn true_zeros(model: &Model) -> Vec<(&'static str, LocalFunctional)> {
    let h = heads();
    let d = Atom::var(h.d);
    let dm = |z: i64| &d - Atom::num(z);
    let (a, b, m, n) = (lor(), lor(), lor(), lor());
    let (s1, s2) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let (s3, s4, s5) = (
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
    );
    let st = |s: &Atom| h.delta.call((s, s));
    vec![
        (
            "X7",
            mono(
                model,
                dm(6)
                    * dm(8)
                    * h.gammabar.call((&m, &s1, &s2))
                    * h.gammabar.call((&n, &s2, &s1))
                    * (h.delta.call((&m, &n)) - h.gbar.call((&m, &n)))
                    * h.gbar.call((&a, &b)),
                bb(&a, &b),
            ),
        ),
        (
            "X8",
            mono(
                model,
                (st(&s3) - Atom::num(4))
                    * (st(&s4) - Atom::num(8))
                    * (st(&s5) - Atom::num(16))
                    * h.gbar.call((&a, &b)),
                bb(&a, &b),
            ),
        ),
    ]
}

fn classes(model: &Model, f: &LocalFunctional) -> usize {
    f.leg_classes(model.fields()).unwrap().len()
}

/// Every object is counted with a hatted object, decided in dimensions that see
/// it, and decided NOT zero on every route, also with a size refusal of the
/// exact reduction planted; the truly zero controls stay zero.
#[test]
fn a_lorentz_delta_is_counted_and_never_decided_zero_on_any_route() {
    let model = Model::builtin("sm_one_family").unwrap();
    for (name, f) in hidden_delta_objects(&model) {
        let b = TermBound::of_functional(&f).unwrap();
        assert!(b.hatted, "{name}: {b:?}");
        let dims = orders::zero_decision_dimensions(&f).unwrap().0;
        assert!(dims.iter().any(|d| *d >= 10), "{name}: {dims:?}");
        let d = orders::certified_zero(&model, &f).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(d.agreed(), Some(false), "{name}: {}", d.record());
        let d = baction::certified_zero(&model, &f).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(d.agreed(), Some(false), "{name}: {}", d.record());
        assert!(!brst::vanishes(&model, &f).unwrap(), "{name}");
        let pruned = brst::prune(&model, &f).unwrap();
        assert_eq!(classes(&model, &pruned), classes(&model, &f), "{name}");
        // the size refusal of the exact reduction planted: the dimensions see a non-zero value, so
        // DimensionsAfterRefusal is never `zero: true` here
        let planted = with_state_limit(0, || orders::certified_zero(&model, &f));
        assert!(
            !matches!(&planted, Ok(d) if d.zero()),
            "{name}: {planted:?}"
        );
        let planted = with_state_limit(0, || brst::prune(&model, &f)).unwrap();
        assert_eq!(classes(&model, &planted), classes(&model, &f), "{name}");
    }
    for (name, f) in true_zeros(&model) {
        let d = orders::certified_zero(&model, &f).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(d.agreed(), Some(true), "{name}: {}", d.record());
        assert!(brst::vanishes(&model, &f).unwrap(), "{name}");
    }
}

/// The heads that may carry a Lorentz label are one list; each is counted by its rule, and a head
/// outside it that carries one is refused by the count and by the evaluator by name (never an
/// uncounted factor).
#[test]
fn the_heads_with_a_lorentz_label_are_one_list_counted_and_evaluated_alike() {
    let model = Model::builtin("sm_one_family").unwrap();
    let h = heads();
    let (mu, nu) = (lor(), lor());
    let (s, t) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let open = std::collections::BTreeSet::new();
    let listed: Vec<_> = lorentz_heads().into_iter().map(|(s, _)| s).collect();
    assert_eq!(
        lorentz_heads()
            .iter()
            .filter(|(_, c)| *c == LorentzCount::Metric)
            .map(|(s, _)| *s)
            .collect::<Vec<_>>(),
        vec![h.g, h.ghat, h.delta]
    );
    // every listed head with Lorentz labels is counted
    for (sym, kind) in lorentz_heads() {
        let x = match kind {
            LorentzCount::Gamma => sym.call((&mu, &s, &t)),
            LorentzCount::Momentum => sym.call((Atom::num(1), &mu)),
            LorentzCount::FourDimensional if sym == h.gammabar => sym.call((&mu, &s, &t)),
            LorentzCount::FourDimensional if sym == h.eps => sym.call((&mu, &nu, &lor(), &lor())),
            _ => sym.call((&mu, &nu)),
        };
        let b = TermBound::of_atom(x.as_view(), &open);
        assert!(b.is_ok(), "{x}: {b:?}");
    }
    // the trace of a Lorentz delta is d (t), like the trace of g
    assert_eq!(
        TermBound::of_atom(h.delta.call((&mu, &mu)).as_view(), &open).unwrap(),
        TermBound::of_atom(h.g.call((&mu, &mu)).as_view(), &open).unwrap()
    );
    // heads of the vocabulary outside the list that carry a Lorentz label: refused by both
    let (a, b2) = (lor(), lor());
    for sym in [h.gamma5, h.pl, h.pr, h.t, h.f, h.dsym, h.epsf] {
        assert!(!listed.contains(&sym));
        let x = sym.call((&mu, &s, &t));
        let e = TermBound::of_atom(x.as_view(), &open)
            .unwrap_err()
            .to_string();
        assert!(e.contains("no counting rule"), "{e}");
        let f = mono(
            &model,
            x,
            vec![
                Occurrence::new("B", vec![mu.clone()]),
                Occurrence::new("Ebar", vec![s.clone()]),
                Occurrence::new("E", vec![t.clone()]),
            ],
        );
        let e = TermBound::of_functional(&f).unwrap_err().to_string();
        assert!(e.contains("no counting rule"), "{e}");
        let e = feynkit_renorm::fingerprint::is_zero(&model, &f, PrimeField::standard(), &[6], 2)
            .unwrap_err()
            .to_string();
        assert!(e.contains("Lorentz label"), "{e}");
        // and the zero decision refuses it (never zero)
        assert!(orders::certified_zero(&model, &f).is_err());
        assert!(!brst::vanishes(&model, &f).unwrap());
    }
    // a full momentum contracted with a derivative is a full scalar product (t)
    let m = lor();
    let p = mono(
        &model,
        h.p.call((Atom::num(1), &m)) * h.gbar.call((&a, &b2)),
        bbd(&a, &b2, vec![m.clone()], vec![]),
    );
    let bound = TermBound::of_functional(&p).unwrap();
    assert_eq!((bound.h, bound.t, bound.hatted), (0, 1, true), "{bound:?}");
}

/// The sources of the crate (comments stripped), per file.
fn sources() -> Vec<(String, String)> {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut out = Vec::new();
    let mut stack = vec![root.clone()];
    while let Some(d) = stack.pop() {
        for e in std::fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                stack.push(p);
            } else if p.extension().is_some_and(|x| x == "rs") {
                let text = std::fs::read_to_string(&p).unwrap();
                let code: String = text
                    .lines()
                    .map(|l| {
                        let t = l.trim_start();
                        if t.starts_with("//") { "" } else { l }
                    })
                    .collect::<Vec<_>>()
                    .join("\n");
                out.push((p.strip_prefix(&root).unwrap().display().to_string(), code));
            }
        }
    }
    out
}

/// The functions (by their `fn` line) in which `pattern` is called.
fn callers(files: &[(String, String)], pattern: &str) -> Vec<String> {
    let mut out = Vec::new();
    for (path, code) in files {
        let mut current = String::from("<module>");
        for line in code.lines() {
            let t = line.trim_start();
            if let Some(rest) = t
                .strip_prefix("pub fn ")
                .or_else(|| t.strip_prefix("fn "))
                .or_else(|| t.strip_prefix("pub(crate) fn "))
                .or_else(|| t.strip_prefix("pub(super) fn "))
            {
                current = rest.split(['(', '<']).next().unwrap_or_default().to_owned();
            }
            if line.contains(pattern) {
                out.push(format!("{path}::{current}"));
            }
        }
    }
    out.sort();
    out.dedup();
    out
}

/// The CHECK-ONLY zero routes, listed by name with their justification: they
/// decide a zero to COMPARE stores and never feed a producer. A route here is
/// confined to its module: it is called only by the callers named, and nothing
/// outside its module (and its own binary) uses the module.
type CheckOnlyRoute = (&'static str, &'static str, &'static [&'static str], &'static str, &'static [&'static str]);
const CHECK_ONLY: &[CheckOnlyRoute] = &[(
    // (the route's function, its justification, its only callers, its module prefix, files outside it that may use it)
    "ng_compare/value.rs::value_zero",
    "the independent comparison; never used by a producer",
    &["ng_compare/value.rs::value_zero", "ng_compare.rs::by_value_class"],
    "ng_compare",
    // ng_result.rs: the result writer, the library half of `feynkit-ng-compare d18-result`, reads its step record
    // through `ng_compare::Ledger::from_step_record` only; it is check-only (it writes digests, decides no value) and
    // feeds no producer. value_zero stays confined above. PINNED: every code line of ng_result.rs that names
    // `ng_compare::` names `ng_compare::Ledger::from_step_record` (RESULT_WRITER_PIN, `result_writer_pin_violations`).
    &["bin/feynkit-ng-compare.rs", "ng_result.rs"],
)];

/// The one use of `ng_compare` that the result writer `ng_result.rs` may make.
const RESULT_WRITER_PIN: (&str, &str) = ("ng_result.rs", "ng_compare::Ledger::from_step_record");

/// Every code line of the result writer that names `ng_compare::` other than through [`RESULT_WRITER_PIN`].
fn result_writer_pin_violations(files: &[(String, String)]) -> Vec<String> {
    let (file, allowed) = RESULT_WRITER_PIN;
    files
        .iter()
        .filter(|(path, _)| path == file)
        .flat_map(|(path, code)| {
            code.lines()
                .filter(|l| l.contains("ng_compare::") && !l.contains(allowed))
                .map(move |l| format!("ng_compare:: in {path} beyond {allowed}: {}", l.trim()))
        })
        .collect()
}

/// The zero-deciding calls a source may make only in the one recorded zero decision: the
/// evaluator's zero test and the decision of the two rules; and the check-only routes outside their
/// listed callers and modules.
fn second_zero_decisions(files: &[(String, String)]) -> Vec<String> {
    // the one decision: recorded_zero_decision_with (every route: the numeric model's standard pair and the symbolic
    // model's ng_cert::decide, both in the fields of exact::decision_fields)
    let one = "orders.rs::recorded_zero_decision_with";
    let mut out = result_writer_pin_violations(files);
    for (route, _why, allowed, module, users) in CHECK_ONLY {
        let name = route.rsplit("::").next().expect("a function");
        out.extend(
            callers(files, &format!("{name}("))
                .into_iter()
                .filter(|c| !allowed.contains(&c.as_str()))
                .map(|c| format!("{name}( in {c} (the check-only route {route} is not for it)")),
        );
        out.extend(
            callers(files, &format!("{module}::"))
                .into_iter()
                .filter(|c| !c.starts_with(module) && !users.iter().any(|u| c.starts_with(&format!("{u}::"))))
                .map(|c| format!("{module}:: in {c} (a producer uses the check-only module {module})")),
        );
    }
    for pattern in [
        "fingerprint::is_zero(",
        "fingerprint::{is_zero",
        "dirac_basis::decide_zero(",
    ] {
        out.extend(
            callers(files, pattern)
                .into_iter()
                .filter(|c| c != one)
                .map(|c| format!("{pattern} in {c}")),
        );
    }
    // the evaluator's own primitive is called by its zero test alone
    out.extend(
        callers(files, "fp.vanishes(")
            .into_iter()
            .filter(|c| c != "fingerprint.rs::is_zero")
            .map(|c| format!("fp.vanishes( in {c}")),
    );
    out
}

/// One function of the crate evaluates a functional to decide that it is zero
/// (`orders::recorded_zero_decision`); a scan of the sources finds no second one, and the scan
/// fires on a planted second one (control).
#[test]
fn there_is_one_zero_decision_in_the_crate() {
    let files = sources();
    let found = second_zero_decisions(&files);
    assert!(found.is_empty(), "second zero decisions: {found:?}");
    assert_eq!(
        callers(&files, "crate::fingerprint::is_zero("),
        vec!["orders.rs::recorded_zero_decision_with".to_owned()]
    );
    // control: a planted second decision is found
    let mut planted = files.clone();
    planted.push((
        "planted.rs".into(),
        "fn my_prune(model: &Model, f: &LocalFunctional) -> bool {\n    crate::fingerprint::is_zero(model, f, PrimeField::standard(), &[4, 6, 8], 3).unwrap()\n}\n"
            .into(),
    ));
    assert_eq!(
        second_zero_decisions(&planted),
        vec!["fingerprint::is_zero( in planted.rs::my_prune".to_owned()]
    );
}

/// The routes of the one zero decision (merge `ng-direct`), each CLASSIFIED as its own entry, none exempt: the
/// numeric model's (every field of `exact::decision_fields`, combined by `exact::fields_verdict`) and the symbolic
/// model's (`ng_cert::decide` at `Boundary::ZeroDecision`, the producers the step's window). (route, its marker,
/// what it is.)
const ZERO_DECISION_ROUTES: [(&str, &str, &str); 2] = [
    (
        "numeric",
        "for df in crate::exact::decision_fields()",
        "every field of exact::decision_fields; zero needs zero in all (fields_verdict)",
    ),
    (
        "symbolic",
        "crate::ng_cert::Boundary::ZeroDecision",
        "ng_cert::decide in every field of exact::decision_fields; producers Producer::Window(SYMBOLIC_STEP_PRIMES)",
    ),
];

/// Each route of [`ZERO_DECISION_ROUTES`] is taken in the one decision `orders.rs::recorded_zero_decision_with`, the
/// symbolic one nowhere else, and the one decision names no prime (the prime-naming scan of
/// `no_zero_decision_names_a_prime_itself` is not weakened: it lists the one decision among the decisions that name
/// no prime); the scan fires on a planted second use of the symbolic route (control).
#[test]
fn the_routes_of_the_one_zero_decision_are_each_classified() {
    let files = sources();
    let one = "orders.rs::recorded_zero_decision_with".to_owned();
    for (route, marker, _what) in ZERO_DECISION_ROUTES {
        assert!(callers(&files, marker).contains(&one), "the {route} route is not taken in the one decision");
    }
    // the symbolic route's boundary is the one decision's alone (the numeric route's field loop is the one
    // function's, shared by the listed combining sites of `no_zero_decision_names_a_prime_itself`)
    assert_eq!(callers(&files, ZERO_DECISION_ROUTES[1].1), vec![one.clone()], "the symbolic route");
    assert!(callers(&files, "PrimeField::").iter().all(|c| *c != one), "the one decision names a prime");
    assert!(callers(&files, ".prime(").iter().all(|c| *c != one), "the one decision names a prime");
    // control: a second use of the symbolic route is found
    let mut planted = files.clone();
    planted.push((
        "planted.rs".into(),
        "fn my_zero() {\n    crate::ng_cert::decide(crate::ng_cert::Boundary::ZeroDecision, &p, z, r)\n}\n".into(),
    ));
    assert_eq!(
        callers(&planted, ZERO_DECISION_ROUTES[1].1),
        vec![one.clone(), "planted.rs::my_zero".to_owned()]
    );
}

/// The check-only route of the comparison (`ng_compare/value.rs::value_zero`) is LISTED by name
/// with its justification, exists, is called only by its listed caller, and no producer uses its
/// module; the scan fires on a producer that calls the route or uses the module, and on any other
/// new route (controls).
#[test]
fn the_check_only_route_is_listed_and_confined() {
    let files = sources();
    assert_eq!(CHECK_ONLY.len(), 1);
    let (route, why, allowed, _, _) = CHECK_ONLY[0];
    assert_eq!(why, "the independent comparison; never used by a producer");
    assert_eq!(callers(&files, "pub fn value_zero("), vec![route.to_owned()]);
    let mut calls = callers(&files, "value_zero(");
    calls.sort();
    let mut want: Vec<String> = allowed.iter().map(|s| (*s).to_owned()).collect();
    want.sort();
    assert_eq!(calls, want);
    assert!(second_zero_decisions(&files).is_empty());
    // controls: a producer calling the route, a producer using the module, another new route
    let mut planted = files.clone();
    planted.push((
        "orders_planted.rs".into(),
        "fn my_check(model: &Model, f: &LocalFunctional) -> bool {\n    crate::ng_compare::value::value_zero(model, f, &[], &fields, 0).unwrap().zero\n}\n".into(),
    ));
    planted.push((
        "order_loop/planted.rs".into(),
        "fn my_prune(model: &Model, f: &LocalFunctional) -> bool {\n    fp.vanishes(f, 3, 0).unwrap()\n}\n".into(),
    ));
    assert_eq!(
        second_zero_decisions(&planted),
        vec![
            "value_zero( in orders_planted.rs::my_check (the check-only route ng_compare/value.rs::value_zero is not for it)".to_owned(),
            "ng_compare:: in orders_planted.rs::my_check (a producer uses the check-only module ng_compare)".to_owned(),
            "fp.vanishes( in order_loop/planted.rs::my_prune".to_owned(),
        ]
    );
}

/// In a construction a refused decision KEEPS the object and is recorded: a truly zero class pruned
/// with the exact reduction refused by size stays (the dimensions alone never drop it) and its
/// record names it.
#[test]
fn a_construction_keeps_an_object_whose_zero_decision_refused_and_records_it() {
    let model = Model::builtin("sm_one_family").unwrap();
    let (_, x7) = true_zeros(&model).remove(0);
    assert_eq!(classes(&model, &brst::prune(&model, &x7).unwrap()), 0);
    let kept = with_state_limit(0, || brst::prune(&model, &x7)).unwrap();
    assert_eq!(classes(&model, &kept), 1);
    let rec = orders::kept_by_refusal();
    assert!(
        rec.iter()
            .any(|r| r.starts_with("brst::prune: class") && r.contains("kept")),
        "{rec:?}"
    );
    match with_state_limit(0, || orders::zero_in_construction(&model, &x7, "the test")) {
        orders::ConstructionZero::Kept(r) => assert!(r.starts_with("the test: kept"), "{r}"),
        other => panic!("{other:?}"),
    }
}

/// The order loop refuses a decision the
/// dimensions took alone (the exact reduction refused by size), here through
/// the tree side's poles off the fit classes; without the plant the class is
/// named as a missing input.
#[test]
fn the_order_loop_refuses_a_decision_the_dimensions_took_alone() {
    let model = Model::builtin("sm_one_family").unwrap();
    let (_, x1) = hidden_delta_objects(&model).remove(0);
    let tree = TreeSeries {
        terms: std::collections::BTreeMap::from([(-1, x1)]),
        upto: 0,
    };
    let fit = std::collections::BTreeSet::new();
    let missing =
        feynkit_renorm::order_loop::tree_poles_off_the_fit_classes(&model, &tree, &fit, 1).unwrap();
    assert_eq!(missing.len(), 1, "{missing:?}");
    let e = with_state_limit(0, || {
        feynkit_renorm::order_loop::tree_poles_off_the_fit_classes(&model, &tree, &fit, 1)
    })
    .unwrap_err()
    .to_string();
    assert!(e.contains("zero test: refused"), "{e}");
}

/// A value that vanishes modulo the standard prime and not modulo the
/// second is refused by name (`StandardPairDisagree`, the two primes of the standard pair
/// disagree), never decided by the first.
#[test]
fn a_disagreement_of_the_two_primes_is_refused_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let h = heads();
    let (a, b) = (lor(), lor());
    let p = PrimeField::standard().p();
    let f = mono(
        &model,
        Atom::num(i64::try_from(p).unwrap()) * h.gbar.call((&a, &b)),
        bb(&a, &b),
    );
    // refused by the dimension rule's own comparison of the fields ("zero test in D = [..]"),
    // before the exact reduction (whose group step evaluates in the same fields)
    let e = orders::certified_zero(&model, &f).unwrap_err().to_string();
    assert!(
        e.contains("zero test in D = [")
            && e.contains("StandardPairDisagree: the two primes of the standard pair disagree"),
        "{e}"
    );
    // a construction does not keep it as "not zero": refused by name
    let e = brst::vanishes(&model, &f).unwrap_err().to_string();
    assert!(
        e.contains("zero decision refused") && e.contains("StandardPairDisagree"),
        "{e}"
    );
    match orders::zero_in_construction(&model, &f, "the test") {
        orders::ConstructionZero::FieldsRefused(r) => {
            assert!(
                r.starts_with("the test: ") && r.contains("StandardPairDisagree"),
                "{r}"
            );
        }
        other => panic!("{other:?}"),
    }
}

/// the class-list guard refuses a class listed twice; the order step's entry runs it and returns
/// every class of the enumeration a subset omits with its recorded reason (the enumeration omits
/// none).
#[test]
fn the_class_list_guard_runs_at_the_order_steps_entry() {
    let model = Model::builtin("sm_one_family").unwrap();
    let all = orders::model_fit_classes(&model, 0).unwrap();
    assert!(orders::run_classes_of_model(&model, 0, Some(&all)).is_ok());
    let mut twice = all.clone();
    twice.push(all[0].clone());
    let e = orders::run_classes_of_model(&model, 0, Some(&twice))
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("listed twice [") && e.contains(&all[0].join(" ")),
        "{e}"
    );
    let omitted = check_selection(
        &model,
        &[ClassSelection::Enumeration, ClassSelection::Enumeration],
    )
    .unwrap();
    assert!(omitted.iter().all(Vec::is_empty));
    let reason = "the test's subset";
    let sel = [
        ClassSelection::subset(&all[..2], reason),
        ClassSelection::Enumeration,
    ];
    let omitted = check_selection(&model, &sel).unwrap();
    assert_eq!(omitted[0].len(), all.len() - 2);
    assert!(omitted[0].iter().all(|(_, r)| r == reason));
    assert!(omitted[1].is_empty());
    let dup = [
        ClassSelection::subset(&[all[0].clone(), all[0].clone()], reason),
        ClassSelection::Enumeration,
    ];
    let e = check_selection(&model, &dup).unwrap_err();
    assert!(e.reason.contains("listed twice"), "{e}");
}

/// No zero decision names a prime itself. Every function of the crate's sources that names a prime or picks a field
/// (the two standard primes, a prime made or found, a prime sequence, a context's prime, an evaluator's own field
/// for a group-zero test, the first of a list of fields, `model_values`' own field) is listed here with what it is;
/// the zero and equality decisions take their fields from `exact::decision_fields` and are not in the list. A new
/// site fails this test until it is classified (or takes its fields from the one function); the scan fires on a
/// planted decision (control). Every combination of per-field outcomes (`fields_verdict(` and `decide_in_fields(`)
/// is listed too, so that none is added unseen.
#[test]
fn no_zero_decision_names_a_prime_itself() {
    const NAMING: [&str; 14] = [
        "PrimeField::standard()",
        "PrimeField::second()",
        "PrimeSequence::standard()",
        "ctx.prime(",
        "confirmation_field()",
        "PrimeField::new(",
        "PrimeField::find(",
        "PrimeSequence::new(",
        ".prime(",
        ".vanishes_modulo_group(",
        ".vanishes_split(",
        "fields[0]",
        "fields()[0]",
        "model_values::",
    ];
    // (file::fn, what it is): F the one function and the sequence; R a reconstruction (CRT and rational
    // reconstruction confirmed by one more prime) or its confirming field; V a fit's or the restoring solve's
    // verification of its own reconstruction (moves with --seed and --prime-offset by design); C a construction (a
    // pivot, span or rank choice confirmed on the second prime); S the sampling record of a report (a value or a
    // count recorded from the first field only); T a tool's or a validation's comparison not converted (each named
    // in its report with the reason); Z a decision on a fit's own rows in the fit's own field (moves with
    // --prime-offset; the same identity is decided in every field by the order loop's checks), not converted (named
    // in the report); E a decision that evaluates field i of `exact::decide_in_fields` (the one route); O
    // `model_values`' own fields: 2^61 - 1, and the companion family (2^61 - 1 and the largest prime = 7 mod 12
    // below it; `model_values::companion_family`, the family of `certificate::family` at `ModelValues`), outside
    // the engine's first eight, named in the report; X a unit test (of the field arithmetic, of a decision with a
    // planted multiple of the standard primes, or of a refusal by name in a field that decides nothing:
    // `ColourArgument`); P the group evaluator's own one-field decision (its callers take their fields from the one
    // function); D the certificate's declaration of the producers' fields (the reconstruction's first eight and a
    // fit's window, named so that the consumer gate refuses a decision in an overlapping field; decides nothing),
    // and the direct step's producer fields: its context's primes and the engine's first primes, listed and
    // declared to the certificate scope so that the gate refuses an independent decision field among them
    // (`FieldsOverlap`); a declaration, never a decision; W a producers' window or field list on the sm_ng path:
    // the step fields (exact::ZeroFields, after the producers' primes; no decision is taken in them alone),
    // ng_cert's Producer (the primes an operand was made in, checked against the independent pair: FieldsOverlap),
    // a fit's context primes as its producer
    const CLASSIFIED: &[(&str, &str)] = &[
        ("baction.rs::b_rank", "C"),
        ("baction.rs::b_table", "C"),
        ("baction.rs::global_symmetries", "R"),
        ("baction.rs::rational_table", "R"),
        ("bases/native.rs::compare", "T"),
        ("bases/native.rs::generate_at", "C"),
        ("bases.rs::all_order_core", "C"),
        ("bases.rs::confirm", "C"),
        ("bases.rs::pin", "T"),
        ("bases.rs::singular_basis", "C"),
        ("bin/feynkit-group-graphs.rs::compare_class_data_cmd", "T"),
        ("bin/feynkit-multiplet-writer.rs::<module>", "O"),
        ("bin/multiplet_writer/model2.rs::store_values_inner", "O"),
        ("certificate.rs::engine_and_fit_window", "D"),
        ("certificate.rs::family", "O"),
        ("direct_closing/close/tests.rs::ctx_of", "X"),
        ("direct_closing/close/tests.rs::q_of", "X"),
        ("direct_closing/compose.rs::exact_comparison", "O"),
        ("direct_closing/restore/tests.rs::steps_11_to_13_refuse_by_name", "X"),
        ("direct_closing/step.rs::declared_engine_primes", "D"),
        ("direct_closing/step.rs::read_step", "D"),
        // PrimeSequence::standard() at step/tests.rs:1010 lists the engine's first primes only to compare them with
        // the producer fields declared from a line's arithmetic; it decides nothing in them
        (
            "direct_closing/step/tests.rs::provisional_direct_four_limits_and_without_the_flag_nothing_changes",
            "X",
        ),
        ("direct_closing/step/tests.rs::step_4b_the_steps_own_fields_are_the_context_and_the_engines_primes", "X"),
        ("direct_closing/tests.rs::n3a_a_class_bases_prime_at_the_ninth_prime_is_declared_and_refused_by_the_gate", "X"),
        ("exact.rs::after_primes", "W"),
        ("exact.rs::after_reconstruction", "W"),
        ("exact.rs::decision_fields", "F"),
        ("exact.rs::new", "F"),
        ("exact.rs::next", "F"),
        ("exact.rs::primes", "W"),
        ("exact.rs::reconstruction_is_unique_within_the_bound", "X"),
        ("exact.rs::sample_stream_is_deterministic_and_in_range", "X"),
        (
            "exact.rs::square_roots_cover_every_residue_of_small_primes",
            "X",
        ),
        // This test inspects the cache after an expected verification failure. It names the first
        // symbolic decision field and the numeric verification prime to locate their networks.
        (
            "fingerprint.rs::verification_preserves_the_residual_and_only_retains_numeric_networks",
            "X",
        ),
        ("flavour_checks.rs::covariance", "T"),
        ("flavour_checks.rs::diagonal_reduction", "T"),
        ("flavour.rs::independent", "C"),
        ("flavour.rs::new", "C"),
        ("flavour.rs::spurion_charges", "R"),
        // forest_keys' veto unit tests: `paths` samples the standard field to feed the record source's readout under
        // test (its Laurent data); the veto under test is a refusal by name, not a zero decision
        ("forest_keys/veto_tests.rs::paths", "X"),
        ("groups/explicit.rs::vanishes_modulo_group", "P"),
        ("groups/mod.rs::certifying_primes", "R"),
        ("index_model/validate.rs::check", "T"),
        ("matching.rs::factored_deficient_inconsistent_and_tall_rows_match_solve", "X"),
        ("matching.rs::factored_full_rank_rejects_ragged_wide_row", "X"),
        ("matching.rs::factored_full_rank_speedup_smoke", "X"),
        ("matching.rs::factored_rejects_short_rhs", "X"),
        ("matching.rs::factored_rejects_surplus_rhs", "X"),
        ("matching.rs::factored_rejects_wrong_prime_p3_to_p7", "X"),
        ("matching.rs::match_breaking", "R+Z"),
        ("matching.rs::montgomery_mul_matches_u128_across_primes", "X"),
        ("matching.rs::prime", "R"),
        ("matching.rs::rref_and_factored_full_rank_match_naive", "X"),
        ("matching.rs::solve_rejects_ragged_wide_row", "X"),
        ("matching.rs::verification_field", "R"),
        ("matching.rs::verify", "V"),
        ("matching.rs::verify_in_fields", "W"),
        ("matching.rs::verify_physical", "V"),
        ("model_equivalence.rs::compare", "O"),
        ("mu_ladder/order_l.rs::admit_run_model", "O"),
        ("mu_ladder/order_l.rs::admit_written", "O"),
        ("mu_ladder/order_l.rs::apply", "S"),
        ("mu_ladder/order_l.rs::m13_in_family", "O"),
        (
            "multiplet_check.rs::a_colour_factor_naming_a_leg_without_colour_is_refused_by_name",
            "X",
        ),
        ("multiplet_check.rs::m1", "S"),
        ("multiplet_check.rs::m2_m3", "S"),
        (
            "multiplet_check.rs::colour_arguments_of_another_representation_are_refused_by_name",
            "X",
        ),
        ("networks/project.rs::reconstruct", "R"),
        ("networks/project.rs::with_knobs", "R"),
        ("networks/verify.rs::check_fields", "T"),
        ("ng_cert.rs::primes", "W"),
        ("ng_cert.rs::producer_of", "W"),
        ("ng_cert.rs::producer_in", "W"),
        // the check-only comparison (the CHECK_ONLY route above)
        ("ng_compare.rs::by_value_class", "C"),
        ("ng_compare/fixtures.rs::selftest", "X"),
        ("ng_compare/value.rs::value_zero", "T"),
        // draws its own primes below 2^30 by design (its verification fields, apart from the decision fields)
        ("ng_compare/value.rs::verification_fields", "T"),
        ("orders.rs::invariant_part", "R+Z"),
        ("orders.rs::verification_prime", "R"),
        ("params.rs::reconstruct", "R"),
        ("params.rs::solve_grading", "R"),
        ("readout.rs::an_explicit_zero_key_is_refused_beside_the_allowed_absent_key", "X"),
        ("readout.rs::data_stamped_direct_are_not_restamped", "X"),
        ("readout.rs::lau", "X"),
        // readout.rs unit tests: Laurent data in the standard field (as `lau`) and its planted cancelling pair
        // (`f.neg(x)`); the readout's admission under test is per key, not a zero decision
        ("readout.rs::a_constant_is_admitted_key_by_key_before_the_sum", "X"),
        ("readout.rs::with_zeta3", "X"),
        // the class verdict of a campaign that is one run: the engine's first primes, listed only to refuse a check of
        // the contraction that was not made in two other primes; it decides nothing in them
        ("run_class_verdict.rs::class", "D"),
        ("st_solve.rs::restoring_rank_on_classes", "C"),
        ("st_solve.rs::the_class_condition_is_not_sufficient", "X"),
        ("st_solve.rs::the_failing_part_is_located", "X"),
        ("st_solve.rs::uncovered_failing_rows_are_refused", "X"),
        ("st_solve.rs::verify_restoring", "V"),
        ("target_solve.rs::build", "C"),
        ("tree_side.rs::component_of", "C"),
        ("writer/params.rs::exact_coordinates", "R"),
        ("writer.rs::confirmation_field", "R"),
        ("writer.rs::group_zero_in", "E"),
        ("writer.rs::new", "R"),
    ];
    let naming = |files: &[(String, String)]| -> std::collections::BTreeSet<String> {
        NAMING.iter().flat_map(|p| callers(files, p)).collect()
    };
    let files = sources();
    let found = naming(&files);
    let listed: std::collections::BTreeSet<String> =
        CLASSIFIED.iter().map(|(s, _)| (*s).to_owned()).collect();
    assert_eq!(listed.len(), CLASSIFIED.len(), "a site listed twice");
    let new: Vec<&String> = found.difference(&listed).collect();
    let gone: Vec<&String> = listed.difference(&found).collect();
    assert!(
        new.is_empty() && gone.is_empty(),
        "unclassified sites {new:?}; listed sites gone {gone:?}"
    );
    // the decisions.1 name no prime
    for decision in [
        "orders.rs::recorded_zero_decision_with",
        "orders.rs::pole_identity",
        "dirac_basis.rs::new",
        "mu_ladder/order_l.rs::dimension_rule",
        "forest_keys.rs::c9_decide",
        "index_model/values.rs::fields",
        "laurent_data.rs::check_support",
        "rules_min.rs::samples",
    ] {
        assert!(!found.contains(decision), "{decision} names a prime");
    }
    // every combination of per-field outcomes: the one function's fields, never a caller's own booleans; a new
    // combining site fails here until it is listed
    let combining: std::collections::BTreeSet<String> = ["fields_verdict(", "decide_in_fields("]
        .iter()
        .flat_map(|p| callers(&files, p))
        .collect();
    let reviewed: std::collections::BTreeSet<String> = [
        "certificate.rs::certify_in_fields",
        "certificate.rs::verify",
        "dirac_basis.rs::vanishes",
        "exact.rs::decide_in_fields",
        "exact.rs::fields_verdict",
        "forest_keys.rs::c9_decide",
        "index_model/values.rs::check_values",
        "laurent_data.rs::check_support",
        // `m13_ng` and ng-check: each combines per-field outcomes of every field of `exact::decision_fields`
        // through `decide_in_fields` / `fields_verdict`; the propagator gate: each combines per-field outcomes
        // of every field of `exact::decision_fields` through `decide_in_fields`
        "m13_ng/propagators.rs::check",
        "m13_ng/propagators.rs::s0_cross_check",
        "m13_ng/values.rs::compare_values",
        "m13_ng/walker.rs::joint_rank",
        "m13_ng/walker.rs::walker_check",
        "mu_ladder/order_l.rs::dimension_rule",
        "multiplet_check.rs::group_sums",
        "multiplet_check.rs::m1",
        "multiplet_check.rs::m2_m3",
        "multiplet_check.rs::m4",
        "ng_cert.rs::agreed",
        "ng_cert.rs::decide",
        "ng_cert.rs::verdict",
        "orders.rs::pole_identity",
        "orders.rs::recorded_zero_decision_with",
        "rules_min.rs::explicit_equal",
        "writer.rs::nonzero",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    assert_eq!(
        combining, reviewed,
        "the sites that combine per-field outcomes changed"
    );
    // control: a planted zero decision that names a prime is found
    let mut planted = files.clone();
    planted.push((
        "planted.rs".into(),
        "fn my_zero(f: &LocalFunctional) -> bool {\n    let field = PrimeField::standard();\n    eval(f, &field) == 0\n}\n"
            .into(),
    ));
    assert!(naming(&planted).contains("planted.rs::my_zero"));
    // control: three bypasses are found (a prime made, an evaluator's own field, a first field)
    for (name, body) in [
        ("made", "let f = PrimeField::new(13).unwrap();"),
        ("evaluator", "ev.vanishes_modulo_group(&x, &l)?"),
        ("first", "let f = &fields[0];"),
        ("first_of_values", "let f = values::fields()[0].clone();"),
    ] {
        let mut planted = files.clone();
        planted.push((
            "planted.rs".into(),
            format!("fn by_{name}() {{\n    {body}\n}}\n"),
        ));
        assert!(
            naming(&planted).contains(&format!("planted.rs::by_{name}")),
            "{name}"
        );
    }
}

/// The result writer `ng_result.rs` uses the check-only module `ng_compare` only through its ledger of step records
/// (one code line today); the scan fires on the writer calling `ng_compare::by_value_class(` and on the writer using
/// `ng_compare::value::` (controls).
#[test]
fn the_result_writer_uses_only_the_ledger_of_ng_compare() {
    let files = sources();
    let (file, allowed) = RESULT_WRITER_PIN;
    let writer = &files.iter().find(|(p, _)| p == file).expect("ng_result.rs").1;
    let uses: Vec<&str> = writer.lines().filter(|l| l.contains("ng_compare::")).collect();
    assert_eq!(uses.len(), 1, "{uses:?}");
    assert!(uses.iter().all(|l| l.contains(allowed)), "{uses:?}");
    assert!(result_writer_pin_violations(&files).is_empty());
    assert!(second_zero_decisions(&files).is_empty());
    for (plant, call) in [
        ("fn planted_by_value() {\n    crate::ng_compare::by_value_class(x);\n}\n", "crate::ng_compare::by_value_class(x);"),
        ("fn planted_value() {\n    let v = crate::ng_compare::value::value_form();\n}\n", "let v = crate::ng_compare::value::value_form();"),
    ] {
        let mut planted = files.clone();
        planted.iter_mut().find(|(p, _)| p == file).unwrap().1.push_str(&format!("\n{plant}"));
        assert_eq!(
            second_zero_decisions(&planted),
            vec![format!("ng_compare:: in {file} beyond {allowed}: {call}")],
            "{plant}"
        );
    }
}
