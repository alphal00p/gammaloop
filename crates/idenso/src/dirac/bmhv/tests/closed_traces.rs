use std::collections::HashSet;
use std::slice;

use spenso::shadowing;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::slot::{SlotMatch, SlotMatcher};
use symbolica::function;

use super::*;
use crate::dirac::Larin;
use crate::dirac::simplify::{WordMemo, global_word_memo_count_for};
use crate::epsilon::{EPSILON_SYMBOL, EpsilonConvention};
use spenso::{mink, tensor_symbol};

fn spin_slot(name: &str) -> Atom {
    bis!(4, symbol!(&format!("bmhv_ct::{name}")))
}

fn separate_gamma(start: &str, end: &str, argument: Atom) -> Atom {
    FunctionBuilder::new(AGS.gamma)
        .add_arg(spin_slot(start))
        .add_arg(spin_slot(end))
        .add_arg(argument)
        .finish()
}

fn separate_chiral(head: Symbol, start: &str, end: &str) -> Atom {
    FunctionBuilder::new(head)
        .add_arg(spin_slot(start))
        .add_arg(spin_slot(end))
        .finish()
}

fn contains_head(atom: AtomView<'_>, head: Symbol) -> bool {
    let mut found = false;
    atom.visitor(&mut |node| {
        found |= matches!(node, AtomView::Fun(function) if function.get_symbol() == head);
        !found
    });
    found
}

fn collect_explicit_indices(atom: AtomView<'_>) -> HashSet<Atom> {
    let mut matcher = SlotMatcher::default();
    let mut indices = HashSet::new();
    atom.visitor(&mut |node| {
        if let SlotMatch::Explicit(slot) = matcher.classify(node) {
            indices.insert(slot.index().to_owned());
            return false;
        }
        true
    });
    indices
}

/// `evaluate_closed_traces` eliminates pre-collected `trace(...)` nodes and
/// explicit-spinor closed loops across full, barred, hatted, mixed, and chiral
/// words, agreeing with full `simplify_algebra` and the Clifford oracle.
#[test]
fn evaluate_closed_traces_matches_full_algebra_and_oracle() {
    test_initialize();
    let settings = bmhv_settings();
    let mut seed = 0x5eed_c701;
    let kinematics = Kinematics::new(6, 4, &mut seed);

    let chiral_trace = closed(vec![
        gamma!(vector("p0", Full)),
        gamma!(vector("p1", Bar)),
        gamma5!(),
        gamma!(vector("p2", Full)),
        gamma!(vector("p3", Bar)),
    ]);
    let full_loop =
        separate_gamma("f0", "f1", slot(Full, "a")) * separate_gamma("f1", "f0", slot(Full, "a"));
    let mixed_loop = separate_gamma("m0", "m1", vector("p0", Full))
        * separate_gamma("m1", "m2", vector("p1", Hat))
        * separate_chiral(AGS.projp, "m2", "m3")
        * separate_gamma("m3", "m4", vector("p2", Hat))
        * separate_gamma("m4", "m0", vector("p3", Full));
    let combined = &chiral_trace * &full_loop + &mixed_loop;

    let tensor = SymbolicTensor::infer(combined.clone()).unwrap();
    let traced = tensor.evaluate_closed_traces(&settings, None).unwrap();
    for head in [
        SPENSO_TAG.trace,
        AGS.gamma,
        AGS.gamma5,
        AGS.projp,
        AGS.projm,
    ] {
        assert!(
            !contains_head(traced.expression().as_view(), head),
            "closed trace left Dirac head in {}",
            traced.expression()
        );
    }

    let finished = traced
        .simplify_algebra(&settings)
        .unwrap()
        .into_expression();
    let direct = simplify(&combined);
    assert_same(&canonical(&finished), &canonical(&direct));

    let word_chiral = vec![
        Spec::Slash(Full, 0),
        Spec::Slash(Bar, 1),
        Spec::Gamma5,
        Spec::Slash(Full, 2),
        Spec::Slash(Bar, 3),
    ];
    let word_full = vec![Spec::Summed(Full, 0), Spec::Summed(Full, 0)];
    let word_mixed = vec![
        Spec::Slash(Full, 0),
        Spec::Slash(Hat, 1),
        Spec::Projector(true),
        Spec::Slash(Hat, 2),
        Spec::Slash(Full, 3),
    ];
    let expected = Atom::num(kinematics.oracle_trace_product(&[word_chiral, word_full]))
        + Atom::num(kinematics.oracle_trace_product(slice::from_ref(&word_mixed))) / Atom::num(2);
    assert_same(&kinematics.scalar(finished.as_view()), &expected);
}

/// `evaluate_closed_traces` leaves open chains (both `chain!(...)` and
/// explicit-spinor open lines), outer `Π` projections, and outer Levi-Civita
/// tensors untouched while evaluating closed loops beside them.
#[test]
fn evaluate_closed_traces_preserves_open_chains_embeddings_and_epsilons() {
    test_initialize();
    let settings = bmhv_settings();

    let closed_loop = separate_gamma("c0", "c1", vector("p0", Bar))
        * separate_gamma("c1", "c2", vector("p1", Bar))
        * separate_chiral(AGS.projm, "c2", "c0");
    let open_g1 = separate_gamma("i", "k1", slot(Full, "mu"));
    let open_g2 = separate_gamma("k1", "j", vector("p2", Bar));
    let open_line = &open_g1 * &open_g2;
    let outer_proj = embedding(Bar, "nu", "x");
    let outer_eps = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_arg(slot(Bar, "x"))
        .add_args(["p0", "p1", "p2"].map(|name| vector(name, Bar)))
        .finish();
    let expr = &closed_loop * &open_line * &outer_proj * &outer_eps;

    let tensor = SymbolicTensor::infer(expr.clone()).unwrap();
    let traced = tensor.evaluate_closed_traces(&settings, None).unwrap();
    let traced_expr = traced.expression();

    // The closed loop was evaluated (its P- and spinor loop disappeared), while
    // the open line, outer Π, and outer epsilon remain intact.
    assert!(
        !contains_head(traced_expr.as_view(), AGS.projm),
        "closed loop should be evaluated: {traced_expr}"
    );
    assert!(
        !contains_head(traced_expr.as_view(), SPENSO_TAG.trace),
        "no trace node should remain: {traced_expr}"
    );
    assert!(
        traced_expr.contains(&open_g1) && traced_expr.contains(&open_g2),
        "open explicit-spinor line should remain intact: {traced_expr}"
    );
    assert!(
        traced_expr.contains(&outer_proj),
        "outer projection should remain intact: {traced_expr}"
    );
    assert!(
        traced_expr.contains(&outer_eps),
        "outer epsilon should remain intact: {traced_expr}"
    );

    // Completing the algebra matches direct full simplification.
    let finished = traced
        .simplify_algebra(&settings)
        .unwrap()
        .into_expression();
    assert_same(&canonical(&finished), &canonical(&simplify(&expr)));

    // Pre-collected open `chain!(...)` beside a `trace!(...)` is also preserved.
    let collected_open = open(vec![gamma!(slot(Full, "mu")), gamma!(vector("p2", Bar))]);
    let collected_trace = closed(vec![gamma!(vector("p0", Bar)), gamma!(vector("p1", Bar))]);
    let mixed = &collected_open * &collected_trace;
    let mixed_traced = SymbolicTensor::infer(mixed)
        .unwrap()
        .evaluate_closed_traces(&settings, None)
        .unwrap();
    assert!(mixed_traced.expression().contains(&collected_open));
    assert!(!contains_head(
        mixed_traced.expression().as_view(),
        SPENSO_TAG.trace
    ));
}

/// `evaluate_closed_traces` skips `Pow` subtrees (avoiding repeated internal
/// dummies across power copies) and reserves indices from `reserve_extra`.
#[test]
fn evaluate_closed_traces_skips_powers_and_honors_reserve_extra() {
    test_initialize();
    let spaces = spaces();
    let settings = bmhv_settings();

    let power_trace = closed(vec![gamma!(slot(Full, "mu")), gamma!(slot(Full, "nu"))]).pow(2);
    let power_tensor = SymbolicTensor::infer(power_trace.clone()).unwrap();
    let power_out = power_tensor
        .evaluate_closed_traces(&settings, None)
        .unwrap();
    assert_eq!(
        power_out.expression(),
        &power_trace,
        "traces inside Pow must stay untouched"
    );

    // Reserve a batch of probe indices through `reserve_extra` and verify none
    // of the freshly allocated dummies in the evaluated trace collide with them.
    let free_trace = closed(vec![gamma!(slot(Full, "mu")), gamma!(slot(Full, "nu"))]);
    let trace_tensor = SymbolicTensor::infer(free_trace).unwrap();
    let first = trace_tensor
        .evaluate_closed_traces(&settings, None)
        .unwrap();
    let first_dummies: HashSet<Atom> = collect_explicit_indices(first.expression().as_view())
        .into_iter()
        .filter(|idx| *idx != index("mu") && *idx != index("nu"))
        .collect();
    assert!(
        !first_dummies.is_empty(),
        "two-free-index full trace should allocate subspace dummies: {}",
        first.expression()
    );

    let extra = first_dummies.iter().fold(Atom::one(), |acc, idx| {
        acc * FunctionBuilder::new(vector_symbol("p1"))
            .add_arg(spaces.slot(Bar, idx.clone()))
            .finish()
    });
    let second = trace_tensor
        .evaluate_closed_traces(&settings, Some(extra.as_view()))
        .unwrap();
    let second_dummies: HashSet<Atom> = collect_explicit_indices(second.expression().as_view())
        .into_iter()
        .filter(|idx| *idx != index("mu") && *idx != index("nu"))
        .collect();
    assert!(
        second_dummies.is_disjoint(&first_dummies),
        "generated dummies collided with reserve_extra: first={first_dummies:?}, second={second_dummies:?}"
    );
}

/// `SymbolicTensor::evaluate_closed_traces` is a no-op when gamma is disabled,
/// trace evaluation is disabled, or `GammaOutput::Chains` is requested.
#[test]
fn evaluate_closed_traces_respects_disabled_traces_and_chains() {
    test_initialize();
    let spaces = spaces();
    let input = closed(vec![gamma!(slot(Full, "a")), gamma!(slot(Full, "a"))]);
    let tensor = SymbolicTensor::infer(input.clone()).unwrap();

    let inert_settings = [
        AlgebraSettings {
            gamma: None,
            ..Default::default()
        },
        AlgebraSettings {
            gamma: Some(
                GammaSimplifySettings::default()
                    .with_scheme(GammaScheme::Bmhv(spaces))
                    .without_trace_evaluation(),
            ),
            ..Default::default()
        },
        AlgebraSettings {
            gamma: Some(GammaSimplifySettings {
                output: GammaOutput::Chains,
                ..GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces))
            }),
            ..Default::default()
        },
    ];
    for settings in inert_settings {
        let out = tensor.evaluate_closed_traces(&settings, None).unwrap();
        assert_eq!(out.expression(), &input);
    }
}

/// `evaluate_single_trace` matches `simplify_algebra` + `.to_dots()`, shares
/// canonicalized templates in `GLOBAL_WORD_MEMO`, isolates `EpsilonConvention`,
/// and declines non-trace or unsupported inputs.
#[test]
fn evaluate_single_trace_matches_simplify_algebra_and_reuses_global_memo() {
    test_initialize();
    let iso = BmhvSpaces::new(symbol!("bmhv_ct_iso::d"), symbol!("bmhv_ct_iso::dh")).unwrap();
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(iso))),
        epsilon: true,
        ..Default::default()
    };
    let iso_slot =
        |space, name: &str| iso.slot(space, Atom::var(symbol!(&format!("bmhv_ct_iso::{name}"))));
    let iso_vec = |name: &str, space| {
        FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(&format!("bmhv_ct_iso::{name}")))
            .add_arg(LibraryRep::from(Minkowski {}).to_symbolic([iso.dimension(space)]))
            .finish()
    };

    let make_trace = |a: &str, b: &str, v1: &str, v2: &str| {
        closed(vec![
            gamma!(iso_slot(Full, a)),
            gamma!(iso_vec(v1, Bar)),
            gamma5!(),
            gamma!(iso_slot(Full, b)),
            gamma!(iso_vec(v2, Bar)),
        ])
    };
    let tr1 = make_trace("mu", "nu", "p1", "p2");
    let tr2 = make_trace("al", "be", "q1", "q2");

    let before = global_word_memo_count_for(iso);
    let val1 = iso
        .evaluate_single_trace(&tr1, &settings)
        .expect("trace evaluates");
    let after1 = global_word_memo_count_for(iso);
    let val2 = iso
        .evaluate_single_trace(&tr2, &settings)
        .expect("renamed trace hits global memo");
    let after2 = global_word_memo_count_for(iso);
    assert_eq!(after1, before + 1);
    assert_eq!(after2, after1);

    for (input, actual) in [(&tr1, &val1), (&tr2, &val2)] {
        let reference = SymbolicTensor::infer(input.clone())
            .unwrap()
            .simplify_algebra(&settings)
            .unwrap()
            .to_dots()
            .unwrap()
            .into_expression();
        assert_same(&canonical(actual), &canonical(&reference));
    }

    // Distinct EpsilonConvention produces its own cached value.
    let real_plus = settings
        .clone()
        .with_epsilon_convention(EpsilonConvention::RealPlus);
    let val_real = iso
        .evaluate_single_trace(&tr1, &real_plus)
        .expect("RealPlus trace evaluates");
    let ref_real = SymbolicTensor::infer(tr1.clone())
        .unwrap()
        .simplify_algebra(&real_plus)
        .unwrap()
        .to_dots()
        .unwrap()
        .into_expression();
    assert_same(&canonical(&val_real), &canonical(&ref_real));
    assert_ne!(canonical(&val1), canonical(&val_real));

    // Dot notation is emitted for pure scalar-product traces.
    let dot_trace = closed(vec![gamma!(iso_vec("p1", Bar)), gamma!(iso_vec("p2", Bar))]);
    let dot_val = iso
        .evaluate_single_trace(&dot_trace, &settings)
        .expect("dot trace evaluates");
    assert!(
        dot_val.contains_symbol(SPENSO_TAG.dot),
        "expected dot notation in {dot_val}"
    );

    // Non-trace atoms and disabled settings return None.
    assert_eq!(
        iso.evaluate_single_trace(&open(vec![gamma!(iso_vec("p1", Bar))]), &settings),
        None
    );
    assert_eq!(
        iso.evaluate_single_trace(&metric(Bar, "a", "b"), &settings),
        None
    );
    let disabled = AlgebraSettings {
        gamma: Some(
            GammaSimplifySettings::default()
                .with_scheme(GammaScheme::Bmhv(iso))
                .without_trace_evaluation(),
        ),
        ..Default::default()
    };
    assert_eq!(iso.evaluate_single_trace(&tr1, &disabled), None);
}

/// Typed per-summand free-slot inference rejects scope aliasing, mismatched
/// summands, cross-space index reuse, concrete indices, multiplicity > 2, and
/// explicit slots inside powers, while accepting compatible sums.
#[test]
fn infer_word_free_indices_hardening_guards() {
    test_initialize();
    let bar4 = Minkowski {}.new_rep(4);
    let a = Atom::var(symbol!("bmhv_ct_scope::a"));
    let b = Atom::var(symbol!("bmhv_ct_scope::b"));
    let ext = Atom::var(symbol!("bmhv_ct_scope::ext"));
    let p = tensor_symbol!("bmhv_ct_scope::p");
    let q = tensor_symbol!("bmhv_ct_scope::q");

    // 1. Nested Add local dummy reused by a spectator factor -> declined.
    let nested = function!(p, bar4.to_symbolic([a.clone()]))
        * function!(q, bar4.to_symbolic([a.clone()]))
        + function!(p, bar4.to_symbolic([ext.clone()]))
            * function!(q, bar4.to_symbolic([ext.clone()]));
    let spectator = function!(p, bar4.to_symbolic([a.clone()]));
    assert!(BmhvSpaces::infer_word_free_indices((&nested * &spectator).as_view()).is_none());

    // 2. Mismatched free slots across Add summands -> declined.
    let mismatch =
        function!(p, bar4.to_symbolic([a.clone()])) + function!(p, bar4.to_symbolic([b.clone()]));
    assert!(BmhvSpaces::infer_word_free_indices(mismatch.as_view()).is_none());

    // 3. Bare index payload reused across distinct (rep, dimension) spaces -> declined.
    let cross_space =
        function!(p, spaces().slot(Full, a.clone())) * function!(q, spaces().slot(Bar, a.clone()));
    assert!(BmhvSpaces::infer_word_free_indices(cross_space.as_view()).is_none());

    // 4. Concrete cind(0) slot -> declined.
    let cind0 = FunctionBuilder::new(AIND_SYMBOLS.cind)
        .add_arg(Atom::num(0))
        .finish();
    let concrete = function!(p, bar4.to_symbolic([cind0]));
    assert!(BmhvSpaces::infer_word_free_indices(concrete.as_view()).is_none());

    // 5. Multiplicity > 2 -> declined.
    let triple = function!(p, bar4.to_symbolic([a.clone()]))
        * function!(q, bar4.to_symbolic([a.clone()]))
        * function!(
            tensor_symbol!("bmhv_ct_scope::r"),
            bar4.to_symbolic([a.clone()])
        );
    assert!(BmhvSpaces::infer_word_free_indices(triple.as_view()).is_none());

    // 6. Explicit slot inside Pow -> declined.
    let in_pow = function!(p, bar4.to_symbolic([a.clone()])).pow(2);
    assert!(BmhvSpaces::infer_word_free_indices(in_pow.as_view()).is_none());

    // 7. Compatible sum with matching free slot `ext` and independent local dummies -> accepted.
    let r = tensor_symbol!("bmhv_ct_scope::r");
    let valid = function!(p, bar4.to_symbolic([ext.clone()]))
        * function!(q, bar4.to_symbolic([a.clone()]))
        * function!(r, bar4.to_symbolic([a]))
        + function!(p, bar4.to_symbolic([ext.clone()]))
            * function!(q, bar4.to_symbolic([b.clone()]))
            * function!(r, bar4.to_symbolic([b]));
    assert_eq!(
        BmhvSpaces::infer_word_free_indices(valid.as_view()),
        Some(vec![ext])
    );
}

/// `SymbolicTensor::evaluate_closed_traces` works across all `GammaScheme`s
/// (`Bmhv`, `FourDimensional`, `AnticommutingGamma5Pairs`, and `Larin`),
/// reducing closed traces and explicit-spinor loops while leaving open chains,
/// outer Levi-Civita tensors, `Pow` subtrees, and ambiguous NDR traces intact.
#[test]
fn symbolic_tensor_evaluate_closed_traces_supports_all_schemes() {
    test_initialize();

    // 1. BMHV: reduces hatted axial trace via `SymbolicTensor::evaluate_closed_traces`.
    let bmhv_settings = bmhv_settings();
    let bmhv_expr =
        trace!(bis!(4); [gamma5!(), gamma!(slot(Hat, "sm1")), gamma5!(), gamma!(slot(Hat, "sm2"))]);
    let bmhv_tensor = SymbolicTensor::infer(bmhv_expr).unwrap();
    assert_eq!(
        bmhv_tensor
            .evaluate_closed_traces(&bmhv_settings, None)
            .unwrap()
            .expression()
            .expand(),
        Atom::num(4) * ETS.metric_literal(slot(Hat, "sm1"), slot(Hat, "sm2"))
    );

    // 2. FourDimensional: evaluates both pre-collected `trace(...)` and
    // explicit-spinor closed loops while leaving open chains, outer `eps`,
    // and `Pow` subtrees untouched.
    let four_d = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::FourDimensional)),
        ..Default::default()
    };
    let a = mink!(4, symbol!("st_4d::a"));
    let b = mink!(4, symbol!("st_4d::b"));
    let open_chain = separate_gamma("o1", "o2", mink!(4, symbol!("st_4d::o")));
    let outer_eps = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_arg(mink!(4, symbol!("st_4d::e1")))
        .add_arg(mink!(4, symbol!("st_4d::e2")))
        .add_arg(mink!(4, symbol!("st_4d::e3")))
        .add_arg(mink!(4, symbol!("st_4d::e4")))
        .finish();
    let closed_loop = separate_gamma("l1", "l2", a.clone()) * separate_gamma("l2", "l1", b.clone());
    let precollected = trace!(bis!(4); [gamma!(a.clone()), gamma!(b.clone())]);
    let mixed = &open_chain * &outer_eps * (&closed_loop + &precollected);
    let reduced = SymbolicTensor::infer(mixed)
        .unwrap()
        .evaluate_closed_traces(&four_d, None)
        .unwrap();
    assert!(!contains_head(
        reduced.expression().as_view(),
        SPENSO_TAG.trace
    ));
    assert!(contains_head(reduced.expression().as_view(), AGS.gamma));
    assert!(contains_head(
        reduced.expression().as_view(),
        *EPSILON_SYMBOL
    ));
    let expected_4d =
        &open_chain * &outer_eps * (Atom::num(8) * ETS.metric_literal(a.clone(), b.clone()));
    assert_eq!(reduced.expression().expand(), expected_4d.expand());

    // Pow subtree is skipped under non-BMHV schemes too.
    let pow_trace = trace!(bis!(4); [gamma!(a.clone()), gamma!(b.clone())]).pow(2);
    let pow_reduced = SymbolicTensor::infer(pow_trace.clone())
        .unwrap()
        .evaluate_closed_traces(&four_d, None)
        .unwrap();
    assert_eq!(pow_reduced.expression(), &pow_trace);

    // 3. NDR: even-γ5 d-dim trace reduces, while an ambiguous single-γ5 d-dim
    // trace is left untouched.
    let ndr = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Ndr)),
        ..Default::default()
    };
    let ndr_rep = Minkowski {}.new_rep(symbol!("st_ndr::d"));
    let mu = ndr_rep.to_symbolic([Atom::var(symbol!("st_ndr::mu"))]);
    let nu = ndr_rep.to_symbolic([Atom::var(symbol!("st_ndr::nu"))]);
    let even_ndr = trace!(bis!(4); [gamma5!(), gamma!(mu.clone()), gamma5!(), gamma!(nu.clone())]);
    let even_reduced = SymbolicTensor::infer(even_ndr)
        .unwrap()
        .evaluate_closed_traces(&ndr, None)
        .unwrap();
    assert_eq!(
        even_reduced.expression().expand(),
        Atom::num(-4) * ETS.metric_literal(mu, nu)
    );
    let ambiguous_ndr = trace!(bis!(4); [
        gamma5!(),
        gamma!(ndr_rep.to_symbolic([Atom::var(symbol!("st_ndr::m1"))])),
        gamma!(ndr_rep.to_symbolic([Atom::var(symbol!("st_ndr::m2"))])),
        gamma!(ndr_rep.to_symbolic([Atom::var(symbol!("st_ndr::m3"))])),
        gamma!(ndr_rep.to_symbolic([Atom::var(symbol!("st_ndr::m4"))])),
    ]);
    let ambiguous_reduced = SymbolicTensor::infer(ambiguous_ndr.clone())
        .unwrap()
        .evaluate_closed_traces(&ndr, None)
        .unwrap();
    assert_eq!(ambiguous_reduced.expression(), &ambiguous_ndr);

    // 4. Larin: explicit-spinor closed loop with `Larin::axial_current`
    // evaluates while preserving an adjacent open chain.
    let larin = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
        ..Default::default()
    };
    let larin_rep = Minkowski {}.new_rep(symbol!("st_larin::d"));
    let lmu = larin_rep.to_symbolic([Atom::var(symbol!("st_larin::mu"))]);
    let lnu = larin_rep.to_symbolic([Atom::var(symbol!("st_larin::nu"))]);
    let lrho = larin_rep.to_symbolic([Atom::var(symbol!("st_larin::rho"))]);
    let lsig = larin_rep.to_symbolic([Atom::var(symbol!("st_larin::sig"))]);
    let axial = FunctionBuilder::new(Larin::axial_symbol())
        .add_arg(spin_slot("la1"))
        .add_arg(spin_slot("la2"))
        .add_arg(lmu.clone())
        .finish();
    let larin_loop = axial
        * separate_gamma("la2", "la3", lnu.clone())
        * separate_gamma("la3", "la4", lrho.clone())
        * separate_gamma("la4", "la1", lsig.clone());
    let larin_open = separate_gamma(
        "lo1",
        "lo2",
        larin_rep.to_symbolic([Atom::var(symbol!("st_larin::o"))]),
    );
    let larin_expr = &larin_open * &larin_loop;
    let larin_reduced = SymbolicTensor::infer(larin_expr)
        .unwrap()
        .evaluate_closed_traces(&larin, None)
        .unwrap();
    let larin_expected = &larin_open
        * SymbolicTensor::infer(larin_loop)
            .unwrap()
            .simplify_algebra(&larin)
            .unwrap()
            .expression();
    assert!(!contains_head(
        larin_reduced.expression().as_view(),
        SPENSO_TAG.trace
    ));
    assert_eq!(larin_reduced.expression().expand(), larin_expected.expand());
}

/// Evaluated traces keep hygienic private bindings: typed products keep
/// equal generated dummies apart, a scoped binding may reuse the label of a
/// loop's summed index, and `collect_dummies` merges values which differ only
/// by their generated dummies.
#[test]
fn evaluated_traces_compose_through_live_private_bindings() {
    test_initialize();
    let settings = bmhv_settings();
    let evaluate = |expression: &Atom, reserved: Option<AtomView<'_>>| {
        SymbolicTensor::infer(expression.clone())
            .unwrap()
            .evaluate_closed_traces(&settings, reserved)
            .unwrap()
    };
    let canonical_tensor = |tensor: &SymbolicTensor<PartialStructure>| {
        tensor
            .expanded(None, false)
            .unwrap()
            .canonize()
            .unwrap()
            .into_expression()
    };

    // The same value under other ports repeats the generated dummies. The
    // typed product still equals the product of traces evaluated at once.
    let open_loop = |start: &str, end: &str, left: &str, right: &str| {
        separate_gamma(start, end, slot(Full, left)) * separate_gamma(end, start, slot(Full, right))
    };
    let first_loop = open_loop("b0", "b1", "mu", "nu");
    let second_loop = open_loop("b2", "b3", "rho", "sigma");
    let first = evaluate(&first_loop, None);
    let relabelled = [("mu", "rho"), ("nu", "sigma")]
        .into_iter()
        .fold(first.expression().clone(), |value, (from, to)| {
            value.replace(index(from)).with(index(to))
        });
    let second = SymbolicTensor::infer(relabelled).unwrap();
    let product = first.try_mul(&second).unwrap();
    let at_once = evaluate(&(&first_loop * &second_loop), None);
    assert_same(&canonical_tensor(&product), &canonical_tensor(&at_once));

    // A typed product leaves a pair closed inside a sum its own scope, so the
    // sum may bind the label which the loop sums. The loop is still evaluated.
    let summed_loop = |name: &str| {
        separate_gamma("c0", "c1", slot(Bar, name))
            * separate_gamma("c1", "c2", vector("p0", Bar))
            * separate_gamma("c2", "c3", slot(Bar, name))
            * separate_gamma("c3", "c0", vector("p1", Bar))
    };
    let scoped = {
        let at = |head: &str| function!(vector_symbol(head), slot(Bar, "a"));
        SymbolicTensor::infer(at("p2") * at("p3") + index("x")).unwrap()
    };
    let [shadowed, separate] = ["a", "b"].map(|name| {
        let product = SymbolicTensor::infer(summed_loop(name))
            .unwrap()
            .try_mul(&scoped)
            .unwrap();
        let evaluated = product.evaluate_closed_traces(&settings, None).unwrap();
        assert!(
            !contains_head(evaluated.expression().as_view(), AGS.gamma),
            "closed loop kept beside a scope binding `a`: {} from {}",
            evaluated.expression(),
            product.expression()
        );
        canonical_tensor(&evaluated)
    });
    assert_same(&shadowed, &separate);

    // Another evaluation chooses other dummies, which are collected explicitly.
    let renamed = evaluate(&first_loop, Some(first.expression().as_view()));
    assert_ne!(first.expression(), renamed.expression());
    let collected = first
        .try_add(&renamed)
        .unwrap()
        .expanded(None, false)
        .unwrap()
        .collect_dummies()
        .unwrap();
    assert_same(
        &collected.into_expression(),
        &(Atom::num(2) * first.expression()),
    );
}

/// Compact and concrete spinor ports are independent matrix axes: two of them
/// written alike are not a contraction, so no closed loop joins them.
#[test]
fn compact_and_concrete_spinor_ports_never_close_a_trace() {
    test_initialize();
    let settings = bmhv_settings();
    let component = FunctionBuilder::new(AIND_SYMBOLS.cind)
        .add_arg(Atom::num(1))
        .finish();
    let named = spin_slot("compact_inner");
    let matrix = |start: &Atom, end: &Atom, argument: Atom| {
        FunctionBuilder::new(AGS.gamma)
            .add_arg(start)
            .add_arg(end)
            .add_arg(argument)
            .finish()
    };
    let concrete = Bispinor {}.new_rep(4).to_symbolic([component]);
    for port in [bis!(4), concrete] {
        let words = [
            matrix(&port, &port, slot(Full, "mu")),
            matrix(&port, &port, vector("p0", Full)),
            matrix(&port, &port, slot(Bar, "mu")),
            FunctionBuilder::new(AGS.projp)
                .add_arg(&port)
                .add_arg(&port)
                .finish(),
            matrix(&port, &named, vector("p0", Full)) * matrix(&named, &port, vector("p1", Full)),
            matrix(&port, &named, vector("p0", Bar)) * matrix(&named, &port, vector("p1", Bar)),
        ];
        for word in words {
            let factors: Vec<_> = match word.as_view() {
                AtomView::Mul(product) => product.iter().collect(),
                factor => vec![factor],
            };
            let memo = WordMemo::new(&settings);
            let dummies = ParseState::<AbstractIndex>::default();
            let labels = SplitLabels::private(&dummies);
            assert_eq!(spaces().full_cycles(&factors, &labels), None, "{word}");
            assert_eq!(
                spaces().evaluate_dirac_words(&factors, &labels, true, &memo),
                None,
                "{word}"
            );
        }
    }

    let gamma = matrix(&bis!(4), &bis!(4), slot(Full, "mu"));
    let tensor = SymbolicTensor::infer(gamma.clone()).unwrap();
    assert_eq!(tensor.rank(), 3);
    for scheme in [GammaScheme::Bmhv(spaces()), GammaScheme::FourDimensional] {
        let settings = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default().with_scheme(scheme)),
            ..Default::default()
        };
        let evaluated = tensor.evaluate_closed_traces(&settings, None).unwrap();
        assert_eq!(evaluated.expression(), &gamma);
        assert_eq!(evaluated.rank(), 3);
    }
    // The barred and hatted parts of a full matrix cannot name a common compact
    // port, so the algebra may decline such a matrix, but never drops it.
    if let Ok(reduced) = tensor.simplify_algebra(&settings) {
        assert!(!reduced.expression().is_zero(), "an open gamma vanished");
    }
}

/// A contraction closed inside an exponent is private to it, so it may share
/// its label with a pair which a loop beside the power sums.
#[test]
fn exponent_bindings_do_not_block_a_loop_with_the_same_label() {
    test_initialize();
    let settings = bmhv_settings();
    let exponential = |name: &str| {
        let at = |head: &str| function!(vector_symbol(head), slot(Bar, name));
        index("E").pow(at("p2") * at("p3"))
    };
    let summed_loop = separate_gamma("e0", "e1", slot(Bar, "a"))
        * separate_gamma("e1", "e2", vector("p0", Bar))
        * separate_gamma("e2", "e3", slot(Bar, "a"))
        * separate_gamma("e3", "e0", vector("p1", Bar));
    let bare_loop = SymbolicTensor::infer(summed_loop.clone())
        .unwrap()
        .evaluate_closed_traces(&settings, None)
        .unwrap();
    for name in ["a", "b"] {
        let power = exponential(name);
        let evaluated = SymbolicTensor::infer(&summed_loop * &power)
            .unwrap()
            .evaluate_closed_traces(&settings, None)
            .unwrap();
        assert!(
            !contains_head(evaluated.expression().as_view(), AGS.gamma),
            "loop kept beside {power}: {}",
            evaluated.expression()
        );
        assert_same(evaluated.expression(), &(bare_loop.expression() * &power));
    }
}

/// Closed-trace evaluation leaves a projection `Π` which shares an index with
/// the loop outside the evaluated trace, and the remaining algebra still
/// agrees with direct simplification.
#[test]
fn evaluate_closed_traces_keeps_projections_connected_to_the_loop() {
    test_initialize();
    let settings = bmhv_settings();
    let mixed_loop =
        separate_gamma("j0", "j1", slot(Full, "mu")) * separate_gamma("j1", "j0", slot(Bar, "nu"));
    let sub_loop =
        separate_gamma("j0", "j1", slot(Bar, "x")) * separate_gamma("j1", "j0", vector("p0", Bar));
    let cases = [
        (&mixed_loop, vec![embedding(Bar, "mu", "x")]),
        (&mixed_loop, vec![embedding(Hat, "mu", "y")]),
        (
            &sub_loop,
            vec![embedding(Bar, "rho", "x"), embedding(Bar, "rho", "z")],
        ),
    ];
    for (closed_loop, projections) in cases {
        let input = projections
            .iter()
            .fold(closed_loop.clone(), |product, factor| product * factor);
        let traced = SymbolicTensor::infer(input.clone())
            .unwrap()
            .evaluate_closed_traces(&settings, None)
            .unwrap();
        let expression = traced.expression();
        assert!(!contains_head(expression.as_view(), AGS.gamma));
        for projection in &projections {
            assert!(
                expression.contains(projection),
                "{projection} was absorbed in {expression}"
            );
        }
        let finished = traced
            .simplify_algebra(&settings)
            .unwrap()
            .into_expression();
        assert_same(&canonical(&finished), &canonical(&simplify(&input)));
    }
}

/// The arguments of a scalar head, and of a function which is no tensor, are
/// opaque data. They are neither evaluated, renamed nor counted as uses of the
/// indices beside them.
#[test]
fn evaluate_closed_traces_keeps_opaque_metadata() {
    test_initialize();
    let word = |space| {
        closed(vec![
            gamma!(slot(space, "a")),
            gamma!(vector("p0", Bar)),
            gamma!(slot(space, "a")),
            gamma!(vector("p1", Bar)),
        ])
    };
    let summed_loop = separate_gamma("s0", "s1", slot(Bar, "a"))
        * separate_gamma("s1", "s2", vector("p0", Bar))
        * separate_gamma("s2", "s3", slot(Bar, "a"))
        * separate_gamma("s3", "s0", vector("p1", Bar));
    let evaluate = |expression: &Atom, settings: &AlgebraSettings| {
        SymbolicTensor::infer(expression.clone())
            .unwrap()
            .evaluate_closed_traces(settings, None)
            .unwrap()
            .into_expression()
    };
    let scalar = symbol!("bmhv_ct::opaque_scalar"; Scalar);
    let payloads = [word(Full), word(Bar), summed_loop.clone(), slot(Bar, "a")];
    let mut metadata: Vec<Atom> = [scalar, SPENSO_TAG.pure_scalar]
        .into_iter()
        .flat_map(|head| payloads.iter().map(move |payload| function!(head, payload)))
        .collect();
    metadata.push(function!(symbol!("bmhv_ct::opaque_untagged"), word(Full)));
    for settings in [bmhv_settings(), default_settings()] {
        let bare = evaluate(&summed_loop, &settings);
        assert!(!contains_head(bare.as_view(), AGS.gamma));
        for metadata in &metadata {
            assert_eq!(&evaluate(metadata, &settings), metadata);
            // The same label beside the metadata is an independent use.
            assert_same(
                &evaluate(&(&summed_loop * metadata), &settings),
                &(&bare * metadata),
            );
        }
    }
}

/// Opaque data inside a word, an argument of a slashed vector or the weight of a
/// matrix, keeps its index-shaped payload through canonicalization, restoration and the
/// renaming of generated dummies, also for a label which is free in the word.
#[test]
fn memoised_words_restore_opaque_metadata_verbatim() {
    test_initialize();
    let settings = bmhv_settings();
    let scalar = symbol!("bmhv_ct::word_metadata"; Scalar);
    // A payload label in the range reserved for canonical free labels.
    let reserved = spaces().slot(Full, Atom::num((1i64 << 40) + (1i64 << 30)));
    let bar = spaces().bar_rep().to_symbolic([]);
    let full_trace = closed(vec![gamma!(slot(Full, "a")), gamma!(slot(Full, "a"))]);
    let free = slot(Full, "mu");
    for payload in [free.clone(), slot(Bar, "hidden"), reserved, full_trace] {
        let metadata = function!(scalar, payload);
        let marked = function!(vector_symbol("p0"), &metadata, &bar);
        let plain = function!(vector_symbol("p0"), &bar);
        let words = [
            (gamma!(free.clone()), marked, Atom::one()),
            (&metadata * gamma!(free.clone()), plain, metadata.clone()),
        ];
        for (matrix, vector, weight) in words {
            let evaluated = SymbolicTensor::infer(closed(vec![matrix, gamma!(vector.clone())]))
                .unwrap()
                .evaluate_closed_traces(&settings, None)
                .unwrap();
            let expected = Atom::num(4) * weight * BmhvSpaces::embedding(free.clone(), vector);
            assert_same(evaluated.expression(), &expected);
        }
    }

    // Outside BMHV: a payload label equal to the free index of the word.
    let free = mink!(4, index("mu"));
    let marked = |port| {
        function!(
            vector_symbol("p0"),
            function!(scalar, mink!(4, index("mu"))),
            port
        )
    };
    let evaluated =
        SymbolicTensor::infer(closed(vec![gamma!(free.clone()), gamma!(marked(mink!(4)))]))
            .unwrap()
            .evaluate_closed_traces(&default_settings(), None)
            .unwrap();
    assert_same(evaluated.expression(), &(Atom::num(4) * marked(free)));
}

/// `evaluate_closed_traces` keeps the reading cut of an ordered KKS trace and
/// closes a loop through a separate Larin pseudoscalar.
#[test]
fn evaluate_closed_traces_reads_ordered_kks_and_larin_pseudoscalar_words() {
    test_initialize();
    let rep = Minkowski {}.new_rep(symbol!("st_axial::d"));
    let port = |name: &str| rep.to_symbolic([Atom::var(symbol!(&format!("st_axial::{name}")))]);
    let names = ["m1", "m2", "m3", "m4"];
    let settings = |scheme| AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(scheme)),
        ..Default::default()
    };
    let check = |input: &Atom, settings: &AlgebraSettings| {
        let open_line = separate_gamma("ax_i", "ax_j", port("o"));
        let evaluated = SymbolicTensor::infer(input * &open_line)
            .unwrap()
            .evaluate_closed_traces(settings, None)
            .unwrap();
        let expression = evaluated.expression();
        assert!(
            !contains_head(expression.as_view(), SPENSO_TAG.trace)
                && !contains_head(expression.as_view(), Larin::pseudoscalar_symbol()),
            "unevaluated trace in {expression}"
        );
        assert!(expression.contains(&open_line));
        let expected = simplify_with(input, settings);
        assert!(!expected.is_zero());
        assert_same(&canonical(expression), &canonical(&(expected * &open_line)));
    };

    let mut factors = vec![gamma5!()];
    factors.extend(names.map(|name| gamma!(port(name))));
    let kks = settings(GammaScheme::Kks);
    check(
        &shadowing::trace_ordered(bis!(4), factors.iter().cloned()),
        &kks,
    );
    // Without the reading cut the same word is ambiguous and stays.
    let cyclic = closed(factors);
    let kept = SymbolicTensor::infer(cyclic.clone())
        .unwrap()
        .evaluate_closed_traces(&kks, None)
        .unwrap();
    assert_eq!(kept.expression(), &cyclic);

    let pseudoscalar = FunctionBuilder::new(Larin::pseudoscalar_symbol())
        .add_arg(symbol!("st_axial::d"))
        .add_arg(spin_slot("ps0"))
        .add_arg(spin_slot("ps1"))
        .finish();
    let larin_loop = names
        .iter()
        .enumerate()
        .fold(pseudoscalar, |product, (position, name)| {
            let start = format!("ps{}", position + 1);
            let end = format!("ps{}", (position + 2) % 5);
            product * separate_gamma(&start, &end, port(name))
        });
    check(&larin_loop, &settings(GammaScheme::Larin));
}
