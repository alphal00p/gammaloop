use std::slice;
use std::sync::Barrier;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;
use std::time::Duration;

use spenso::structure::abstract_index::AIND_SYMBOLS;
use symbolica::atom::{NamespacedSymbol, SymbolAttribute, SymbolBuilder};

use super::*;
use crate::dirac::simplify::{WordMemo, global_word_memo_count_for, word_memo_test_switch};
use crate::epsilon::EpsilonConvention;
use crate::tensor::{AlgebraContraction, ReductionStatus};

fn simplify_memo_off(expression: &Atom) -> Atom {
    let _guard = word_memo_test_switch::disable_word_memo();
    simplify(expression)
}

fn simplify_global_memo_off(expression: &Atom, settings: &AlgebraSettings) -> Atom {
    let _guard = word_memo_test_switch::disable_global_memo();
    simplify_with(expression, settings)
}

/// `words` written as separate Dirac matrices (`gamma`, `gamma5`, `P+`, `P-`)
/// with explicit spinor indices, as a vertex-and-propagator numerator is.
fn separate_explicit(words: &[Vec<Spec>]) -> Atom {
    let mut product = Atom::one();
    for (w, word) in words.iter().enumerate() {
        let spin = |n: usize| bis!(4, symbol!(&format!("bmhv_wm::t{w}_{}", n % word.len())));
        for (n, spec) in word.iter().enumerate() {
            let factor = match spec {
                Spec::Slash(space, k) => FunctionBuilder::new(AGS.gamma)
                    .add_arg(spin(n))
                    .add_arg(spin(n + 1))
                    .add_arg(vector(&format!("p{k}"), *space))
                    .finish(),
                Spec::Summed(space, k) => FunctionBuilder::new(AGS.gamma)
                    .add_arg(spin(n))
                    .add_arg(spin(n + 1))
                    .add_arg(slot(*space, &format!("a{k}")))
                    .finish(),
                Spec::Shared(k) => FunctionBuilder::new(AGS.gamma)
                    .add_arg(spin(n))
                    .add_arg(spin(n + 1))
                    .add_arg(slot(Full, &format!("m{k}")))
                    .finish(),
                Spec::Gamma5 => FunctionBuilder::new(AGS.gamma5)
                    .add_arg(spin(n))
                    .add_arg(spin(n + 1))
                    .finish(),
                Spec::Projector(plus) => {
                    FunctionBuilder::new(if *plus { AGS.projp } else { AGS.projm })
                        .add_arg(spin(n))
                        .add_arg(spin(n + 1))
                        .finish()
                }
            };
            product *= factor;
        }
    }
    product
}

fn spin_slot(name: &str) -> Atom {
    bis!(4, symbol!(&format!("bmhv_wm::{name}")))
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

/// Closed loops of separate matrices are evaluated once per distinct word.
/// Two copies of a chiral word (different spinor and summed labels) produce
/// one per-call memo entry and a Dirac-free product; when joined by a shared
/// free full index (`tr(gamma^m X) tr(gamma_m X)`), the indexed-power guard
/// falls back safely and still matches the oracle and the traces written at once.
#[test]
fn closed_separate_words_are_evaluated_once_and_match_the_oracle() {
    test_initialize();
    let mut seed = 0x5eed_00b2;
    for dimension in [6, 8] {
        let kinematics = Kinematics::new(dimension, 4, &mut seed);
        let mut words = vec![vec![
            Spec::Slash(Full, 0),
            Spec::Slash(Full, 1),
            Spec::Projector(false),
            Spec::Summed(Full, 0),
            Spec::Slash(Bar, 2),
            Spec::Summed(Full, 0),
            Spec::Gamma5,
            Spec::Slash(Hat, 3),
        ]];
        for _ in 0..4 {
            let length = 4 + 2 * next(&mut seed, 3) as usize;
            words.push(random_word(&mut seed, length, 1, 0, 0));
        }
        for word in words {
            for shared in [false, true] {
                let mut word = word.clone();
                if shared {
                    let at = next(&mut seed, word.len() as u64 + 1) as usize;
                    word.insert(at, Spec::Shared(0));
                }
                let copy = word
                    .iter()
                    .map(|spec| match spec {
                        Spec::Summed(space, n) => Spec::Summed(*space, n + 10),
                        other => *other,
                    })
                    .collect();
                let words = [word, copy];
                let separate = separate_explicit(&words);
                let joined = simplify(&separate);
                assert!(
                    !leaves_full_dimension(&joined),
                    "a joined word left the full dimension: {joined}"
                );
                let expected = Atom::num(kinematics.oracle_trace_product(&words))
                    / Atom::num(1i64 << projector_count(&words));
                assert_same(&kinematics.scalar(joined.as_view()), &expected);
                let at_once = simplify(&(trace_of(&words[0]) * trace_of(&words[1])));
                assert_same(&canonical(&joined), &canonical(&at_once));
                assert_same(
                    &canonical(&joined),
                    &canonical(&simplify_memo_off(&separate)),
                );

                let AtomView::Mul(factors) = separate.as_view() else {
                    panic!("expected a product of separate matrices");
                };
                let factors: Vec<_> = factors.iter().collect();
                let settings = bmhv_settings();
                let memo = WordMemo::new(&settings);
                let tensor = SymbolicTensor::infer(separate.clone()).unwrap();
                let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([&tensor]);
                let labels = SplitLabels::private(&dummies);
                let evaluated = spaces().evaluate_dirac_words(&factors, &labels, true, &memo);
                if shared {
                    continue;
                }
                let evaluated = evaluated.expect("two closed words");
                assert_eq!(memo.len(), 1, "expected one memo entry: {separate}");
                assert!(!memo.is_empty());
                let mut dirac = false;
                evaluated.visitor(&mut |node| {
                    dirac |= matches!(node, AtomView::Fun(f)
                        if [AGS.gamma, AGS.gamma5, AGS.projp, AGS.projm].contains(&f.get_symbol()));
                    !dirac
                });
                assert!(!dirac, "a Dirac matrix survived in {evaluated}");
            }
        }
    }
}

/// Open lines of separate matrices are memoised once per distinct line and
/// agree with the chain written at once and the Clifford oracle.
#[test]
fn open_separate_lines_are_evaluated_once_and_match_the_chain_at_once() {
    test_initialize();
    let mut seed = 0x5eed_00b3;
    let kinematics = Kinematics::new(6, 4, &mut seed);
    let mut words = vec![vec![
        Spec::Slash(Full, 0),
        Spec::Summed(Full, 0),
        Spec::Slash(Bar, 1),
        Spec::Projector(true),
        Spec::Summed(Full, 0),
        Spec::Slash(Full, 2),
    ]];
    for _ in 0..4 {
        let length = 2 + next(&mut seed, 4) as usize;
        words.push(random_word(&mut seed, length, 0, 1, 0));
    }
    for word in words {
        let spin = |n: usize| {
            if n == 0 {
                bis!(4, symbol!("bmhv_test::i"))
            } else if n == word.len() {
                bis!(4, symbol!("bmhv_test::j"))
            } else {
                bis!(4, symbol!(&format!("bmhv_wm::o{n}")))
            }
        };
        let closed_form = separate_explicit(slice::from_ref(&word));
        let AtomView::Mul(factors) = closed_form.as_view() else {
            panic!("expected a product of matrices");
        };
        let rename: Vec<(Atom, Atom)> = (0..word.len())
            .map(|n| (bis!(4, symbol!(&format!("bmhv_wm::t0_{n}"))), spin(n)))
            .collect();
        let mut separate = Atom::one();
        for factor in factors.iter() {
            let mut factor = factor.to_owned();
            if let AtomView::Fun(function) = factor.as_view()
                && [AGS.gamma, AGS.gamma5, AGS.projp, AGS.projm].contains(&function.get_symbol())
            {
                let mut arguments: Vec<Atom> = function.iter().map(|arg| arg.to_owned()).collect();
                let end_label = rename
                    .iter()
                    .position(|(from, _)| *from == arguments[1])
                    .unwrap();
                arguments[0] = rename
                    .iter()
                    .find(|(from, _)| *from == arguments[0])
                    .map(|(_, to)| to.clone())
                    .unwrap();
                arguments[1] = if end_label == 0 {
                    spin(word.len())
                } else {
                    rename[end_label].1.clone()
                };
                factor = FunctionBuilder::new(function.get_symbol())
                    .add_args(&arguments)
                    .finish();
            }
            separate *= factor;
        }
        let at_once = open(word.iter().map(|spec| Kinematics::atom(*spec)).collect());
        let joined = simplify(&separate);
        assert!(
            !leaves_full_dimension(&joined),
            "a joined chain left the full dimension: {joined}"
        );
        assert_eq!(
            kinematics.chain_value(&joined),
            kinematics.chain_value(&simplify(&at_once)),
            "\nword {word:?}\nseparate {separate}\njoined {joined}"
        );
        assert_eq!(
            kinematics.chain_value(&joined),
            kinematics.chain_value(&simplify_memo_off(&separate)),
        );
    }

    // Two terms with the same open line under renamed summed indices hit once.
    let line = |label: &str| {
        separate_gamma("i", "k1", slot(Full, label))
            * separate_gamma("k1", "k2", vector("p1", Bar))
            * separate_chiral(AGS.projm, "k2", "k3")
            * separate_gamma("k3", "j", slot(Full, label))
    };
    let settings = bmhv_settings();
    let memo = WordMemo::new(&settings);
    for label in ["a", "b"] {
        let term = line(label);
        let tensor = SymbolicTensor::infer(term.clone()).unwrap();
        let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([&tensor]);
        let labels = SplitLabels::private(&dummies);
        let AtomView::Mul(factors) = term.as_view() else {
            panic!("expected a product of matrices");
        };
        let factors: Vec<_> = factors.iter().collect();
        let value = spaces()
            .evaluate_dirac_words(&factors, &labels, true, &memo)
            .expect("an open line");
        assert_ne!(value, term);
    }
    assert_eq!(memo.len(), 1);
    let at_once = chain!(
        spin_slot("i"),
        spin_slot("j");
        vec![
            gamma!(slot(Full, "c")),
            gamma!(vector("p1", Bar)),
            projector(false),
            gamma!(slot(Full, "c")),
        ]
    );
    assert_same(
        &canonical(&simplify(&(line("a") + line("b")))),
        &canonical(&(Atom::num(2) * simplify(&at_once))),
    );
}

/// Slots carried through `Π` projections (including `Π(f, a) Π(f, b)` pairs),
/// metrics, and rank-one vectors match the Clifford oracle.
#[test]
fn word_partners_through_metrics_vectors_and_projections_match_the_oracle() {
    test_initialize();
    let mut seed = 0x5eed_00b4;
    for dimension in [6, 8] {
        let kinematics = Kinematics::new(dimension, 4, &mut seed);
        for space in [Bar, Hat] {
            let word = vec![
                Spec::Summed(space, 0),
                Spec::Slash(Full, 1),
                Spec::Projector(false),
                Spec::Summed(space, 0),
                Spec::Slash(Bar, 2),
                Spec::Summed(Full, 1),
                Spec::Gamma5,
                Spec::Summed(Full, 1),
            ];
            let words = [word];
            let separate = separate_explicit(&words);
            let joined_slot = slot(space, "z0");
            let through_proj = separate
                .replace(slot(space, "a0"))
                .once()
                .with(joined_slot.clone())
                * embedding(space, "f0", "a0")
                * embedding(space, "f0", "z0");
            let expected = Atom::num(kinematics.oracle_trace_product(&words))
                / Atom::num(1i64 << projector_count(&words));
            let value = simplify(&through_proj);
            assert!(
                !leaves_full_dimension(&value),
                "a joined word left the full dimension: {value}"
            );
            assert_same(&kinematics.scalar(value.as_view()), &expected);
            assert_same(&canonical(&value), &canonical(&simplify(&separate)));

            // Full matrix slot contracted with a rank-one vector component and metric.
            let p_comp = FunctionBuilder::new(vector_symbol("p1"))
                .add_arg(slot(Full, "u1"))
                .finish();
            let through_vec = separate
                .replace(vector("p1", Full))
                .once()
                .with(slot(Full, "u0"))
                * metric(Full, "u0", "u1")
                * p_comp;
            let vec_value = simplify(&through_vec);
            assert_same(&kinematics.scalar(vec_value.as_view()), &expected);
            assert_same(&canonical(&vec_value), &canonical(&simplify(&separate)));
        }
    }
}

/// Memoised values get fresh internal labels at each use, preserve `SplitLabels`
/// sharing for free full indices across summands, and never touch scalar
/// variables whose names match an internal slot dummy.
#[test]
fn memoised_values_get_fresh_internal_labels_and_share_free_full_splits() {
    test_initialize();
    let tensor = SymbolicTensor::infer(metric(Bar, "v", "x") * metric(Bar, "x", "w")).unwrap();
    let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([&tensor]);
    let private = SplitLabels::private(&dummies);
    let scalar_x = index("x");
    let value = &scalar_x * embedding(Bar, "f", "x") * metric(Bar, "x", "v");
    let free = [index("f"), index("v")];
    let first = spaces()
        .fresh_internal_indices(&value, &free, &[], &private)
        .unwrap();
    let second = spaces()
        .fresh_internal_indices(&value, &free, &[], &private)
        .unwrap();
    assert_ne!(first, second);
    for renamed in [&first, &second] {
        // The bare scalar factor `x` stays untouched while slot `mink(bar, x)` is renamed.
        assert!(
            renamed.contains(&scalar_x),
            "scalar variable altered in {renamed}"
        );
        let mut old_slot = false;
        renamed.visitor(&mut |node| {
            old_slot |= node == slot(Bar, "x").as_view();
            !old_slot
        });
        assert!(!old_slot, "internal slot survived in {renamed}");
        assert_same(&canonical(renamed), &canonical(&value));
    }

    // Two separate open lines differing only in a summed label with a shared
    // free full index cancel directly to zero without `canonize()`.
    let line = |summed: &str| {
        separate_gamma("i", "k1", slot(Full, "mu"))
            * separate_gamma("k1", "k2", slot(Full, summed))
            * separate_chiral(AGS.gamma5, "k2", "k3")
            * separate_gamma("k3", "j", slot(Full, summed))
    };
    let difference = line("a") - line("b");
    assert_eq!(simplify(&difference), Atom::Zero);
}

fn assert_twins_keep_their_values(dimension: usize, seed: &mut u64, twins: &[Vec<Spec>]) {
    let found = (0..32).find_map(|_| {
        let kinematics = Kinematics::new(dimension, 4, seed);
        let oracle: Vec<Atom> = twins
            .iter()
            .map(|word| {
                let words = slice::from_ref(word);
                Atom::num(kinematics.oracle_trace_product(words))
                    / Atom::num(1i64 << projector_count(words))
            })
            .collect();
        let distinct = oracle.iter().enumerate().all(|(i, a)| {
            oracle[i + 1..]
                .iter()
                .all(|b| (a - b).expand() != Atom::Zero)
        });
        distinct.then_some((kinematics, oracle))
    });
    let (kinematics, oracle) = found.expect("kinematics on which the twins differ");
    let sum = twins
        .iter()
        .map(|word| separate_explicit(slice::from_ref(word)))
        .fold(Atom::Zero, |acc, term| acc + term);
    let with_memo = simplify(&sum);
    let without_memo = simplify_memo_off(&sum);
    assert_same(&canonical(&with_memo), &canonical(&without_memo));
    let expected = oracle.iter().fold(Atom::Zero, |acc, value| acc + value);
    assert_same(&kinematics.scalar(with_memo.as_view()), &expected);
}

/// Words differing only by the space of one index, one slashed vector,
/// `gamma5` position, `P+` vs `P-`, or a free label name keep their own values.
#[test]
fn twins_differing_by_space_gamma5_position_or_chirality_keep_their_values() {
    test_initialize();
    let mut seed = 0x5eed_0a11;
    for dimension in [6, 8] {
        let summed = |space| {
            vec![
                Spec::Summed(space, 0),
                Spec::Slash(Full, 1),
                Spec::Summed(space, 0),
                Spec::Slash(Bar, 2),
                Spec::Slash(Full, 3),
                Spec::Slash(Bar, 0),
            ]
        };
        assert_twins_keep_their_values(
            dimension,
            &mut seed,
            &[summed(Bar), summed(Hat), summed(Full)],
        );
        let slashed = |space| {
            vec![
                Spec::Slash(space, 1),
                Spec::Summed(Full, 0),
                Spec::Slash(Bar, 2),
                Spec::Summed(Full, 0),
                Spec::Slash(Full, 3),
                Spec::Slash(Bar, 0),
            ]
        };
        assert_twins_keep_their_values(
            dimension,
            &mut seed,
            &[slashed(Bar), slashed(Hat), slashed(Full)],
        );

        let letters = [
            Spec::Slash(Bar, 0),
            Spec::Slash(Bar, 1),
            Spec::Slash(Full, 2),
            Spec::Slash(Bar, 3),
            Spec::Slash(Hat, 2),
            Spec::Slash(Hat, 1),
        ];
        let gamma5_at = |position: usize| {
            let mut word = letters.to_vec();
            word.insert(position, Spec::Gamma5);
            word
        };
        assert_twins_keep_their_values(dimension, &mut seed, &[gamma5_at(0), gamma5_at(1)]);

        let chiral = |plus| {
            vec![
                Spec::Slash(Bar, 0),
                Spec::Projector(plus),
                Spec::Slash(Bar, 1),
                Spec::Slash(Full, 2),
                Spec::Slash(Bar, 3),
                Spec::Slash(Hat, 2),
                Spec::Slash(Hat, 1),
            ]
        };
        assert_twins_keep_their_values(dimension, &mut seed, &[chiral(true), chiral(false)]);
    }

    // Open lines differing only by the name of a free label keep their labels.
    for space in [Bar, Full] {
        let external = |label: &str| {
            FunctionBuilder::new(vector_symbol("p4"))
                .add_arg(slot(space, label))
                .finish()
        };
        let line = |free: &str| {
            separate_gamma("i", "k1", slot(space, free))
                * separate_gamma("k1", "k2", vector("p1", Bar))
                * separate_chiral(AGS.projp, "k2", "k3")
                * separate_gamma("k3", "k4", slot(Full, "a"))
                * separate_gamma("k4", "k5", vector("p2", Hat))
                * separate_gamma("k5", "j", slot(Full, "a"))
        };
        let at_once = |free: &str| {
            chain!(
                spin_slot("i"),
                spin_slot("j");
                vec![
                    gamma!(slot(space, free)),
                    gamma!(vector("p1", Bar)),
                    projector(true),
                    gamma!(slot(Full, "c")),
                    gamma!(vector("p2", Hat)),
                    gamma!(slot(Full, "c")),
                ]
            )
        };
        let sum = line("mu") * external("nu") + line("nu") * external("mu");
        let with_memo = simplify(&sum);
        assert_same(&canonical(&with_memo), &canonical(&simplify_memo_off(&sum)));
        let first = simplify(&(at_once("mu") * external("nu")));
        let second = simplify(&(at_once("nu") * external("mu")));
        assert_same(&canonical(&with_memo), &canonical(&(&first + &second)));
        assert_ne!(canonical(&first), canonical(&second));
    }
}

/// Process-wide `GLOBAL_WORD_MEMO` reuses canonicalized templates across
/// distinct free index names and vector heads, while keeping distinct
/// `EpsilonConvention`, `AlgebraContraction`, and `BmhvSpaces` isolated.
#[test]
fn global_word_memo_reuses_canonical_templates_and_isolates_settings() {
    test_initialize();
    let iso = BmhvSpaces::new(symbol!("bmhv_wm_iso::d"), symbol!("bmhv_wm_iso::dh")).unwrap();
    let iso_settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(iso))),
        epsilon: true,
        ..Default::default()
    };
    let iso_slot =
        |space, name: &str| iso.slot(space, Atom::var(symbol!(&format!("bmhv_wm_iso::{name}"))));
    let iso_vec = |name: &str, space| {
        FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(&format!("bmhv_wm_iso::{name}")))
            .add_arg(LibraryRep::from(Minkowski {}).to_symbolic([iso.dimension(space)]))
            .finish()
    };

    let build_loop = |a: &str, b: &str, v1: &str, v2: &str| {
        separate_gamma("s0", "s1", iso_slot(Full, a))
            * separate_gamma("s1", "s2", iso_vec(v1, Bar))
            * separate_chiral(AGS.gamma5, "s2", "s3")
            * separate_gamma("s3", "s4", iso_slot(Full, b))
            * separate_gamma("s4", "s0", iso_vec(v2, Bar))
    };

    let before = global_word_memo_count_for(iso);
    let first = build_loop("alpha", "beta", "v1", "v2");
    let second = build_loop("rho", "sigma", "w1", "w2");
    let res_first = simplify_with(&first, &iso_settings);
    let after_first = global_word_memo_count_for(iso);
    let res_second = simplify_with(&second, &iso_settings);
    let after_second = global_word_memo_count_for(iso);

    assert_eq!(
        after_first,
        before + 1,
        "first distinct template inserts one global memo entry"
    );
    assert_eq!(
        after_second, after_first,
        "renamed free labels and vector heads reuse the same global memo entry"
    );
    assert_same(
        &canonical(&res_first),
        &canonical(&simplify_global_memo_off(&first, &iso_settings)),
    );
    assert_same(
        &canonical(&res_second),
        &canonical(&simplify_global_memo_off(&second, &iso_settings)),
    );

    // Distinct EpsilonConvention must not collide in GLOBAL_WORD_MEMO.
    let real_plus = iso_settings
        .clone()
        .with_epsilon_convention(EpsilonConvention::RealPlus);
    let res_imag = simplify_with(&first, &iso_settings);
    let res_real = simplify_with(&first, &real_plus);
    assert_same(
        &canonical(&res_real),
        &canonical(&simplify_global_memo_off(&first, &real_plus)),
    );
    assert_ne!(canonical(&res_imag), canonical(&res_real));

    // Distinct AlgebraContraction::Dots vs Fully must not collide.
    let dots_settings = AlgebraSettings {
        contract: AlgebraContraction::Dots,
        ..iso_settings.clone()
    };
    let simple_loop = separate_gamma("s0", "s1", iso_vec("q1", Bar))
        * separate_gamma("s1", "s2", iso_vec("q2", Bar))
        * separate_chiral(AGS.projp, "s2", "s0");
    let res_full = simplify_with(&simple_loop, &iso_settings);
    let res_dots = simplify_with(&simple_loop, &dots_settings);
    assert!(
        res_dots.contains_symbol(SPENSO_TAG.dot),
        "expected dot in {res_dots}"
    );
    assert!(
        !res_full.contains_symbol(SPENSO_TAG.dot),
        "unexpected dot in {res_full}"
    );

    // Distinct BmhvSpaces symbols must not collide.
    let other = BmhvSpaces::new(symbol!("bmhv_wm_other::d"), symbol!("bmhv_wm_other::dh")).unwrap();
    let other_settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(other))),
        epsilon: true,
        ..Default::default()
    };
    let other_loop = separate_gamma("s0", "s1", other.slot(Full, index("a")))
        * separate_gamma("s1", "s2", other.slot(Full, index("a")))
        * separate_chiral(AGS.projp, "s2", "s0");
    let res_other = simplify_with(&other_loop, &other_settings);
    assert_same(
        &res_other,
        &(Atom::num(2) * (Atom::num(4) + Atom::var(other.hat()))),
    );
}

/// Fixed coordinate basis vectors `δ(cind(i), mink(d))` are declined from
/// global vector canonicalization so distinct coordinates keep their signs.
#[test]
fn word_memo_declines_fixed_coordinate_basis_vectors() {
    test_initialize();
    let spaces = spaces();
    let basis = |coord: i64| {
        let cind = FunctionBuilder::new(AIND_SYMBOLS.cind)
            .add_arg(Atom::num(coord))
            .finish();
        FunctionBuilder::new(ETS.delta)
            .add_arg(cind)
            .add_arg(spaces.full_rep().to_symbolic([]))
            .finish()
    };
    let basis_trace = |coord: i64| {
        closed(vec![
            gamma!(basis(coord)),
            gamma!(basis(coord)),
            projector(true),
        ])
    };
    assert!(
        spaces
            .canonicalize_word_for_global_memo(&basis_trace(0), &[])
            .is_none(),
        "basis vectors must be declined from global vector canonicalization"
    );
    let basis_loop = |coord: i64| {
        separate_gamma("b0", "b1", basis(coord))
            * separate_gamma("b1", "b2", basis(coord))
            * separate_chiral(AGS.projp, "b2", "b0")
    };
    assert_same(&simplify(&basis_loop(0)), &Atom::num(2));
    assert_same(&simplify(&basis_loop(1)), &Atom::num(-2));
}

/// Concrete indices, linear rank-one heads, nested slots in vector prefixes,
/// and reserved canonical-range labels are declined safely from canonicalization.
#[test]
fn word_memo_declines_concrete_special_vectors_and_canonical_range_labels() {
    test_initialize();
    let spaces = spaces();

    let cind0 = FunctionBuilder::new(AIND_SYMBOLS.cind)
        .add_arg(Atom::num(0))
        .finish();
    let concrete_trace = closed(vec![
        gamma!(spaces.slot(Bar, cind0.clone())),
        gamma!(spaces.slot(Bar, cind0.clone())),
        projector(true),
    ]);
    assert!(
        spaces
            .canonicalize_word_for_global_memo(&concrete_trace, &[])
            .is_none(),
        "concrete cind slots must be declined from global canonicalization"
    );
    let concrete_loop = separate_gamma("c0", "c1", spaces.slot(Bar, cind0.clone()))
        * separate_gamma("c1", "c2", spaces.slot(Bar, cind0))
        * separate_chiral(AGS.projp, "c2", "c0");
    let AtomView::Mul(concrete_factors) = concrete_loop.as_view() else {
        panic!("expected a product of matrices");
    };
    let concrete_factors: Vec<_> = concrete_factors.iter().collect();
    let settings = bmhv_settings();
    let memo = WordMemo::new(&settings);
    let dummies = ParseState::<AbstractIndex>::default();
    let labels = SplitLabels::private(&dummies);
    assert_eq!(
        spaces.evaluate_dirac_words(&concrete_factors, &labels, true, &memo),
        None,
        "concrete cind slots must be declined by evaluate_dirac_words"
    );

    let linear_vec_sym = SymbolBuilder::new(NamespacedSymbol::parse("bmhv_wm::linear_vec"))
        .with_attributes(&[SymbolAttribute::Linear])
        .with_tags(&[SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()])
        .build()
        .unwrap();
    let lin_vec = FunctionBuilder::new(linear_vec_sym)
        .add_arg(Atom::var(symbol!("bmhv_wm::arg")))
        .add_arg(spaces.bar_rep().to_symbolic([]))
        .finish();
    let lin_trace = closed(vec![
        gamma!(lin_vec.clone()),
        gamma!(lin_vec.clone()),
        projector(true),
    ]);
    assert!(
        spaces
            .canonicalize_word_for_global_memo(&lin_trace, &[])
            .is_none(),
        "linear rank-one heads must be declined from global canonicalization"
    );

    let nested_slot_vec = FunctionBuilder::new(vector_symbol("nested_p"))
        .add_arg(spaces.slot(Bar, index("inner")))
        .add_arg(spaces.bar_rep().to_symbolic([]))
        .finish();
    let nested_trace = closed(vec![gamma!(nested_slot_vec), gamma!(vector("p0", Bar))]);
    assert!(
        spaces
            .canonicalize_word_for_global_memo(&nested_trace, &[])
            .is_none(),
        "vectors with explicit slots in their prefix must be declined"
    );

    let reserved = spaces.slot(Full, Atom::num(1i64 << 40));
    let reserved_loop = separate_gamma("r0", "r1", reserved.clone())
        * separate_gamma("r1", "r2", reserved)
        * separate_chiral(AGS.projp, "r2", "r0");
    let AtomView::Mul(reserved_factors) = reserved_loop.as_view() else {
        panic!("expected a product of matrices");
    };
    let reserved_factors: Vec<_> = reserved_factors.iter().collect();
    assert_eq!(
        spaces.evaluate_dirac_words(&reserved_factors, &labels, true, &memo),
        None,
        "reserved canonical-range labels must be declined by evaluate_dirac_words"
    );
    assert_same(
        &simplify(&reserved_loop),
        &(Atom::num(2) * (Atom::num(4) + Atom::var(spaces.hat()))),
    );

    // Slots inside a `Pow` base are counted with power multiplicity so a
    // metric partner cannot be misread as occurring only twice.
    let pow_vec = FunctionBuilder::new(vector_symbol("p0"))
        .add_arg(slot(Full, "pw"))
        .finish();
    let with_pow = separate_gamma("p0", "p1", slot(Full, "pw"))
        * separate_gamma("p1", "p2", slot(Full, "pw"))
        * separate_chiral(AGS.projp, "p2", "p0")
        * pow_vec.pow(2);
    let AtomView::Mul(pow_factors) = with_pow.as_view() else {
        panic!("expected a product with a power");
    };
    let pow_factors: Vec<_> = pow_factors.iter().collect();
    assert_eq!(
        spaces.evaluate_dirac_words(&pow_factors, &labels, true, &memo),
        None,
        "slot repeated inside Pow must not be treated as a local summed pair"
    );
}

/// Word memoization respects `evaluate_traces = false`, `GammaOutput::Chains`,
/// and explicit `max_passes` planner budgets.
#[test]
fn word_memo_respects_evaluate_traces_chains_and_pass_budget() {
    test_initialize();
    let spaces = spaces();
    let chiral_loop = separate_gamma("e0", "e1", vector("p0", Bar))
        * separate_gamma("e1", "e2", vector("p1", Bar))
        * separate_chiral(AGS.projp, "e2", "e0");
    let no_traces = AlgebraSettings {
        gamma: Some(
            GammaSimplifySettings::default()
                .with_scheme(GammaScheme::Bmhv(spaces))
                .without_trace_evaluation(),
        ),
        epsilon: true,
        ..Default::default()
    };
    let chains_only = AlgebraSettings {
        gamma: Some(GammaSimplifySettings {
            output: GammaOutput::Chains,
            ..GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces))
        }),
        epsilon: true,
        ..Default::default()
    };
    for settings in [no_traces, chains_only] {
        let reduced = simplify_with(&chiral_loop, &settings);
        let mut has_trace = false;
        reduced.visitor(&mut |node| {
            has_trace |= matches!(node, AtomView::Fun(f) if f.get_symbol() == SPENSO_TAG.trace);
            !has_trace
        });
        assert!(has_trace, "expected unevaluated trace in {reduced}");
    }

    let capped = SymbolicTensor::infer(chiral_loop)
        .unwrap()
        .simplify_algebra(&AlgebraSettings {
            max_passes: Some(0),
            ..bmhv_settings()
        })
        .unwrap();
    assert_eq!(capped.reduction_status(), ReductionStatus::Capped);
}

/// Concurrent misses of one word: the threads which lose the insertion restore
/// their value outside the memo lock, so a normalization callback of a
/// restored vector may use the memo itself.
#[test]
fn concurrent_global_memo_misses_restore_values_outside_the_lock() {
    static HELD: AtomicUsize = AtomicUsize::new(0);
    static PROBES: AtomicUsize = AtomicUsize::new(0);
    const THREADS: usize = 8;

    test_initialize();
    let iso = BmhvSpaces::new(symbol!("bmhv_race::d"), symbol!("bmhv_race::dh")).unwrap();
    let probing = SymbolBuilder::new(NamespacedSymbol::parse("bmhv_race::probing_vector"))
        .with_tags(&[SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()])
        .with_normalization_function(|_, _| {
            PROBES.fetch_add(1, Ordering::Relaxed);
            // One failed probe is enough.
            if HELD.load(Ordering::Relaxed) == 0
                && !word_memo_test_switch::global_memo_is_free(Duration::from_secs(2))
            {
                HELD.fetch_add(1, Ordering::Relaxed);
            }
        })
        .build()
        .unwrap();
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(iso))),
        ..Default::default()
    };
    for round in 0..4 {
        let slashed = |n: i64| {
            gamma!(
                FunctionBuilder::new(probing)
                    .add_arg(Atom::num(10 * round + n))
                    .add_arg(iso.full_rep().to_symbolic([]))
                    .finish()
            )
        };
        let mut factors: Vec<Atom> = (0..6 + 2 * (round % 2)).map(slashed).collect();
        factors.push(gamma5!());
        let word = closed(factors);
        let barrier = Barrier::new(THREADS);
        let values: Vec<_> = thread::scope(|scope| {
            let workers: Vec<_> = (0..THREADS)
                .map(|_| {
                    scope.spawn(|| {
                        barrier.wait();
                        iso.evaluate_single_trace(&word, &settings)
                    })
                })
                .collect();
            workers
                .into_iter()
                .map(|worker| worker.join().unwrap())
                .collect()
        });
        assert!(
            values
                .iter()
                .all(|value| value.is_some() && *value == values[0])
        );
    }
    assert!(PROBES.load(Ordering::Relaxed) > 0);
    assert_eq!(
        HELD.load(Ordering::Relaxed),
        0,
        "a value was restored while its thread held the memo lock"
    );
}
