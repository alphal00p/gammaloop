use super::*;
use crate::CookSettings;
use crate::dirac::simplify::trace_kernel::TraceOutput;
use crate::tensor::{AlgebraSettings, ContractSettings};
use crate::test_support;
use itertools::iproduct;
use spenso::structure::representation::Representation;
use symbolica::symbol;

/// A gamma argument of a test word.
#[derive(Clone, Copy, Debug)]
enum Letter {
    /// An abstract slot occurring twice in the word.
    Summed(usize),
    /// An abstract slot occurring once in the word.
    Free(usize),
    /// A compact rank-one vector.
    Slash(usize),
}

use Letter::{Free, Slash, Summed};

fn letter(mink: &Representation<Minkowski>, letter: Letter) -> Atom {
    match letter {
        Summed(label) => mink
            .slot::<AbstractIndex, _>(symbol!(format!("idenso::open_chain_test::mu{label}")))
            .to_atom(),
        Free(label) => mink
            .slot::<AbstractIndex, _>(symbol!(format!("idenso::open_chain_test::a{label}")))
            .to_atom(),
        Slash(label) => FunctionBuilder::new(
            T.rank_one_tensor_symbol(&format!("idenso::open_chain_test::p{label}")),
        )
        .add_arg(mink.to_symbolic([]))
        .finish(),
    }
}

struct Words<'a> {
    mink: &'a Representation<Minkowski>,
    start: Atom,
    end: Atom,
}

impl<'a> Words<'a> {
    fn new(mink: &'a Representation<Minkowski>, spin: &Representation<Bispinor>) -> Self {
        Self {
            mink,
            start: slot!(spin, i).to_atom(),
            end: slot!(spin, j).to_atom(),
        }
    }

    /// The open chain of `letters`; the spinor identity when empty.
    fn chain(&self, letters: &[Letter]) -> Atom {
        if letters.is_empty() {
            return ETS.metric_literal(&self.start, &self.end);
        }
        chain!(&self.start, &self.end;
            letters.iter().map(|&argument| gamma!(letter(self.mink, argument))))
    }

    fn dimension(&self) -> Atom {
        let slot = letter(self.mink, Summed(0));
        ETS.metric_literal(&slot, &slot)
    }

    /// The sum `C_ji q_nu (x L_ij + S_ij)` of two contracted words `L` and `S`
    /// closed by the slashes of `C`.
    ///
    /// Only the slot `Free(0)` is exported. The labels `copy` tell apart the
    /// bound spinor ends, the slot of `q` and the summed letter, so that the
    /// product of two copies contracts the exported slot alone.
    fn closed_line_sum(
        mink: &'a Representation<Minkowski>,
        spin: &Representation<Bispinor>,
        copy: usize,
    ) -> Atom {
        let [start, end] = ["i", "j"].map(|label| {
            spin.slot::<AbstractIndex, _>(symbol!(format!(
                "idenso::open_chain_test::{label}{copy}"
            )))
            .to_atom()
        });
        let words = Self { mink, start, end };
        let (summed, bound, exported) = (Summed(copy), Free(copy + 1), Free(0));
        let long = words.chain(&[summed, Slash(0), bound, exported, Slash(1), summed]);
        let short = words.chain(&[summed, exported, bound, summed]);
        let closure = [Slash(2), Slash(3)].map(|argument| gamma!(letter(mink, argument)));
        let closure = chain!(&words.end, &words.start; closure);
        let current = FunctionBuilder::new(T.rank_one_tensor_symbol("idenso::open_chain_test::q"))
            .add_arg(letter(mink, bound))
            .finish();
        let weight = Atom::var(symbol!("idenso::open_chain_test::x"));
        (closure * current * (weight * long + short)).expand()
    }
}

pub(super) fn algebra(settings: GammaSimplifySettings) -> AlgebraSettings {
    AlgebraSettings {
        gamma: Some(settings),
        epsilon: true,
        ..Default::default()
    }
}

pub(super) fn simplify(expression: &Atom, settings: GammaSimplifySettings) -> Atom {
    simplify_algebra(expression, &algebra(settings))
}

pub(super) fn simplify_algebra(expression: &Atom, settings: &AlgebraSettings) -> Atom {
    SymbolicTensor::infer(expression.clone())
        .unwrap()
        .simplify_algebra(settings)
        .unwrap()
        .contract(ContractSettings {
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        })
        .unwrap()
        .into_expression()
}

pub(super) fn stepwise(expression: &Atom, settings: GammaSimplifySettings) -> Atom {
    stepwise_algebra(expression, &algebra(settings))
}

pub(super) fn stepwise_algebra(expression: &Atom, settings: &AlgebraSettings) -> Atom {
    let _stepwise = chain_schedule_test_switch::force_stepwise();
    simplify_algebra(expression, settings)
}

#[track_caller]
fn assert_equivalent(left: &Atom, right: &Atom, label: &str) {
    assert!(
        (left - right).expand().is_zero(),
        "{label}: {left} differs from {right}"
    );
}

fn kernel(chain: &Atom, ordering: GammaChainOrdering) -> ChainReduction {
    let AtomView::Fun(chain) = chain.as_view() else {
        panic!("{chain} is not a chain");
    };
    let arguments = chain.iter().collect::<Vec<_>>();
    let factors = arguments[2..]
        .iter()
        .map(|&factor| DiracFactor::parse(factor))
        .collect::<Vec<_>>();
    open_chain::reduce(arguments[0], arguments[1], &factors, ordering)
}

/// Nested and crossing summed pairs, repeated and mixed slashes, free slots,
/// and the residual words of trace-chain contractions.
const WORDS: &[&[Letter]] = &[
    &[Summed(0), Summed(0)],
    &[Summed(0), Slash(0), Summed(0)],
    &[Summed(0), Slash(0), Slash(1), Summed(0)],
    &[Summed(0), Slash(0), Slash(1), Slash(2), Summed(0)],
    &[Summed(0), Slash(0), Slash(1), Slash(2), Slash(3), Summed(0)],
    &[
        Summed(0),
        Slash(0),
        Slash(1),
        Slash(2),
        Slash(3),
        Slash(4),
        Summed(0),
    ],
    &[Summed(0), Summed(1), Slash(0), Summed(1), Summed(0)],
    &[
        Summed(0),
        Summed(1),
        Slash(0),
        Summed(0),
        Slash(1),
        Summed(1),
    ],
    &[
        Summed(0),
        Summed(1),
        Summed(2),
        Summed(0),
        Summed(1),
        Summed(2),
    ],
    &[
        Summed(0),
        Summed(1),
        Slash(2),
        Summed(0),
        Summed(1),
        Slash(5),
    ],
    &[
        Summed(0),
        Slash(1),
        Summed(1),
        Slash(3),
        Summed(0),
        Slash(5),
        Summed(1),
        Slash(7),
    ],
    &[Slash(0), Slash(1), Slash(2), Slash(0)],
    &[Slash(0), Slash(1), Slash(0), Slash(2), Slash(1)],
    &[Slash(0), Summed(0), Slash(0), Summed(0)],
    &[Summed(0), Slash(0), Slash(1), Summed(0), Slash(0)],
    &[Summed(0), Free(0), Slash(0), Free(1), Summed(0)],
    &[Free(0), Summed(0), Slash(0), Summed(0), Free(1)],
    &[Free(1), Slash(0), Free(0), Summed(0), Slash(1), Summed(0)],
];

#[test]
fn complete_open_chains_reproduce_the_stepwise_fixed_point() {
    let r = test_support::test_initialize();
    for (mink, spin) in [
        (&r.mink4, &r.bis4),
        (&r.mink_d, &r.bis4),
        (&r.mink_d, &r.bis_d),
    ] {
        let words = Words::new(mink, spin);
        for settings in [
            GammaSimplifySettings::repeated_pairs(),
            GammaSimplifySettings::canonical(),
        ] {
            for word in WORDS {
                let input = words.chain(word);
                let label = format!("{word:?} in {}, {:?}", mink, settings.chain_ordering);
                assert!(
                    matches!(
                        kernel(&input, settings.chain_ordering),
                        ChainReduction::Reduced(_)
                    ),
                    "{label} must be reduced by the kernel"
                );
                // The stepwise schedule can leave a coefficient around a sum
                // it reduced later, e.g. -2 (...) after an odd Chisholm
                // identity; the kernel combines every surviving word.
                assert_eq!(
                    simplify(&input, settings).expand(),
                    stepwise(&input, settings).expand(),
                    "{label}"
                );
            }
        }
    }
}

#[test]
fn dimension_generic_sandwiches_follow_their_closed_forms() {
    let r = test_support::test_initialize();
    let words = Words::new(&r.mink_d, &r.bis_d);
    let dimension = words.dimension();
    let sign = |power: usize| Atom::num(if power.is_multiple_of(2) { 1 } else { -1 });
    for length in 0..=5 {
        let interior: Vec<_> = (0..length).map(Free).collect();
        let sandwich = words.chain(
            &[Summed(0)]
                .into_iter()
                .chain(interior.iter().copied())
                .chain([Summed(0)])
                .collect::<Vec<_>>(),
        );
        let without = |removed: usize| {
            interior
                .iter()
                .enumerate()
                .filter(|&(position, _)| position != removed)
                .map(|(_, &argument)| argument)
                .collect::<Vec<_>>()
        };
        let leading = sign(length) * &dimension * words.chain(&interior);
        // Moving the right gamma_mu through S, as repeated-pair ordering does:
        // (-1)^m D S + 2 sum_r (-1)^(m-r) gamma_r S\r.
        let right_to_left = &leading
            + Atom::sum((0..length).map(|removed| {
                Atom::num(2)
                    * sign(length - 1 - removed)
                    * words.chain(&[&[interior[removed]], without(removed).as_slice()].concat())
            }));
        // Moving the left gamma^mu through S:
        // (-1)^m D S + 2 sum_r (-1)^(r-1) S\r gamma_r.
        let left_to_right = &leading
            + Atom::sum((0..length).map(|removed| {
                Atom::num(2)
                    * sign(removed)
                    * words.chain(&[without(removed).as_slice(), &[interior[removed]]].concat())
            }));
        let label = format!("gamma^mu S gamma_mu with {length} interior gammas");
        let repeated_pairs = GammaSimplifySettings::repeated_pairs();
        assert_equivalent(&simplify(&sandwich, repeated_pairs), &right_to_left, &label);

        // Canonical ordering is a normal form of the D-dimensional Clifford
        // algebra, so both closed forms reach the same canonical sum.
        let canonical = GammaSimplifySettings::canonical();
        let reduced = simplify(&sandwich, canonical);
        assert_equivalent(&reduced, &simplify(&right_to_left, canonical), &label);
        assert_equivalent(&reduced, &simplify(&left_to_right, canonical), &label);
        assert_eq!(
            reduced.expand(),
            stepwise(&sandwich, canonical).expand(),
            "{label}"
        );
        if length == 2 {
            // gamma^mu a b gamma_mu = 4 a.b + (D - 4) a b, which is 4D Chisholm at D = 4.
            let compact = Atom::num(4)
                * ETS.metric_literal(letter(&r.mink_d, Free(0)), letter(&r.mink_d, Free(1)))
                * words.chain(&[])
                + (&dimension - Atom::num(4)) * words.chain(&interior);
            assert_equivalent(&reduced, &simplify(&compact, canonical), &label);
        }
    }
}

#[test]
fn nested_and_crossing_pairs_contract_completely() {
    let r = test_support::test_initialize();
    let four = Words::new(&r.mink4, &r.bis4);
    let generic = Words::new(&r.mink_d, &r.bis_d);
    let d = generic.dimension();
    let a = [Free(0)];
    for settings in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        for (input, expected, label) in [
            (
                four.chain(&[Summed(0), Summed(1), Free(0), Summed(1), Summed(0)]),
                Atom::num(4) * four.chain(&a),
                "4D nested pairs",
            ),
            (
                generic.chain(&[Summed(0), Summed(1), Free(0), Summed(1), Summed(0)]),
                (Atom::num(2) - &d).pow(Atom::num(2)) * generic.chain(&a),
                "D-dimensional nested pairs",
            ),
            (
                four.chain(&[Summed(0), Summed(1), Summed(0), Summed(1)]),
                Atom::num(-8) * four.chain(&[]),
                "4D crossing pairs",
            ),
            (
                generic.chain(&[Summed(0), Summed(1), Summed(0), Summed(1)]),
                (Atom::num(2) - &d) * &d * generic.chain(&[]),
                "D-dimensional crossing pairs",
            ),
        ] {
            assert_equivalent(&simplify(&input, settings), &expected, label);
        }
    }
}

#[test]
fn repeated_slashes_move_the_right_slash_towards_its_mate() {
    let r = test_support::test_initialize();
    let words = Words::new(&r.mink_d, &r.bis_d);
    let p = letter(&r.mink_d, Slash(0));
    let [a, b] = [Free(0), Free(1)].map(|argument| letter(&r.mink_d, argument));
    let settings = GammaSimplifySettings::repeated_pairs();
    // p/ a p/ = 2 a.p p/ - p.p a
    let short = Atom::num(2) * ETS.metric_literal(&a, &p) * words.chain(&[Slash(0)])
        - ETS.metric_literal(&p, &p) * words.chain(&[Free(0)]);
    // p/ a b p/ = 2 b.p p/ a - 2 a.p p/ b + p.p a b
    let long = Atom::num(2) * ETS.metric_literal(&b, &p) * words.chain(&[Slash(0), Free(0)])
        - Atom::num(2) * ETS.metric_literal(&a, &p) * words.chain(&[Slash(0), Free(1)])
        + ETS.metric_literal(&p, &p) * words.chain(&[Free(0), Free(1)]);
    for (word, expected) in [
        (&[Slash(0), Free(0), Slash(0)][..], short),
        (&[Slash(0), Free(0), Free(1), Slash(0)][..], long),
    ] {
        let label = format!("{word:?}");
        assert_equivalent(
            &simplify(&words.chain(word), settings),
            &simplify(&expected, settings),
            &label,
        );
    }
}

#[test]
fn kernel_declines_words_outside_its_domain() {
    let r = test_support::test_initialize();
    let words = Words::new(&r.mink4, &r.bis4);
    let ordering = GammaChainOrdering::RepeatedPairs;
    let mu = letter(&r.mink4, Summed(0));
    let nu_d = letter(&r.mink_d, Summed(1));
    let concrete = r.mink4.to_symbolic([function!(AIND_SYMBOLS.cind, 1)]);
    let untagged = function!(
        symbol!("idenso::open_chain_test::untagged"),
        r.mink4.to_symbolic([])
    );
    let transposed = FunctionBuilder::new(AGS.gamma)
        .add_arg(Atom::var(T.chain_out))
        .add_arg(Atom::var(T.chain_in))
        .add_arg(&mu)
        .finish();
    for (factors, label) in [
        (
            vec![gamma!(&mu), gamma!(&nu_d), gamma!(&mu)],
            "mixed Lorentz dimensions",
        ),
        (vec![gamma!(&mu), gamma5!(), gamma!(&mu)], "gamma5"),
        (
            vec![transposed, gamma!(&mu), gamma!(&mu)],
            "a transposed gamma",
        ),
        (
            vec![gamma!(&concrete), gamma!(&concrete)],
            "a concrete component",
        ),
        (
            vec![gamma!(&untagged), gamma!(&untagged)],
            "an untagged vector",
        ),
    ] {
        let input = chain!(&words.start, &words.end; factors);
        assert!(
            matches!(kernel(&input, ordering), ChainReduction::Unsupported),
            "{label} must stay stepwise"
        );
    }

    let free = words.chain(&[Free(0), Free(1)]);
    let reversed = words.chain(&[Free(1), Free(0)]);
    assert!(matches!(
        kernel(&free, ordering),
        ChainReduction::Irreducible
    ));
    let canonical = [&free, &reversed].map(|input| {
        matches!(
            kernel(input, GammaChainOrdering::Canonical),
            ChainReduction::Irreducible
        )
    });
    assert_eq!(
        canonical.iter().filter(|&&irreducible| irreducible).count(),
        1,
        "exactly one order of two free gammas is canonical"
    );
}

#[test]
fn kernel_declines_unresolved_open_ports() {
    let r = test_support::test_initialize();
    let words = Words::new(&r.mink_d, &r.bis4);
    let slash = letter(&r.mink_d, Slash(0));
    let scope = symbol!("idenso::open_chain_test::copy");
    let cooking = CookSettings::reversible().preserve_tags();
    let open = AbstractIndex::Open { owner: 0, axis: 0 };
    let scoped = open.scoped(scope);
    assert!(matches!(scoped, AbstractIndex::Scoped(_)));

    let mut ports = vec![open, scoped];
    for source in [open, scoped] {
        let encoded = cooking.try_cook(source.to_atom().as_view()).unwrap();
        let cooked = AbstractIndex::try_from(encoded.as_view()).unwrap();
        assert!(matches!(cooked, AbstractIndex::Symbol(_)));
        let nested = function!(
            AbstractIndex::scope_symbol(),
            Atom::var(scope),
            cooked.to_atom()
        );
        let nested = cooking
            .cook_function(nested.as_fun_view().unwrap())
            .unwrap();
        let nested = AbstractIndex::try_from(nested.as_view()).unwrap();
        assert!(matches!(nested, AbstractIndex::Symbol(_)));
        ports.extend([cooked, cooked.scoped(scope), nested]);
    }

    for index in ports {
        let port = r.mink_d.slot::<AbstractIndex, _>(index).to_atom();
        for ordering in [
            GammaChainOrdering::RepeatedPairs,
            GammaChainOrdering::Canonical,
        ] {
            // Equal ports are not an Einstein sum, adjacent or separated.
            for factors in [
                vec![gamma!(&port), gamma!(&port)],
                vec![gamma!(&port), gamma!(&slash), gamma!(&port)],
                vec![gamma!(&slash), gamma!(&slash), gamma!(&port)],
            ] {
                let input = chain!(&words.start, &words.end; factors);
                assert_eq!(
                    kernel(&input, ordering),
                    ChainReduction::Unsupported,
                    "{input} holds an unresolved port, {ordering:?}"
                );
            }
        }
    }
}

#[test]
fn complete_reduction_keeps_the_scheme_and_expansion_gates() {
    let spaces = BmhvSpaces::new(
        symbol!("idenso::open_chain_test::d"),
        symbol!("idenso::open_chain_test::dh"),
    )
    .unwrap();
    for (settings, complete) in [
        (GammaSimplifySettings::repeated_pairs(), true),
        (GammaSimplifySettings::canonical(), true),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::Ndr),
            true,
        ),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::Kks),
            true,
        ),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::AnticommutingGamma5Pairs),
            true,
        ),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::Larin),
            true,
        ),
        (
            GammaSimplifySettings::default()
                .with_scheme(GammaScheme::Larin)
                .with_gamma5_epsilon_expansion(),
            true,
        ),
        (
            GammaSimplifySettings::default().with_gamma5_epsilon_expansion(),
            false,
        ),
        (
            GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces)),
            false,
        ),
    ] {
        assert_eq!(
            DiracSimplifier::new(&settings).completes_pure_gamma_chains(),
            complete,
            "{settings:?}"
        );
    }
    let settings = GammaSimplifySettings::default();
    let _stepwise = chain_schedule_test_switch::force_stepwise();
    assert!(!DiracSimplifier::new(&settings).completes_pure_gamma_chains());
}

#[test]
fn callback_sensitive_selections_keep_the_stepwise_schedule() {
    // Only an intrinsic, collected, trace-free and unbudgeted selection is reduced at once.
    let complete = ChainSchedule::uncontextual();
    for (selection, expected) in [
        (
            ChainSelection {
                intrinsic: true,
                collect_coefficients: true,
                has_unevaluated_traces: false,
                max_passes: None,
            },
            complete,
        ),
        (
            ChainSelection {
                intrinsic: false,
                collect_coefficients: true,
                has_unevaluated_traces: false,
                max_passes: None,
            },
            ChainSchedule::Stepwise,
        ),
        (
            ChainSelection {
                intrinsic: true,
                collect_coefficients: false,
                has_unevaluated_traces: false,
                max_passes: None,
            },
            ChainSchedule::Stepwise,
        ),
        (
            ChainSelection {
                intrinsic: true,
                collect_coefficients: true,
                has_unevaluated_traces: true,
                max_passes: None,
            },
            ChainSchedule::Stepwise,
        ),
        (
            ChainSelection {
                intrinsic: true,
                collect_coefficients: true,
                has_unevaluated_traces: false,
                max_passes: Some(1),
            },
            ChainSchedule::Stepwise,
        ),
    ] {
        assert_eq!(ChainSchedule::for_selection(selection), expected);
    }
    assert_eq!(complete, ChainSchedule::Complete);
}

#[test]
fn coupled_trace_preserves_stepwise_repeated_pairs_fixed_point() {
    let r = test_support::test_initialize();
    let words = Words::new(&r.mink4, &r.bis4);
    let a = letter(&r.mink4, Summed(2));
    let b = letter(&r.mink4, Summed(3));
    let x = letter(&r.mink4, Free(0));
    let y = letter(&r.mink4, Free(1));
    let coupled = trace!(&r.bis4.to_symbolic([]), gamma!(a), gamma!(b))
        * words.chain(&[
            Summed(0),
            Summed(0),
            Summed(1),
            Summed(2),
            Free(0),
            Summed(3),
            Free(1),
            Summed(1),
        ]);
    let settings = GammaSimplifySettings::repeated_pairs();
    let simplified = simplify(&coupled, settings);
    assert_eq!(simplified, stepwise(&coupled, settings));
    let expected = Atom::num(-128) * ETS.metric_literal(&x, &y) * words.chain(&[]);
    assert_eq!((&simplified - &expected).expand(), Atom::Zero);
}

/// The line `P gamma^a P` shares the slot `a` with a second line that repeats
/// `P` around it. Lockstep passes can contract the `P^a` of the first line into
/// the second before that line finishes, while the kernel reduces each line on
/// its own. The results can differ in form, but not as Clifford elements.
#[test]
fn coupled_chains_reduce_to_a_clifford_equivalent_of_the_stepwise_form() {
    let r = test_support::test_initialize();
    let repeated_pairs = GammaSimplifySettings::repeated_pairs();
    let canonical = GammaSimplifySettings::canonical();
    let (p, x, a, b) = (Slash(0), Slash(1), Free(0), Summed(0));
    for (mink, (word, same_form)) in iproduct!(
        [&r.mink_d, &r.mink4],
        [([b, b, p, a, x, p], true), ([p, x, b, b, a, p], false)]
    ) {
        let first = Words::new(mink, &r.bis4);
        let second = Words {
            mink,
            start: slot!(r.bis4, k).to_atom(),
            end: slot!(r.bis4, l).to_atom(),
        };
        let coupled = first.chain(&[p, a, p]) * second.chain(&word);
        let complete = simplify(&coupled, repeated_pairs);
        let lockstep = stepwise(&coupled, repeated_pairs);
        let label = format!("{word:?} in {mink}");
        assert_eq!(
            (&complete - &lockstep).expand().is_zero(),
            same_form,
            "{label}: {complete} against {lockstep}"
        );

        // Stepwise canonical ordering brings every form to one normal form.
        let normal = stepwise(&coupled, canonical).expand();
        // Closing both lines evaluates every form to the same invariants.
        let closures = [&[][..], &[Slash(2), Slash(3)]].map(|closure| {
            let second_closure = if closure.is_empty() {
                ETS.metric_literal(&second.end, &second.start)
            } else {
                chain!(&second.end, &second.start;
                    closure.iter().map(|&slash| gamma!(letter(mink, slash))))
            };
            chain!(&first.end, &first.start; [gamma!(letter(mink, Slash(4)))]) * second_closure
        });
        let close = |form: &Atom| {
            closures
                .each_ref()
                .map(|closure| stepwise(&(form * closure).expand(), repeated_pairs).expand())
        };
        let invariants = close(&coupled);
        assert!(
            invariants.iter().all(|invariant| !invariant.is_zero()),
            "{label}"
        );
        for (form, route) in [(&complete, "complete"), (&lockstep, "lockstep")] {
            let label = format!("{label}, {route}");
            assert_equivalent(&stepwise(form, canonical), &normal, &label);
            for (closed, invariant) in close(form).iter().zip(&invariants) {
                assert_equivalent(closed, invariant, &label);
            }
        }
    }
}

#[test]
fn broadcast_normalizers_see_only_stepwise_words() {
    let r = test_support::test_initialize();
    let words = Words::new(&r.mink4, &r.bis4);
    // The stepwise schedule first contracts gamma^mu gamma_mu to 4. A wrapper
    // normalizer intercepting that word keeps the stepwise result under every
    // configured schedule.
    let intermediate = Atom::num(4) * words.chain(&[Summed(1), Summed(1)]);
    let wrapper = symbol!(
        "idenso::open_chain_test::intercepting_broadcast",
        tag = T.broadcast,
        norm = move |node, output| {
            if let AtomView::Fun(function) = node
                && function.iter().next() == Some(intermediate.as_view())
            {
                **output = Atom::Zero;
            }
        }
    );
    let input = function!(
        wrapper,
        words.chain(&[Summed(0), Summed(0), Summed(1), Summed(1)])
    );
    for settings in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        assert_eq!(simplify(&input, settings), stepwise(&input, settings));
    }
}

#[test]
fn pass_budgets_count_single_chain_identities() {
    let r = test_support::test_initialize();
    let words = Words::new(&r.mink4, &r.bis4);
    let input = words.chain(&[Summed(0), Summed(0), Summed(1), Summed(1)]);
    for gamma in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        let settings = AlgebraSettings {
            max_passes: Some(1),
            ..algebra(gamma)
        };
        let limited = simplify_algebra(&input, &settings);
        assert_eq!(limited, stepwise_algebra(&input, &settings));
        assert_eq!(
            limited,
            Atom::num(4) * words.chain(&[Summed(1), Summed(1)]),
            "one pass applies one chain identity"
        );
    }
}

#[test]
fn uncollected_coefficients_keep_the_nested_recurrence() {
    let r = test_support::test_initialize();
    let words = Words::new(&r.mink_d, &r.bis_d);
    let input = words.chain(&[Summed(0), Summed(0), Slash(0), Slash(1), Slash(0)]);
    for gamma in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        let settings = AlgebraSettings {
            collect_coefficients: false,
            ..algebra(gamma)
        };
        let nested = simplify_algebra(&input, &settings);
        assert_eq!(nested, stepwise_algebra(&input, &settings));
        assert_ne!(
            nested,
            nested.expand(),
            "the dimension stays outside the remaining recurrence"
        );
    }
}

#[test]
fn kernel_bounds_word_length_and_reduction_work() {
    let r = test_support::test_initialize();
    let words = Words::new(&r.mink_d, &r.bis_d);
    let repeated = words.chain(&[Slash(0); 100]);
    let p = letter(&r.mink_d, Slash(0));
    let collapsed = ETS.metric_literal(&p, &p).pow(Atom::num(50)) * words.chain(&[]);
    for settings in [
        GammaSimplifySettings::repeated_pairs(),
        GammaSimplifySettings::canonical(),
    ] {
        assert!(
            matches!(
                kernel(&repeated, settings.chain_ordering),
                ChainReduction::Unsupported
            ),
            "a 100-letter word must stay stepwise"
        );
        assert_equivalent(
            &simplify(&repeated, settings),
            &collapsed,
            "100 repeated slashes",
        );
    }

    // Reordering sixteen distinct letters branches far beyond the work budget.
    // Sort by actual Atom order rather than label numbers so symbol-ID byte
    // order cannot disturb canonicality.
    let mut ascending: Vec<_> = (0..16).map(Free).collect();
    ascending.sort_by_key(|&spec| letter(&r.mink_d, spec));
    let descending: Vec<_> = ascending.iter().rev().copied().collect();
    assert_eq!(
        kernel(&words.chain(&ascending), GammaChainOrdering::Canonical),
        ChainReduction::Irreducible,
        "the canonical order is irreducible"
    );
    assert!(
        matches!(
            kernel(&words.chain(&descending), GammaChainOrdering::Canonical),
            ChainReduction::Unsupported
        ),
        "the reverse canonical order exceeds the budget"
    );
}

/// Larin rewrites the base of a raised sum, and `composition::rewritten_power`
/// separates the dummies of its copies. Words that the kernel reduces inside
/// the base must keep the spinor ends and the slots that they do not contract
/// bound within each copy. The lines are closed, so every route ends in the
/// same invariants.
#[test]
fn raised_chains_keep_the_dummies_of_their_copies_apart() {
    let r = test_support::test_initialize();
    for (mink, gamma) in iproduct!(
        [&r.mink4, &r.mink_d],
        [
            GammaSimplifySettings::repeated_pairs(),
            GammaSimplifySettings::canonical(),
        ]
    ) {
        let settings = gamma.with_scheme(GammaScheme::Larin);
        let label = format!("{mink}, {:?}", settings.chain_ordering);
        let [single, other] = [0, 1].map(|copy| Words::closed_line_sum(mink, &r.bis4, copy));
        let product = stepwise(&(&single * &other), settings).expand();
        assert!(!product.is_zero(), "{label}");

        // One rewrite reduces every word of the base and raises the result.
        let square = single.pow(2);
        let rewritten = settings.rewrite_expression(square.clone(), TraceOutput::Factored);
        assert!(
            rewritten.contains(letter(mink, Free(0))),
            "{label}: the exported slot keeps its name"
        );
        for bound in [Summed(0), Free(1)] {
            assert!(
                !rewritten.contains(letter(mink, bound)),
                "{label}: {bound:?} is left in {rewritten}"
            );
        }
        for (input, route) in [(&rewritten, "resumed"), (&square, "complete")] {
            assert_equivalent(
                &simplify(input, settings),
                &product,
                &format!("{label}, {route}"),
            );
        }

        // The inverse square is the reciprocal of the contracted square.
        let inverse = simplify(&single.pow(-2), settings);
        assert_equivalent(&inverse.pow(-1), &product, &format!("{label}, inverse"));
    }
}
