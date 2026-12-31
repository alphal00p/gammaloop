use super::*;
use crate::tensor::composition::validate_explicit_index_occurrences;
use crate::test_support;
use spenso::structure::slot::Slot;

fn scalar_argument(expr: &Atom, head: Symbol) -> Atom {
    let AtomView::Fun(f) = expr.as_view() else {
        panic!("expected a scalar function: {expr}")
    };
    assert_eq!(f.get_symbol(), head);
    assert_eq!(f.get_nargs(), 1);
    f.iter().next().unwrap().to_owned()
}

#[test]
fn opaque_scalar_functions_keep_the_embedding_inside_their_arguments() {
    test_initialize();
    let khat = vector("k", Hat);
    let norm = ETS.metric_literal(&khat, &khat);
    let embed = |expr| {
        let tensor = SymbolicTensor::infer(expr).unwrap();
        spaces()
            .embed_in_full_space(&tensor, [vector("k", Full)])
            .unwrap()
            .into_expression()
    };
    for head in [
        symbol!("bmhv_test::F"),
        symbol!("bmhv_test::scalar_F"; Scalar),
    ] {
        let apply = |arg| FunctionBuilder::new(head).add_arg(arg).finish();
        let embedded = embed(apply(norm.clone()));
        assert_eq!(
            canonical(&scalar_argument(&embedded, head)),
            canonical(&embed(norm.clone()))
        );
    }
}

#[test]
fn embedding_projects_mixed_scalar_products_to_the_common_space() {
    test_initialize();
    let k = vector("k", Bar);
    for head in [ETS.metric, SPENSO_TAG.dot] {
        let dot = |q_space| {
            FunctionBuilder::new(head)
                .add_arg(&k)
                .add_arg(vector("q", q_space))
                .finish()
        };
        let scalar = symbol!("bmhv_test::mixed_scalar"; Scalar);
        let embed = |expr| {
            // Ordinary stand-alone dot inference requires matching
            // representations. A scalar function owns its argument scope.
            let input = FunctionBuilder::new(scalar).add_arg(expr).finish();
            let embedded = spaces()
                .embed_in_full_space(&SymbolicTensor::infer(input).unwrap(), [vector("k", Full)])
                .unwrap()
                .into_expression();
            scalar_argument(&embedded, scalar)
        };
        assert_eq!(embed(dot(Hat)), Atom::Zero);
        assert_eq!(canonical(&embed(dot(Full))), canonical(&embed(dot(Bar))));
    }
}

#[test]
fn embedding_refuses_an_opaque_compact_vector_argument() {
    test_initialize();
    let arg = FunctionBuilder::new(symbol!("bmhv_test::opaque_vector_kernel"; Scalar))
        .add_arg(vector("k", Bar))
        .finish();
    let tensor = SymbolicTensor::infer(arg).unwrap();
    assert!(matches!(
        spaces().embed_in_full_space(&tensor, [vector("k", Full)]),
        Err(BmhvError::UnsupportedVectorPosition(_))
    ));
}

#[test]
fn embedding_refuses_a_metric_with_an_unrelated_minkowski_dimension() {
    test_initialize();
    let other_space = Minkowski {}.new_rep(symbol!("bmhv_test::other_dim"));
    let k = vector("k", Bar);
    let unknown_slot = other_space.to_symbolic([index("mu")]);
    let unknown_vector = FunctionBuilder::new(vector_symbol("q"))
        .add_arg(other_space.to_symbolic([]))
        .finish();
    for other in [unknown_slot, unknown_vector] {
        let metric = ETS.metric_literal(&k, other);
        let input = FunctionBuilder::new(symbol!("bmhv_test::metric_context"; Scalar))
            .add_arg(metric)
            .finish();
        let tensor = SymbolicTensor::infer(input).unwrap();
        assert!(matches!(
            spaces().embed_in_full_space(&tensor, [vector("k", Full)]),
            Err(BmhvError::UnsupportedVectorPosition(_))
        ));
    }
}

#[test]
fn vector_sum_in_a_linear_port_embeds_each_summand_independently() {
    test_initialize();
    let p = vector("p", Bar);
    let k = vector("k", Bar);
    let epsilon = |first| {
        FunctionBuilder::new(*EPSILON_SYMBOL)
            .add_arg(first)
            .add_args(["a", "b", "c"].map(|name| slot(Bar, name)))
            .finish()
    };
    let embed = |expr| {
        spaces()
            .embed_in_full_space(&SymbolicTensor::infer(expr).unwrap(), [vector("k", Full)])
            .unwrap()
            .into_expression()
    };
    assert_eq!(
        canonical(&embed(epsilon(&p + Atom::num(3) * &k))),
        canonical(&(Atom::num(3) * embed(epsilon(k)) + epsilon(p))),
    );
}

#[test]
fn powers_of_an_opaque_scalar_keep_one_closed_argument() {
    test_initialize();
    let k = vector("k", Hat);
    let norm = ETS.metric_literal(&k, &k);
    let embed = |expr| {
        spaces()
            .embed_in_full_space(&SymbolicTensor::infer(expr).unwrap(), [vector("k", Full)])
            .unwrap()
            .into_expression()
    };
    for head in [
        symbol!("bmhv_test::ordinary_power_F"),
        symbol!("bmhv_test::power_F"; Scalar),
    ] {
        let f = FunctionBuilder::new(head).add_arg(&norm).finish();
        let power = embed(f.clone().pow(1000));
        let AtomView::Pow(power) = power.as_view() else {
            panic!("closed scalar power expanded")
        };
        let (base, exponent) = power.get_base_exp();
        assert_eq!(exponent, Atom::num(1000).as_view());
        assert_eq!(
            canonical(&scalar_argument(&base.to_owned(), head)),
            canonical(&scalar_argument(&embed(f), head))
        );
    }
}

#[test]
fn reciprocal_and_symbolic_powers_keep_the_embedded_norm_as_one_scalar() {
    test_initialize();
    let k = vector("k", Hat);
    let norm = ETS.metric_literal(&k, &k);
    let embed = |expr| {
        spaces()
            .embed_in_full_space(&SymbolicTensor::infer(expr).unwrap(), [vector("k", Full)])
            .unwrap()
            .into_expression()
    };
    let expected_norm = canonical(&embed(norm.clone()));
    for exponent in [Atom::num(-1), -Atom::var(symbol!("bmhv_test::ep"))] {
        let embedded = embed(norm.pow(&exponent));
        let AtomView::Pow(power) = embedded.as_view() else {
            panic!("embedding distributed the power over the contraction: {embedded}")
        };
        let (base, actual_exponent) = power.get_base_exp();
        assert_eq!(actual_exponent, exponent.as_view());
        assert_eq!(
            canonical(&scalar_argument(&base.to_owned(), SPENSO_TAG.bracket)),
            expected_norm
        );
    }
}

#[test]
fn sums_and_weights_leave_the_whole_matrix_word() {
    test_initialize();
    let k = vector("k", Bar);
    let p = vector("p", Bar);
    let q = vector("q", Bar);
    let weight = Atom::var(symbol!("bmhv_test::scalar_weight"; Scalar));
    let embed = |expression| {
        let source = SymbolicTensor::infer(expression).unwrap();
        spaces()
            .embed_in_full_space(&source, [vector("k", Full)])
            .unwrap()
            .into_expression()
    };
    for word in [open as fn(Vec<Atom>) -> Atom, closed] {
        let wrap = |first| word(vec![first, gamma!(q.clone())]);
        let projected = embed(wrap(gamma!(k.clone())));
        let spectator = wrap(gamma!(p.clone()));
        for (input, expected) in [
            (wrap(gamma!(-&k)), -&projected),
            (wrap(gamma!(&p + &k)), &projected + &spectator),
            (
                wrap(gamma!(k.clone()) + gamma!(p.clone())),
                &projected + &spectator,
            ),
            (
                wrap(gamma!(&weight * (&p + &k))),
                &weight * (&projected + &spectator),
            ),
            (
                wrap(&weight * (gamma!(p.clone()) + gamma!(k.clone()))),
                &weight * (&projected + &spectator),
            ),
        ] {
            let embedded = embed(input);
            // Full loop components must be visible to a term-level tensor
            // reducer. A matrix word may retain the unselected spectator q.
            embedded.visitor(&mut |node| {
                if matches!(node, AtomView::Fun(fun) if [SPENSO_TAG.trace, SPENSO_TAG.chain].contains(&fun.get_symbol())) {
                    assert!(!node.contains_symbol(vector_symbol("k")), "{embedded}");
                }
                true
            });
            assert_eq!(canonical(&embedded), canonical(&expected));
        }
    }
}

#[test]
fn scalar_times_vector_sum_distributes_at_metric_and_epsilon_ports() {
    test_initialize();
    let k = vector("k", Bar);
    let p = vector("p", Bar);
    let q = vector("q", Bar);
    let weight = Atom::var(symbol!("bmhv_test::embedding_sum_weight"; Scalar)) + Atom::one();
    let embed = |expression| {
        let source = SymbolicTensor::infer(expression).unwrap();
        spaces()
            .embed_in_full_space(&source, [vector("k", Full)])
            .unwrap()
            .into_expression()
    };
    for head in [ETS.metric, SPENSO_TAG.dot, *EPSILON_SYMBOL] {
        let apply = |arg| {
            let b = FunctionBuilder::new(head).add_arg(arg).add_arg(&q);
            if head == *EPSILON_SYMBOL {
                b.add_args([slot(Bar, "a"), slot(Bar, "b")]).finish()
            } else {
                b.finish()
            }
        };
        let got = embed(apply(&weight * (&p + &k)));
        let expected = &weight * (apply(p.clone()) + embed(apply(k.clone())));
        assert_eq!(canonical(&got), canonical(&expected));
    }
}

#[test]
fn scalar_momentum_dependence_keeps_an_unrelated_matrix_sum_factored() {
    test_initialize();
    let k = vector("k", Hat);
    let norm = ETS.metric_literal(&k, &k);
    let f = FunctionBuilder::new(symbol!("bmhv_test::spectator_F"; Scalar))
        .add_arg(norm)
        .finish();
    let input = closed(vec![
        f * gamma!(vector("p", Bar)) + gamma!(vector("q", Bar)),
        gamma!(vector("r", Bar)),
    ]);
    let embedded = spaces()
        .embed_in_full_space(&SymbolicTensor::infer(input).unwrap(), [vector("k", Full)])
        .unwrap()
        .into_expression();
    assert!(
        matches!(embedded.as_view(), AtomView::Fun(trace) if trace.get_symbol() == SPENSO_TAG.trace),
        "distributed the spectator matrix sum: {embedded}"
    );
}

#[test]
fn loop_momentum_in_a_scalar_coefficient_leaves_its_matrix_word() {
    test_initialize();
    let k = vector("k", Hat);
    let norm = ETS.metric_literal(&k, &k);
    let component = FunctionBuilder::new(vector_symbol("k"))
        .add_arg(slot(Hat, "component"))
        .finish();
    let p = gamma!(vector("p", Bar));
    let q = gamma!(vector("q", Bar));
    let kslash = gamma!(vector("k", Bar));
    let embed = |expression| {
        let source = SymbolicTensor::infer(expression).unwrap();
        spaces()
            .embed_in_full_space(&source, [vector("k", Full)])
            .unwrap()
            .into_expression()
    };
    for word in [open as fn(Vec<Atom>) -> Atom, closed] {
        let apply = |first| word(vec![first, gamma!(vector("r", Bar))]);
        for matrix in [p.clone(), kslash.clone(), &p + &kslash, &p + &q] {
            let inside = embed(apply(&norm * &matrix));
            let outside = embed(norm.clone()) * embed(apply(matrix));
            inside.visitor(&mut |node| {
                if matches!(node, AtomView::Fun(f) if [SPENSO_TAG.chain, SPENSO_TAG.trace].contains(&f.get_symbol())) {
                    assert!(!node.contains_symbol(vector_symbol("k")), "{inside}");
                }
                true
            });
            assert_eq!(canonical(&inside), canonical(&outside));
        }
        let component_square = component.pow(2);
        assert_eq!(
            canonical(&embed(apply(&component_square * &p))),
            canonical(&(embed(component_square) * apply(p.clone())))
        );
        let one_weighted_term = embed(apply(&norm * &p + &q));
        let explicit = embed(norm.clone()) * apply(p.clone()) + apply(q.clone());
        assert_eq!(canonical(&one_weighted_term), canonical(&explicit));
    }
}

#[test]
fn embedding_a_dot_distributes_the_other_vector_operand() {
    test_initialize();
    let k = vector("k", Bar);
    let p = vector("p", Bar);
    let q = vector("q", Bar);
    let embed = |expression| {
        let source = SymbolicTensor::infer(expression).unwrap();
        spaces()
            .embed_in_full_space(&source, [vector("k", Full)])
            .unwrap()
            .into_expression()
    };
    for head in [SPENSO_TAG.dot, ETS.metric] {
        for swapped in [false, true] {
            let dot = |other| {
                let args = if swapped {
                    [other, k.clone()]
                } else {
                    [k.clone(), other]
                };
                FunctionBuilder::new(head).add_args(args).finish()
            };
            let result = embed(dot(&p + &q));
            let expected = embed(dot(p.clone())) + embed(dot(q.clone()));
            assert_eq!(canonical(&result), canonical(&expected));
            assert_same(
                &canonical(&simplify(&result)),
                &canonical(&simplify(&(dot(p.clone()) + dot(q.clone())))),
            );
        }
    }
}

#[test]
fn a_loop_scalar_weight_leaves_the_lorentz_port_of_a_slash() {
    test_initialize();
    let k = vector("k", Hat);
    let norm = ETS.metric_literal(&k, &k);
    let p = vector("p", Bar);
    let q = vector("q", Bar);
    let embed = |expression| {
        let source = SymbolicTensor::infer(expression).unwrap();
        spaces()
            .embed_in_full_space(&source, [vector("k", Full)])
            .unwrap()
            .into_expression()
    };
    let plain = closed(vec![gamma!(&p), gamma!(&q)]);
    let weighted = closed(vec![gamma!(&norm * &p), gamma!(&q)]);
    assert_eq!(
        canonical(&embed(weighted)),
        canonical(&(embed(norm) * plain)),
    );
}

/// One [`BmhvSpaces::tensor_rule_pass`] over `expression` with the free
/// full slots of its admitted tensor, checking that the result still admits
/// every explicit index at most twice per scope.
fn checked_rule_pass(expression: &Atom) -> Atom {
    let sp = spaces();
    let tensor = SymbolicTensor::infer(expression.clone()).unwrap();
    let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([&tensor]);
    let free = sp.free_full_slots(&tensor);
    let labels = SplitLabels::new(&dummies, &free);
    let rules = TensorRules {
        reduce_gammas: true,
        evaluate_traces: true,
        epsilon_project: true,
        epsilon_norm: Some(EpsilonConvention::default()),
    };
    let separated = RefCell::new(SeparatedDummies::of(&tensor));
    let rewritten = sp.tensor_rule_pass(
        tensor.expression.as_view(),
        &labels,
        &separated,
        rules,
        None,
    );
    validate_explicit_index_occurrences(&rewritten)
        .unwrap_or_else(|error| panic!("{error}: {rewritten}"));
    rewritten
}

fn product_factors(expression: &Atom) -> Vec<AtomView<'_>> {
    let AtomView::Mul(product) = expression.as_view() else {
        panic!("expected a product: {expression}")
    };
    product.iter().collect()
}

#[test]
fn a_private_pair_named_like_an_embedding_slot_is_no_partner() {
    test_initialize();
    let scalar = Atom::var(symbol!("bmhv_test::z"));
    // The sum closes its own `mu` pair, while the embedding exports a separate
    // free `mu`: distributing them would write `mu` three times.
    let private = scalar + full_vector_component("p", "mu") * full_vector_component("q", "mu");
    let input = embedding(Bar, "mu", "x") * private;
    assert!(
        spaces()
            .embedding_factors_meeting_across_sum(&product_factors(&input))
            .is_empty()
    );
    assert_eq!(checked_rule_pass(&input), input);
}

#[test]
fn distributed_sums_keep_their_private_pairs_apart() {
    test_initialize();
    let component = full_vector_component;
    // Both sums export the full slot of an embedding and close a private `rho`
    // pair of their own; a scalar sum beside them exports nothing.
    let first =
        component("a", "mu") + component("p", "rho") * component("q", "rho") * component("b", "mu");
    let second = |dummy| {
        component("c", "nu") + component("r", dummy) * component("t", dummy) * component("e", "nu")
    };
    let spectator = Atom::var(symbol!("bmhv_test::z")) + Atom::num(3);
    let input = |dummy| {
        embedding(Bar, "mu", "x")
            * embedding(Bar, "nu", "y")
            * first.clone()
            * second(dummy)
            * spectator.clone()
    };
    let shared = input("rho");
    let selected = spaces().embedding_factors_meeting_across_sum(&product_factors(&shared));
    assert_eq!(selected.len(), 4, "{shared}");
    let rewritten = checked_rule_pass(&shared);
    // The spectator stays one undistributed factor.
    assert!(
        product_factors(&rewritten).contains(&spectator.as_view()),
        "{rewritten}"
    );
    // Renaming a private pair changes no result.
    let renamed = checked_rule_pass(&input("sigma"));
    assert_same(&canonical(&rewritten), &canonical(&renamed));
}

#[test]
fn a_bare_scalar_slot_is_no_partner() {
    test_initialize();
    // `mink(d, mu)` reserves `mu` beside the sum but supplies no structural
    // partner for the embedding's full slot, so nothing is distributed.
    let qbar = FunctionBuilder::new(vector_symbol("q"))
        .add_arg(slot(Bar, "x"))
        .finish();
    let sum = embedding(Bar, "mu", "x") + full_vector_component("p", "mu") * qbar;
    let input = slot(Full, "mu") * sum;
    assert!(
        spaces()
            .embedding_factors_meeting_across_sum(&product_factors(&input))
            .is_empty()
    );
    assert_eq!(checked_rule_pass(&input), input);
}

#[test]
fn a_cancelling_sum_keeps_its_private_pair_apart_from_a_spectator() {
    test_initialize();
    let component = full_vector_component;
    let [u, v] = ["u", "v"].map(|name| Atom::var(symbol!(&format!("bmhv_test::{name}"))));
    // The sum closes a private `rho` pair which the undistributed spectator
    // `R(rho)` also writes. Only distribution cancels its `B` terms, leaving
    // the pair in the outermost product beside `R(rho)`.
    let b = component("b", "mu");
    let sum = component("a", "mu") * component("p", "rho") * component("q", "rho") + (&u + &v) * &b
        - &u * &b
        - &v * &b;
    let spectator = component("r", "rho");
    let input = &spectator * embedding(Bar, "mu", "x") * &sum;
    let selected = spaces().embedding_factors_meeting_across_sum(&product_factors(&input));
    assert_eq!(selected.len(), 2, "{input}");
    let renamed_pair = || {
        &spectator
            * embedding(Bar, "mu", "x")
            * component("a", "mu")
            * component("p", "sigma")
            * component("q", "sigma")
    };
    assert_same(
        &canonical(&checked_rule_pass(&input)),
        &canonical(&renamed_pair()),
    );
    // The materialized result of the whole algebra pass keeps the pair apart.
    assert_same(
        &canonical(&simplify(&input)),
        &canonical(&simplify(&renamed_pair())),
    );
}

/// A tensor which contracts the full slot `index` with itself: a self-loop,
/// whose ports only its retained raw-port fact reproduces.
fn self_loop(name: &str, index: &str) -> Atom {
    FunctionBuilder::new(SPENSO_TAG.tensor_symbol(&format!("bmhv_test::{name}")))
        .add_arg(slot(Full, index))
        .add_arg(slot(Full, index))
        .finish()
}

/// The base key of the explicit slot `slot`.
fn slot_key(slot: AtomView<'_>) -> Slot<LibraryRep, AbstractIndex> {
    let slot = SlotMatcher::default()
        .parse::<LibraryRep, AbstractIndex>(slot)
        .unwrap();
    slot.rep().base().slot(slot.aind())
}

/// Admit `wrap` of a product whose two selected sums each close a private
/// `rho` pair inside a self-loop, claimed by one producer beside a neighbour
/// of another. Both BMHV entry points must keep the producer owner and the raw
/// ports of every renamed self-loop, and `renamed_pairs` accepts the number
/// of distinct renamed `rho` dummies.
fn assert_distributed_dummies_keep_their_producer_owner_and_leaf_facts(
    wrap: impl FnOnce(Atom) -> Atom,
    renamed_pairs: impl Fn(usize) -> bool,
) {
    let component = full_vector_component;
    let [owner, neighbour_owner, later_owner] =
        ["owner", "neighbour", "later"].map(|name| symbol!(&format!("bmhv_test::{name}_producer")));
    // Both selected sums close a private `rho` pair inside a self-loop, so
    // distributing them renames one of the two pairs.
    let first = component("a", "mu") + self_loop("first_loop", "rho") * component("b", "mu");
    let second = component("c", "nu") + self_loop("second_loop", "rho") * component("e", "nu");
    let claimed = SymbolicTensor::infer(wrap(
        embedding(Bar, "mu", "x") * embedding(Bar, "nu", "y") * first * second,
    ))
    .unwrap()
    .claim_private_indices(owner)
    .unwrap();
    // A neighbour of another producer gives the product per-slot owners.
    let neighbour = SymbolicTensor::infer(component("f", "tau") * component("g", "tau"))
        .unwrap()
        .claim_private_indices(neighbour_owner)
        .unwrap();
    let tensor = claimed.try_mul(&neighbour).unwrap();
    let rho = slot_key(slot(Full, "rho").as_view());
    let owners = tensor.proofs.private_owners.clone().unwrap();
    assert_eq!(owners.default_owner, None);
    assert_eq!(owners.owner_of(rho), Some(owner));
    let rules = TensorRules {
        reduce_gammas: true,
        evaluate_traces: true,
        epsilon_project: true,
        epsilon_norm: Some(EpsilonConvention::default()),
    };
    let loops = [
        SPENSO_TAG.tensor_symbol("bmhv_test::first_loop"),
        SPENSO_TAG.tensor_symbol("bmhv_test::second_loop"),
    ];
    for result in [
        spaces()
            .tensor_step(
                &tensor,
                &bmhv_settings(),
                None,
                &mut SettledSummands::default(),
            )
            .unwrap(),
        spaces().apply_tensor_rules(&tensor, rules).unwrap(),
    ] {
        let owners = result.proofs.private_owners.clone().unwrap();
        let leaves = result.admitted_leaf_interfaces();
        let mut renamed = HashSet::new();
        result.expression.as_view().visitor(&mut |node| {
            let AtomView::Fun(leaf) = node else {
                return true;
            };
            if !loops.contains(&leaf.get_symbol()) {
                return true;
            }
            assert!(
                leaves.lock().unwrap().contains_key(&node.to_owned()),
                "{node} lost its raw ports in {}",
                result.expression
            );
            let key = slot_key(leaf.iter().next().unwrap());
            assert_eq!(owners.owner_of(key), Some(owner), "{key} of {node}");
            if key != rho {
                renamed.insert(key);
            }
            false
        });
        assert!(
            renamed_pairs(renamed.len()),
            "{} renamed pairs in {}",
            renamed.len(),
            result.expression
        );
        for dummy in renamed {
            assert_later_pair_keeps_its_own_scope(&result, dummy, owner, later_owner);
        }
    }
}

/// A later pair of the renamed `dummy`, claimed by `later_owner`, meets the
/// renamed pair of `owner` in `result`, and each takes the scope of its own
/// producer.
fn assert_later_pair_keeps_its_own_scope(
    result: &SymbolicTensor<PartialStructure>,
    dummy: Slot<LibraryRep, AbstractIndex>,
    owner: Symbol,
    later_owner: Symbol,
) {
    let later = SymbolicTensor::infer(
        FunctionBuilder::new(vector_symbol("later_left"))
            .add_arg(dummy.to_atom())
            .finish()
            * FunctionBuilder::new(vector_symbol("later_right"))
                .add_arg(dummy.to_atom())
                .finish(),
    )
    .unwrap()
    .claim_private_indices(later_owner)
    .unwrap();
    let product = result.try_mul(&later).unwrap();
    let scoped = |producer| dummy.rep().slot(dummy.aind().scoped(producer));
    assert_eq!(
        test_support::written_uses(&product, dummy),
        0,
        "{}",
        product.expression
    );
    for producer in [owner, later_owner] {
        assert!(
            test_support::written_uses(&product, scoped(producer)) >= 2,
            "{}",
            product.expression
        );
    }
}

#[test]
fn distributed_dummies_keep_their_producer_owner_and_leaf_facts() {
    test_initialize();
    assert_distributed_dummies_keep_their_producer_owner_and_leaf_facts(
        |product| product,
        |renamed| renamed == 1,
    );
}

#[test]
fn squared_distributed_dummies_keep_their_producer_owner_and_leaf_facts() {
    test_initialize();
    // The square of the open sum copies its rewritten base, and each copy
    // renames the pairs which the distribution already renamed once. Every
    // copy of a self-loop keeps its raw ports and the producer owner of `rho`.
    let spectators = FunctionBuilder::new(vector_symbol("u"))
        .add_arg(slot(Bar, "x"))
        .finish()
        * FunctionBuilder::new(vector_symbol("v"))
            .add_arg(slot(Bar, "y"))
            .finish();
    assert_distributed_dummies_keep_their_producer_owner_and_leaf_facts(
        |product| (product + spectators).pow(2),
        |renamed| renamed >= 2,
    );
}
