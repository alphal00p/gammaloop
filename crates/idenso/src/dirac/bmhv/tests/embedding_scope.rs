use super::*;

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
