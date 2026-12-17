use super::*;

#[test]
fn squared_full_trace_contracts_with_independent_projector_dummies() {
    test_initialize();
    let trace = closed(vec![gamma!(slot(Full, "mu")), gamma!(slot(Full, "nu"))]);
    let expected = Atom::num(16) * (Atom::num(4) + Atom::var(spaces().hat()));
    assert_same(&simplify(&trace.pow(2)), &expected);
}

#[test]
fn contracted_full_pair_preserves_independent_subspace_dummies() {
    test_initialize();
    let mut seed = 0x5eed_0000;
    let kinematics = Kinematics::new(6, 0, &mut seed);
    for subspace in [Bar, Hat] {
        let full = Spec::Summed(Full, 0);
        let sub = Spec::Summed(subspace, 0);
        assert_trace_matches(&kinematics, &[vec![full, sub, full, sub]]);
    }
}

#[test]
fn squared_trace_preserves_its_existing_barred_contraction() {
    test_initialize();
    let trace = closed(vec![
        gamma!(slot(Bar, "a")),
        gamma!(slot(Bar, "a")),
        gamma!(slot(Full, "mu")),
        gamma!(slot(Full, "nu")),
    ]);
    // The adjacent barred pair contributes four in each copy.
    let expected = Atom::num(256) * (Atom::num(4) + Atom::var(spaces().hat()));
    assert_same(&simplify(&trace.pow(2)), &expected);
}

#[test]
fn closed_full_trace_stays_compact_at_large_powers() {
    test_initialize();
    let trace = closed(vec![gamma!(slot(Full, "mu")), gamma!(slot(Full, "mu"))]);
    let expected = Atom::num(4) * (Atom::num(4) + Atom::var(spaces().hat()));
    assert_eq!(simplify(&trace.pow(1000)), expected.pow(1000));
}

#[test]
fn closed_mixed_trace_keeps_its_internal_sums_local_to_the_power() {
    test_initialize();
    let trace = closed(vec![
        gamma!(slot(Bar, "a")),
        gamma!(slot(Full, "b")),
        gamma!(slot(Bar, "a")),
        gamma!(slot(Full, "b")),
    ]);
    // The barred part is -32, and commuting the hatted pair gives -16 dh.
    let expected = -(Atom::num(32) + Atom::num(16) * Atom::var(spaces().hat()));
    assert_same(&simplify(&trace.pow(3)), &expected.pow(3));
}

#[test]
fn inverse_full_trace_square_is_the_reciprocal_of_its_contraction() {
    test_initialize();
    let trace = closed(vec![gamma!(slot(Full, "mu")), gamma!(slot(Full, "nu"))]);
    let contraction = Atom::num(16) * (Atom::num(4) + Atom::var(spaces().hat()));
    let actual = simplify(&trace.pow(-2));
    assert_eq!((actual * contraction).together(), Atom::one());
}

#[test]
fn inverse_epsilon_square_is_the_reciprocal_of_its_contraction() {
    test_initialize();
    for space in [Full, Bar] {
        let epsilon = FunctionBuilder::new(*EPSILON_SYMBOL)
            .add_args(["a", "b", "c", "d"].map(|name| slot(space, name)))
            .finish();
        assert_eq!(simplify(&epsilon.pow(-2)), Atom::num(24).pow(-1));
    }
    // A mixed full/barred epsilon is outside the builtin's admission domain.
    let mixed = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_arg(slot(Bar, "a"))
        .add_args(["b", "c", "d"].map(|name| slot(Full, name)))
        .finish();
    assert!(matches!(
        SymbolicTensor::infer(mixed.pow(-2)),
        Err(TensorInferenceError::InvalidBuiltinSignature { .. })
    ));
    let barred = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_args(["a", "b", "c", "d"].map(|name| slot(Bar, name)))
        .finish();
    let inert = AlgebraSettings {
        epsilon: false,
        ..bmhv_settings()
    };
    assert!(simplify_with(&barred.pow(-2), &inert).contains_symbol(*EPSILON_SYMBOL));
}

#[test]
fn embedding_inverse_vector_square_keeps_the_norm_in_the_denominator() {
    test_initialize();
    let compact = vector("k", Bar);
    let component = FunctionBuilder::new(vector_symbol("k"))
        .add_arg(slot(Bar, "x"))
        .finish();
    let tensor = SymbolicTensor::infer(component.pow(-2)).unwrap();
    let embedded = spaces()
        .embed_in_full_space(&tensor, [vector("k", Full)])
        .unwrap();
    let expected = ETS.metric_literal(&compact, &compact).pow(-1);
    let reduced = embedded.simplify_algebra(&bmhv_settings()).unwrap();
    assert_eq!(reduced.into_expression(), expected);
}

#[test]
fn embedding_inverse_square_in_a_scalar_call_inverts_one_contracted_product() {
    test_initialize();
    let component = FunctionBuilder::new(vector_symbol("k"))
        .add_arg(slot(Bar, "x"))
        .finish();
    let head = symbol!("bmhv_test::inverse_power_context"; Scalar);
    let embed_argument = |n| {
        let input = FunctionBuilder::new(head)
            .add_arg(component.pow(n))
            .finish();
        let embedded = spaces()
            .embed_in_full_space(&SymbolicTensor::infer(input).unwrap(), [vector("k", Full)])
            .unwrap()
            .into_expression();
        let AtomView::Fun(function) = embedded.as_view() else {
            panic!("expected the scalar call in {embedded}")
        };
        assert_eq!(function.get_symbol(), head);
        function.iter().next().unwrap().to_owned()
    };
    let inverse = embed_argument(-2i64);
    let AtomView::Pow(power) = inverse.as_view() else {
        panic!("expected one reciprocal in {inverse}");
    };
    let (base, exponent) = power.get_base_exp();
    assert_eq!(exponent, Atom::num(-1).as_view());
    let AtomView::Fun(bracket) = base else {
        panic!("expected a bracketed scalar denominator in {inverse}");
    };
    assert_eq!(bracket.get_symbol(), SPENSO_TAG.bracket);
    assert_eq!(
        canonical(&bracket.iter().next().unwrap().to_owned()),
        canonical(&embed_argument(2))
    );
}

#[test]
fn embedding_refuses_an_unpaired_higher_power_in_scalar_data() {
    test_initialize();
    let component = FunctionBuilder::new(vector_symbol("k"))
        .add_arg(slot(Bar, "x"))
        .finish();
    let data = FunctionBuilder::new(symbol!("bmhv_test::unpaired_power_context"; Scalar))
        .add_arg(component.pow(1_000_000))
        .finish();
    let source = SymbolicTensor::infer(data).unwrap();
    assert!(matches!(
        spaces().embed_in_full_space(&source, [vector("k", Full)]),
        Err(BmhvError::Tensor(_))
    ));
}

#[test]
fn a_squared_open_base_renames_a_declared_order_spectator_with_its_ports() {
    test_initialize();
    let head = spenso::tensor_symbol!("bmhv_test::T");
    // T has the declared port order (a, b), written as T(b, a).
    let spectator = FunctionBuilder::new(head)
        .add_arg(slot(Full, "b"))
        .add_arg(slot(Full, "a"))
        .finish();
    let facts = TensorProofs::default();
    facts
        .retain_leaf_ports(spectator.as_view(), vec![slot(Full, "a"), slot(Full, "b")])
        .unwrap();
    // The base exports a and binds b, so each copy renames b.
    let component = BmhvSpaces::with_last_argument(vector("k", Full).as_view(), slot(Full, "b"));
    let base = &spectator * component;
    let dummies = ParseState::default();
    dummies.reserve_indices(base.as_view());
    let square = ExplicitIndexOccurrences::rewritten_power(
        base.as_view(),
        base.clone(),
        Atom::num(2).as_view(),
        Some(&facts),
        &mut || dummies.fresh_index(),
    )
    .unwrap();
    let mut renamed = 0;
    square.visitor(&mut |node| {
        if let AtomView::Fun(leaf) = node
            && leaf.get_symbol() == head
        {
            assert_ne!(
                node,
                spectator.as_view(),
                "each copy renames its bound slot"
            );
            let (_, ports) = facts
                .leaf_interfaces
                .fact(node)
                .expect("a renamed copy retains its declared ports");
            assert_eq!(ports, [slot(Full, "a"), leaf.get(0).to_owned()]);
            renamed += 1;
        }
        true
    });
    assert_eq!(renamed, 2, "{square}");
}
