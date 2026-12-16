use super::*;
use crate::network::NetworkState;
use crate::network::library::symbolic::ETS;
use crate::structure::OrderedStructure;
use crate::structure::abstract_index::AIND_SYMBOLS;
use crate::structure::dimension::Dimension;
use crate::structure::representation::{Euclidean, Lorentz, Minkowski, RepName};
use crate::{broadcast_symbol, chain, mink, p, q, slot, tensor, tensor_symbol, trace, vector};
use symbolica::atom::FunctionBuilder;
use symbolica::{function, symbol};

fn mink4() -> Representation<Minkowski> {
    Minkowski {}.new_rep(4)
}

fn chain_factor(name: Symbol) -> Atom {
    FunctionBuilder::new(name)
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .finish()
}

fn chain_factor_with_external(name: Symbol, external: Atom) -> Atom {
    FunctionBuilder::new(name)
        .add_arg(external)
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .finish()
}

fn opaque_settings() -> ParseSettings {
    ParseSettings {
        shorthand_parsing: ShorthandParsing::Opaque,
        ..Default::default()
    }
}

fn schoonschip_only_settings() -> ParseSettings {
    ParseSettings {
        shorthand_parsing: ShorthandParsing::expand_schoonschip_only(),
        ..Default::default()
    }
}

fn schoonschip_without_inner_products_settings() -> ParseSettings {
    ParseSettings {
        shorthand_parsing: ShorthandParsing::Expand {
            schoonschip: SchoonschipExpansionMode {
                inner_products: false,
                expand_schoonship: true,
                expand_inside_chains: true,
            },
            trace: true,
            chain: true,
        },
        ..Default::default()
    }
}

#[test]
fn nested_chain_and_trace_scopes_are_rejected_before_parsing() {
    let rep = mink4();
    let factor = chain_factor(tensor_symbol!(nested_scope_factor));
    let inner_chain = SPENSO_TAG.chain(
        rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(31))
            .to_atom(),
        rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(37))
            .to_atom(),
        [factor.clone()],
    );
    let inner_trace = SPENSO_TAG.trace(rep.to_symbolic([]), [factor]);
    let outer_chain = |inner: Atom| {
        SPENSO_TAG.chain(
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(41))
                .to_atom(),
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(43))
                .to_atom(),
            [inner],
        )
    };
    let outer_trace = |inner: Atom| SPENSO_TAG.trace(rep.to_symbolic([]), [inner]);
    let wrapped_inner = FunctionBuilder::new(broadcast_symbol!("nested_scope_wrapper"))
        .add_arg(Atom::num(2) * inner_trace.clone())
        .finish();

    for expression in [
        outer_chain(inner_chain.clone()),
        outer_chain(inner_trace.clone()),
        outer_trace(inner_chain.clone()),
        outer_trace(inner_trace),
        outer_chain(wrapped_inner.clone()),
    ] {
        assert!(matches!(
            expression.parse_to_atom_net::<AbstractIndex>(&ParseSettings::default()),
            Err(TensorNetworkError::ChainNesting(_))
        ));
    }
    assert!(matches!(
        outer_chain(wrapped_inner).parse_to_atom_net::<AbstractIndex>(&opaque_settings()),
        Err(TensorNetworkError::ChainNesting(_))
    ));
}

#[test]
fn sibling_and_singly_wrapped_chain_scopes_remain_valid() {
    let rep = mink4();
    let make_chain = |name, start, end| {
        SPENSO_TAG.chain(
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(start))
                .to_atom(),
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(end))
                .to_atom(),
            [chain_factor(SPENSO_TAG.tensor_symbol(name))],
        )
    };
    let first = make_chain("sibling_chain_first", 61, 67);
    let second = make_chain("sibling_chain_second", 71, 73);
    let wrapped = FunctionBuilder::new(broadcast_symbol!("single_chain_wrapper"))
        .add_arg(first.clone())
        .finish();

    assert!(
        (first * second)
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .is_ok()
    );
    assert!(
        wrapped
            .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
            .is_ok()
    );
}

#[test]
fn direct_structure_inference_rejects_nested_chain_scopes() {
    let rep = mink4();
    let inner = SPENSO_TAG.trace(
        rep.to_symbolic([]),
        [chain_factor(tensor_symbol!(nested_inference_factor))],
    );
    let expression = SPENSO_TAG.chain(
        rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(47))
            .to_atom(),
        rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(53))
            .to_atom(),
        [inner],
    );

    assert!(matches!(
        OrderedStructure::<LibraryRep, AbstractIndex>::structure_from_atom(
            expression.as_view(),
            &mut crate::structure::slot::SlotMatcher::default(),
        ),
        Err(StructureError::ParsingError(message)) if message.contains("cannot be nested")
    ));
    assert!(
        expression
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .is_err()
    );
}

#[test]
fn parse_chain_as_opaque_tensor() {
    let rep = mink4();
    let expr = chain!(
        slot!(rep, i),
        slot!(rep, j),
        chain_factor(tensor_symbol!(parse_factor_f)),
        chain_factor(tensor_symbol!(parse_factor_g)),
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.dangling_indices().len(), 2);
}

#[test]
fn parse_projected_trace_sum_preserves_tensor_structure() {
    let rep = Lorentz {}.new_rep(4);
    let factors = [
        chain_factor_with_external(
            tensor_symbol!(projected_parse_f),
            slot!(mink4(), a).to_atom(),
        ),
        chain_factor_with_external(
            tensor_symbol!(projected_parse_g),
            slot!(mink4(), b).to_atom(),
        ),
        chain_factor_with_external(
            tensor_symbol!(projected_parse_h),
            slot!(mink4(), c).to_atom(),
        ),
    ];
    let symmetric = trace!(&rep, crate::shadowing::sym(factors.clone()));
    let antisymmetric = trace!(&rep, crate::shadowing::antisym(factors));
    for settings in [opaque_settings(), ParseSettings::default()] {
        let parsed = (&symmetric + &antisymmetric)
            .parse_to_atom_net::<AbstractIndex>(&settings)
            .unwrap();
        assert_eq!(parsed.state, NetworkState::SelfDualTensor);
        assert_eq!(parsed.graph.dangling_indices().len(), 3);
    }
}

#[test]
fn parse_chain_opaque_structure_matches_expanded_graph() {
    let rep = mink4();
    let expr = chain!(
        slot!(rep, i),
        slot!(rep, j),
        chain_factor(tensor_symbol!(parse_factor_f)),
        chain_factor(tensor_symbol!(parse_factor_g)),
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.n_live(), 1);
    assert_eq!(parsed.graph.dangling_indices().len(), 2);
    let expanded = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(
        OrderedStructure::new(parsed.graph.dangling_indices()).canonical(),
        OrderedStructure::new(expanded.graph.dangling_indices()).canonical(),
    );
}

#[test]
fn parse_chain_materializes_schoonschip_endpoints() {
    let rep = mink4();
    let expr = chain!(
        vector!(compact_start, Atom::num(1), rep.to_symbolic([])),
        vector!(compact_end, Atom::num(2), rep.to_symbolic([])),
        chain_factor(tensor_symbol!(parse_endpoint_chain_f)),
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert!(parsed.state.is_scalar());
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn parse_chain_materializes_mixed_schoonschip_endpoint() {
    let rep = mink4();
    let expr = chain!(
        slot!(rep, i),
        vector!(compact_end, Atom::num(2), rep.to_symbolic([])),
        chain_factor(tensor_symbol!(parse_mixed_endpoint_chain_f)),
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.dangling_indices().len(), 1);
}

#[test]
fn parse_scalar_prefixed_chain_keeps_scalar_outside_chain() {
    let rep = mink4();
    let expr = Atom::num(-2)
        * chain!(
            slot!(rep, i),
            slot!(rep, j),
            chain_factor(tensor_symbol!(parse_prefixed_chain_f)),
        );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.dangling_indices().len(), 2);
}

#[test]
fn parse_trace_materializes_closed_links() {
    let rep = mink4();
    let expr = trace!(
        &rep,
        chain_factor(tensor_symbol!(parse_factor_f)),
        chain_factor(tensor_symbol!(parse_factor_g))
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert!(
        parsed.state.is_scalar(),
        "expected compact Schoonschip vector product `{expr}` to parse as a scalar; got state {:?} with dangling indices {:?}",
        parsed.state,
        parsed.graph.dangling_indices()
    );
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn trace_projectors_preserve_exposed_slots_and_close_with_metrics() {
    use crate::{antisym, sym};

    let trace_rep = Lorentz {}.new_rep(4);
    let external_rep = mink4();
    let factors = [
        (
            tensor_symbol!(projected_trace_f),
            slot!(external_rep, a).to_atom(),
        ),
        (
            tensor_symbol!(projected_trace_g),
            slot!(external_rep, b).to_atom(),
        ),
        (
            tensor_symbol!(projected_trace_h),
            slot!(external_rep, c).to_atom(),
        ),
        (
            tensor_symbol!(projected_trace_j),
            slot!(external_rep, d).to_atom(),
        ),
    ]
    .map(|(name, slot)| chain_factor_with_external(name, slot));
    let traces = [
        trace!(&trace_rep, sym!(; factors.clone())),
        trace!(
            &trace_rep,
            factors[0].clone(),
            antisym!(; factors[1..].iter().cloned())
        ),
    ];
    let metrics = function!(
        ETS.metric,
        slot!(external_rep, a).to_atom(),
        slot!(external_rep, b).to_atom()
    ) * function!(
        ETS.metric,
        slot!(external_rep, c).to_atom(),
        slot!(external_rep, d).to_atom()
    );
    let scale = (Atom::var(symbol!("trace_scale_x")) + Atom::num(2))
        * (Atom::var(symbol!("trace_scale_y")) + Atom::num(3));

    for settings in [ParseSettings::default(), opaque_settings()] {
        for trace in &traces {
            let open = (scale.clone() * trace)
                .parse_to_atom_net::<AbstractIndex>(&settings)
                .unwrap();
            assert_eq!(open.state, NetworkState::SelfDualTensor);
            assert_eq!(open.graph.dangling_indices().len(), 4);
            if matches!(settings.shorthand_parsing, ShorthandParsing::Opaque) {
                assert_eq!(
                    open.graph.n_live(),
                    3,
                    "the coefficient multiplies one opaque trace leaf"
                );
            }

            let closed = (Atom::num(1) + scale.clone() * trace * &metrics)
                .parse_to_atom_net::<AbstractIndex>(&settings)
                .unwrap();
            assert!(closed.state.is_scalar());
            assert!(closed.graph.dangling_indices().is_empty());
        }
    }
}

#[test]
fn parse_scalar_prefixed_trace_keeps_scalar_outside_trace() {
    let rep = mink4();
    let expr = Atom::num(-2) * trace!(&rep, chain_factor(tensor_symbol!(parse_prefixed_trace_f)));

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert!(parsed.state.is_scalar());
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn parse_trace_closes_links_and_keeps_external_indices() {
    let trace_rep = Lorentz {}.new_rep(4);
    let external_rep = mink4();
    let expr = trace!(
        &trace_rep,
        chain_factor_with_external(
            tensor_symbol!(parse_factor_f),
            slot!(external_rep, a).to_atom()
        ),
        chain_factor_with_external(
            tensor_symbol!(parse_factor_g),
            slot!(external_rep, b).to_atom()
        ),
        chain_factor_with_external(
            tensor_symbol!(parse_factor_h),
            slot!(external_rep, c).to_atom()
        ),
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.dangling_indices().len(), 3);
}

#[test]
fn parse_trace_as_opaque_tensor_with_fast_structure() {
    let trace_rep = Lorentz {}.new_rep(4);
    let external_rep = mink4();
    let expr = trace!(
        &trace_rep,
        chain_factor_with_external(
            tensor_symbol!(parse_factor_f),
            slot!(external_rep, a).to_atom()
        ),
        chain_factor_with_external(
            tensor_symbol!(parse_factor_g),
            slot!(external_rep, b).to_atom()
        ),
        chain_factor_with_external(
            tensor_symbol!(parse_factor_h),
            slot!(external_rep, c).to_atom()
        ),
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.dangling_indices().len(), 3);
}

#[test]
fn parse_trace_opaque_structure_matches_expanded_graph() {
    let trace_rep = Lorentz {}.new_rep(4);
    let external_rep = mink4();
    let expr = trace!(
        &trace_rep,
        chain_factor_with_external(
            tensor_symbol!(parse_factor_f),
            slot!(external_rep, a).to_atom()
        ),
        chain_factor_with_external(
            tensor_symbol!(parse_factor_g),
            slot!(external_rep, b).to_atom()
        ),
        chain_factor_with_external(
            tensor_symbol!(parse_factor_h),
            slot!(external_rep, c).to_atom()
        ),
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.n_live(), 1);
    assert_eq!(parsed.graph.dangling_indices().len(), 3);
    let expanded = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(
        OrderedStructure::new(parsed.graph.dangling_indices()).canonical(),
        OrderedStructure::new(expanded.graph.dangling_indices()).canonical(),
    );
}

#[test]
fn parse_four_factor_trace_closes_links_and_keeps_external_indices() {
    let trace_rep = Lorentz {}.new_rep(4);
    let external_rep = mink4();
    let expr = trace!(
        &trace_rep,
        chain_factor_with_external(
            tensor_symbol!(parse_factor_f),
            slot!(external_rep, a).to_atom()
        ),
        chain_factor_with_external(
            tensor_symbol!(parse_factor_g),
            slot!(external_rep, b).to_atom()
        ),
        chain_factor_with_external(
            tensor_symbol!(parse_factor_h),
            slot!(external_rep, c).to_atom()
        ),
        chain_factor_with_external(tensor_symbol!(trace_q), slot!(external_rep, d).to_atom()),
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.dangling_indices().len(), 4);
}

#[test]
fn parse_single_factor_trace_closes_dualizable_links() {
    let rep = Lorentz {}.new_rep(4);
    let expr = trace!(&rep, chain_factor(tensor_symbol!(parse_factor_f)));

    let mut parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert!(
        parsed.state.is_scalar(),
        "got state {:?} with dangling indices {:?}",
        parsed.state,
        parsed.graph.dangling_indices()
    );
    assert!(parsed.graph.dangling_indices().is_empty());

    parsed.simple_execute();
    assert!(parsed.result_scalar().is_ok());
}

#[test]
fn empty_trace_over_a_compact_slice_is_its_length() {
    let d = Dimension::from(symbol!("slice_trace::d"));
    let dh = Dimension::from(symbol!("slice_trace::dh"));
    let color = LibraryRep::new_dual("cof").unwrap();
    for (representation, expected) in [
        (
            LibraryRep::from(Minkowski {})
                .new_rep(4)
                .slice(1, 3)
                .unwrap(),
            Atom::num(3),
        ),
        (
            LibraryRep::from(Minkowski {})
                .new_rep(d)
                .slice(0, 4)
                .unwrap(),
            Atom::num(4),
        ),
        (
            LibraryRep::from(Minkowski {})
                .new_rep(d)
                .slice(4, dh)
                .unwrap(),
            dh.to_symbolic(),
        ),
        (color.dual().new_rep(d).slice(0, 3).unwrap(), Atom::num(3)),
    ] {
        let expr = FunctionBuilder::new(SPENSO_TAG.trace)
            .add_arg(representation.to_symbolic([]))
            .finish();
        let mut parsed = expr
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        parsed.simple_execute();
        let ExecutionResult::Val(value) = parsed.result_scalar().unwrap() else {
            panic!("{expr} has a value");
        };
        assert_eq!(value.as_ref(), &expected, "{expr}");
    }
}

#[test]
fn self_traced_factor_contracts_its_remaining_slot() {
    // Tracing a factor with itself must leave its other slot contractible,
    // whichever representation is traced and whatever the slot's variance.
    let lorentz = Lorentz {}.new_rep(3);
    let euclidean = Euclidean {}.new_rep(2);
    let dualizable_trace = tensor!(dualizable_trace_a, slot!(lorentz, j))
        * tensor!(
            dualizable_trace_b,
            slot!(lorentz, i),
            slot!(lorentz.dual(), j),
            slot!(lorentz.dual(), i)
        );
    let self_dual_trace = tensor!(self_dual_trace_a, slot!(lorentz.dual(), j))
        * tensor!(
            self_dual_trace_b,
            slot!(euclidean, i),
            slot!(euclidean, i),
            slot!(lorentz, j)
        );

    for expr in [dualizable_trace, self_dual_trace] {
        let mut parsed = expr
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        parsed.simple_execute();
        assert!(parsed.result_scalar().is_ok(), "{expr}");
    }
}

#[test]
fn parse_empty_trace_unwraps_representation_dimension() {
    let rep = mink4();
    let expr = trace!(&rep);

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::PureScalar);
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn parse_empty_chain_as_endpoint_metric() {
    let rep = mink4();
    let expr = chain!(slot!(rep, i), slot!(rep, j));

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.dangling_indices().len(), 2);
}

#[test]
fn opaque_schoonschip_vectors_parse_as_tensor_scalar() {
    let expr = p!(q!(mink!(4)));

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::Scalar);
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn parse_slot_metric_as_tensor() {
    let rep = mink4();
    let expr = ETS.metric(slot!(rep, i).to_atom(), slot!(rep, j).to_atom());

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.n_live(), 1);
    assert_eq!(parsed.graph.dangling_indices().len(), 2);
}

#[test]
fn dual_slot_metric_preserves_strict_tensor_interfaces_and_closed_value() {
    use crate::network::library::symbolic::{ExplicitKey, TensorLibrary};
    use crate::structure::slot::IsAbstractSlot;

    type Net = Network<
        NetworkStore<ParamTensor<ShadowedStructure<AbstractIndex>>, Atom>,
        ExplicitKey<AbstractIndex>,
        Symbol,
    >;
    let rep = Lorentz {}.new_rep(3);
    let metric = rep.id(0, 1);
    let mut expected_slots = vec![
        rep.dual().slot::<AbstractIndex, _>(0usize).to_lib(),
        rep.slot::<AbstractIndex, _>(1usize).to_lib(),
    ];
    expected_slots.sort();
    let mut lib = TensorLibrary::<ParamTensor<ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
    lib.update_ids();

    for filter in [
        StrictTensorFilter::Tagged,
        StrictTensorFilter::TaggedChecked,
        StrictTensorFilter::ContainsReps,
    ] {
        let settings = ParseSettings::default().with_strict_tensor_filter(filter);
        assert!(metric.is_tensorial(filter));
        assert!(!function!(AIND_SYMBOLS.dind, 0).is_tensorial(filter));
        let open = Net::try_from_view(metric.as_view(), &lib, &settings).unwrap();
        let mut slots = open.graph.dangling_indices();
        slots.sort();
        assert_eq!(slots, expected_slots);
        assert_eq!(open.state, NetworkState::Tensor);

        // Closing the two exposed slots must evaluate the identity trace, not
        // leave a symbolic metric inside a scalar coefficient.
        let closed = &metric * rep.id(1, 0);
        let mut closed = Net::try_from_view(closed.as_view(), &lib, &settings).unwrap();
        closed
            .execute::<Sequential, SmallestDegree, _, _, _>(&lib, &ErroringLibrary::new())
            .unwrap();
        let ExecutionResult::Val(value) = closed.result_scalar().unwrap() else {
            panic!("expected the finite identity trace");
        };
        assert_eq!(value.as_ref(), &Atom::num(3));
    }
}

#[test]
fn three_argument_metric_inner_product_is_not_parser_syntax() {
    let rep = mink4();
    let expr = function!(
        ETS.metric,
        rep.to_symbolic([]),
        Atom::var(symbol!("compact_p")),
        Atom::var(symbol!("compact_q"))
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::PureScalar);
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn three_argument_dot_is_invalid_parser_syntax() {
    let rep = mink4();
    let expr = function!(
        SPENSO_TAG.dot,
        rep.to_symbolic([]),
        Atom::var(symbol!("compact_p")),
        Atom::var(symbol!("compact_q"))
    );

    let err = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap_err();

    assert!(matches!(err, TensorNetworkError::InvalidDotFunction(_)));
}

#[test]
fn malformed_broadcast_arities_are_invalid_parser_syntax() {
    let broadcast = symbol!(
        "spenso::parse_malformed_broadcast",
        tag = SPENSO_TAG.broadcast
    );
    let expressions = [
        FunctionBuilder::new(broadcast).finish(),
        FunctionBuilder::new(broadcast)
            .add_arg(Atom::num(1))
            .add_arg(Atom::num(2))
            .finish(),
    ];

    for expression in expressions {
        let err = expression
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap_err();

        assert!(matches!(err, TensorNetworkError::TooManyArgsFunction(_)));
    }
}

#[test]
fn parse_schoonschipped_metric_product() {
    let rep = mink4();
    let expr = function!(
        ETS.metric,
        vector!(compact_p, rep.to_symbolic([])),
        vector!(compact_q, rep.to_symbolic([]))
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert!(parsed.state.is_scalar());
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn inner_product_schoonschip_can_be_disabled() {
    let rep = mink4();
    let expr = function!(
        ETS.metric,
        vector!(compact_p, rep.to_symbolic([])),
        vector!(compact_q, rep.to_symbolic([]))
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&schoonschip_without_inner_products_settings())
        .unwrap();

    assert!(parsed.state.is_scalar());
    assert!(parsed.graph.dangling_indices().is_empty());
    assert_eq!(parsed.graph.n_live(), 1);
}

#[test]
fn parse_schoonschipped_metric_with_open_slot() {
    let rep = mink4();
    let expr = ETS.metric(
        slot!(rep, i).to_atom(),
        vector!(compact_p, rep.to_symbolic([])),
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.dangling_indices().len(), 1);
}

#[test]
fn parse_schoonschipped_higher_rank_tensor_keeps_open_slots() {
    let rep = mink4();
    let expr = tensor!(
        schoonschip_higher_rank_fixture,
        slot!(rep, i).to_atom(),
        vector!(compact_p, rep.to_symbolic([])),
        slot!(rep, j).to_atom()
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert!(parsed.graph.n_live() > 1);
    assert_eq!(parsed.graph.dangling_indices().len(), 2);
}

#[test]
fn schoonschip_only_expands_compact_vectors() {
    let rep = mink4();
    let expr = tensor!(
        schoonschip_higher_rank_fixture,
        slot!(rep, i).to_atom(),
        vector!(compact_p, rep.to_symbolic([])),
        slot!(rep, j).to_atom()
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&schoonschip_only_settings())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert!(parsed.graph.n_live() > 1);
    assert_eq!(parsed.graph.dangling_indices().len(), 2);
}

#[test]
fn representation_valued_scalar_metadata_is_not_a_compact_vector() {
    let rep = mink4();
    let metadata = function!(symbol!("parser_scalar_rep_metadata"), rep.to_symbolic([]));
    let expr = tensor!(parser_metadata_tensor, metadata, slot!(rep, i).to_atom());

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.n_live(), 1);
    assert_eq!(parsed.graph.dangling_indices().len(), 1);
}

#[test]
fn opaque_schoonschipped_metric_product_parses_as_tensor_scalar() {
    let rep = mink4();
    let expr = function!(
        ETS.metric,
        vector!(compact_p, rep.to_symbolic([])),
        vector!(compact_q, rep.to_symbolic([]))
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::Scalar);
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn parse_schoonschipped_metric_sum_product() {
    let rep = mink4();
    let k1 = vector!(k, Atom::num(1), rep.to_symbolic([]));
    let k2 = vector!(k, Atom::num(2), rep.to_symbolic([]));
    let p = vector!(compact_p, Atom::num(3), rep.to_symbolic([]));
    let expr = function!(ETS.metric, k1 + k2, p);

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert!(parsed.state.is_scalar());
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn parse_schoonschipped_dot_product() {
    let rep = mink4();
    let expr = function!(
        SPENSO_TAG.dot,
        vector!(compact_p, rep.to_symbolic([])),
        vector!(compact_q, rep.to_symbolic([]))
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert!(parsed.state.is_scalar());
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn scalar_weighted_compact_vector_contracts_to_minkowski_inner_product() {
    let rep = mink4();
    let p = vector!(weighted_p, rep.to_symbolic([]));
    let a = Atom::var(symbol!("weighted_a"));
    let b = Atom::var(symbol!("weighted_b"));
    let inner_product = (0..4).fold(Atom::Zero, |sum, component| {
        let index = function!(AIND_SYMBOLS.cind, component);
        let sign = if component == 0 { 1 } else { -1 };
        sum + Atom::num(sign) * tensor!(weighted_f, &index) * vector!(weighted_p, index)
    });

    for weight in [Atom::num(-2), a.clone(), a + b] {
        let expression = tensor!(weighted_f, &weight * &p);
        let mut parsed = expression
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        parsed.simple_execute();
        let actual: Atom = parsed.result_scalar().unwrap().into();
        assert!((actual - &weight * &inner_product).expand().is_zero());
    }
}

#[test]
fn parsing_preserves_two_compact_vectors_in_an_opaque_argument() {
    let rep = mink4();
    let product =
        vector!(ambiguous_p, rep.to_symbolic([])) * vector!(ambiguous_q, rep.to_symbolic([]));
    let expression = tensor!(ambiguous_f, product);

    let mut parsed = expression
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    parsed.simple_execute();
    let actual: Atom = parsed.result_scalar().unwrap().into();
    assert!((actual - &expression).expand().is_zero());
}

#[test]
fn parsing_preserves_compact_and_explicit_tensors_in_an_opaque_argument() {
    let rep = mink4();
    let product =
        vector!(ambiguous_p, rep.to_symbolic([])) * tensor!(ambiguous_explicit, slot!(rep, i));
    let expression = tensor!(ambiguous_f, product);

    let mut parsed = expression
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    parsed.simple_execute();
    let actual: Atom = parsed.result_scalar().unwrap().into();
    assert!((actual - &expression).expand().is_zero());
}

#[test]
fn compact_metric_preserves_spectators_while_dot_rejects_them() {
    let compact = mink4();
    let spectators = [Lorentz {}.new_rep(4).to_lib(), compact.to_lib()];
    for spectator in spectators {
        let slots = [
            slot!(spectator, a).to_atom(),
            slot!(spectator, b).to_atom(),
            slot!(spectator, c).to_atom(),
            slot!(spectator, d).to_atom(),
        ];
        let left = tensor!(compact_left, &slots[0], &slots[1], compact.to_symbolic([]));
        let right = tensor!(compact_right, &slots[2], &slots[3], compact.to_symbolic([]));
        for head in [SPENSO_TAG.dot, ETS.metric] {
            let expr = function!(head, &left, &right);
            if head == SPENSO_TAG.dot {
                for settings in [ParseSettings::default(), opaque_settings()] {
                    assert!(expr.parse_to_atom_net::<AbstractIndex>(&settings).is_err());
                }
                continue;
            }
            let parsed = expr
                .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
                .unwrap();
            let external = parsed.graph.dangling_indices();
            assert_eq!(external.len(), slots.len());
            for slot in &slots {
                assert!(external.contains(
                    &Slot::<LibraryRep, AbstractIndex>::try_from(slot.as_view()).unwrap()
                ));
            }
        }
    }
}

#[test]
fn compact_metric_contracts_only_repeated_spectators() {
    let rep = mink4();
    let a = slot!(rep, a).to_atom();
    let b = slot!(rep, b).to_atom();
    let c = slot!(rep, c).to_atom();
    let expr = function!(
        ETS.metric,
        tensor!(compact_left, &a, &b, rep.to_symbolic([])),
        tensor!(compact_right, &b, &c, rep.to_symbolic([]))
    );
    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    let external = parsed.graph.dangling_indices();
    assert_eq!(external.len(), 2);
    for slot in [&a, &c] {
        assert!(
            external
                .contains(&Slot::<LibraryRep, AbstractIndex>::try_from(slot.as_view()).unwrap())
        );
    }
}

#[test]
fn multiple_compact_axes_do_not_choose_an_implicit_contraction() {
    let state = ParseState::<AbstractIndex>::default();
    let materializer = materialization::SchoonschipMaterializer::with_mode(
        &state,
        SchoonschipExpansionMode::full(),
    );
    let rep = mink4();
    for other in [rep.to_symbolic([]), Lorentz {}.new_rep(4).to_symbolic([])] {
        let expr = function!(
            SPENSO_TAG.dot,
            tensor!(compact_left, rep.to_symbolic([]), &other),
            tensor!(compact_right, rep.to_symbolic([]), &other)
        );
        assert!(!materializer.contains_schoonschip_shorthand(expr.as_view()));
    }
}

#[test]
fn opaque_schoonschipped_dot_product_parses_as_tensor_scalar() {
    let rep = mink4();
    let expr = function!(
        SPENSO_TAG.dot,
        vector!(compact_p, rep.to_symbolic([])),
        vector!(compact_q, rep.to_symbolic([]))
    );

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::Scalar);
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn parse_linear_schoonschipped_dot_product() {
    let rep = mink4();
    let p = vector!(compact_p, rep.to_symbolic([]));
    let q = vector!(compact_q, rep.to_symbolic([]));
    let r = vector!(r, rep.to_symbolic([]));
    let expr = function!(SPENSO_TAG.dot, p + q, r);

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert!(parsed.state.is_scalar());
    assert!(parsed.graph.dangling_indices().is_empty());
}

#[test]
fn parse_chain_materializes_schoonschip_factor_argument() {
    let rep = mink4();
    let compact_vector = vector!(compact_p, rep.to_symbolic([]));
    let factor = FunctionBuilder::new(tensor_symbol!(parse_factor_f))
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .add_arg(&compact_vector)
        .finish();
    let expr = chain!(slot!(rep, i), slot!(rep, j), factor);

    let parsed = expr
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(parsed.state, NetworkState::SelfDualTensor);
    assert_eq!(parsed.graph.dangling_indices().len(), 2);
    assert_eq!(parsed.store.tensors.len(), 2);
}

#[test]
fn dual_slot_metrics_remain_tensors_in_products_and_sums() {
    let rep = Lorentz {}.new_rep(4);
    let self_dual = mink4();
    let identity = ETS.metric(slot!(rep, i).to_atom(), slot!(rep.dual(), j).to_atom());
    let product = &identity
        * ETS.metric(
            slot!(self_dual, mu).to_atom(),
            slot!(self_dual, nu).to_atom(),
        );
    let other = function!(
        tensor_symbol!(dual_metric_sum_term),
        slot!(rep, i).to_atom(),
        slot!(rep.dual(), j).to_atom(),
        slot!(self_dual, mu).to_atom(),
        slot!(self_dual, nu).to_atom()
    );
    for filter in [
        StrictTensorFilter::Tagged,
        StrictTensorFilter::TaggedChecked,
        StrictTensorFilter::ContainsReps,
    ] {
        for mut settings in [ParseSettings::default(), opaque_settings()] {
            settings.strict_tensor_filter = filter;
            for precontract in [false, true] {
                settings.precontract_scalars = precontract;
                for (expression, rank) in [(&identity, 2), (&product, 4), (&(&product + &other), 4)]
                {
                    let parsed = expression
                        .parse_to_atom_net::<AbstractIndex>(&settings)
                        .unwrap();
                    assert_eq!(parsed.state, NetworkState::Tensor, "{expression}");
                    assert_eq!(parsed.graph.dangling_indices().len(), rank);
                }
                assert!(
                    (&identity + Atom::one())
                        .parse_to_atom_net::<AbstractIndex>(&settings)
                        .is_err()
                );
            }
        }
    }
}

#[test]
fn parser_and_inference_share_serialized_dummy_reservations() {
    let state = ParseState::<AbstractIndex>::default();
    let written = AbstractIndex::new_dummy_at(1_000_000);
    let slot = Minkowski {}
        .new_slot::<AbstractIndex, _, _>(4, written)
        .to_atom();
    state.reserve_indices(slot.as_view());
    let clone = state.clone();
    let first = state.next();
    let second = clone.next();
    assert_ne!(first.to_atom(), written.to_atom());
    assert_ne!(second.to_atom(), first.to_atom());
    let global = state.fresh_index();
    let another = ParseState::<AbstractIndex>::default().fresh_index();
    assert_ne!(global.to_atom(), another.to_atom());
    assert!(clone.reserved_indices.borrow().contains(&global.to_atom()));
}

#[test]
fn opaque_leaf_keeps_logical_order_separate_from_component_storage() {
    let slots = [Minkowski {}.new_slot(4, 31), Minkowski {}.new_slot(4, 7)];
    let source = FunctionBuilder::new(tensor_symbol!(logical_network_leaf))
        .add_args(slots.map(|slot| slot.to_atom()))
        .finish();
    let network = source
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();
    let node = network.graph.graph.node_id(network.graph.head());
    assert_eq!(
        network.graph.logical_slots(node).unwrap(),
        slots.map(|slot| slot.to_lib())
    );
    assert_ne!(
        network.graph.slots(node),
        network.graph.logical_slots(node).unwrap()
    );
    assert_eq!(
        network.graph.logical_slot_order.len(),
        network.graph.graph.n_hedges()
    );
}

#[test]
fn registered_vector_sums_preserve_all_ports() {
    let a = slot!(mink4(), sum_a).to_atom();
    let b = slot!(mink4(), sum_b).to_atom();
    let c = slot!(mink4(), sum_c).to_atom();
    let q = crate::vector_symbol!(sum_registered_q);
    let source = function!(q, 2, &c) * crate::g!(&a, &b) + function!(q, 4, &b) * crate::g!(&a, &c);
    for precontract_scalars in [false, true] {
        let network = source
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings {
                precontract_scalars,
                ..opaque_settings()
            })
            .unwrap();
        network.graph.graph.check().unwrap();
        assert_eq!(network.graph.dangling_indices().len(), 3);
    }
}

#[test]
fn precontracted_scalar_sources_keep_factorization_and_normalizer_calls() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static CALLS: AtomicUsize = AtomicUsize::new(0);
    let hook = symbol!(
        "parser_scalar_fold::hook";
        Scalar;
        norm = |_, _| { CALLS.fetch_add(1, Ordering::SeqCst); }
    );
    let (a, b, c, d) = symbol!(
        "parser_scalar_fold::a",
        "parser_scalar_fold::b",
        "parser_scalar_fold::c",
        "parser_scalar_fold::d"
    );
    let left = Atom::var(a) + Atom::var(b);
    let right = Atom::var(c) + Atom::var(d);
    let payload = function!(hook, left.clone());
    let sources = [
        left.clone().pow(3) * &right * &payload,
        left.clone().pow(3) + right.clone().pow(2) + &payload,
        Atom::num(0.1) * &left * &right * &payload,
        Atom::num(0.1) * &left + Atom::num(0.2) * &right + &payload,
        &left + &left,
    ];
    for source in sources {
        CALLS.store(0, Ordering::SeqCst);
        let parsed = source
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(parsed.state, NetworkState::PureScalar);
        assert_eq!(parsed.store.scalar, vec![source]);
        assert!(parsed.store.tensors.is_empty());
        assert_eq!(parsed.graph.n_live(), 1);
        assert_eq!(CALLS.load(Ordering::SeqCst), 0);
    }
}

#[test]
fn mixed_scalar_coefficient_retains_order_and_tensor_admission() {
    let (a, b, c, d) = symbol!(
        "parser_mixed_fold::a",
        "parser_mixed_fold::b",
        "parser_mixed_fold::c",
        "parser_mixed_fold::d"
    );
    let coefficient =
        Atom::num(0.1) * (Atom::var(a) + Atom::var(b)).pow(3) * (Atom::var(c) + Atom::var(d));
    let tensor = tensor!(parser_mixed_fold_tensor, mink!(4, parser_mixed_mu));
    let source = &coefficient * &tensor;
    let parsed = source
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(parsed.store.scalar, vec![coefficient.clone()]);
    assert_eq!(parsed.graph.dangling_indices().len(), 1);
    let dot = function!(
        SPENSO_TAG.dot,
        vector!(parser_mixed_p, mink!(4)),
        vector!(parser_mixed_q, mink!(4))
    );
    let parsed_sum = (&coefficient + dot)
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap();
    assert_eq!(parsed_sum.store.scalar, vec![coefficient]);
    assert_eq!(parsed_sum.store.tensors.len(), 1);
    assert!(
        (source + Atom::one())
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .is_err()
    );
}

#[test]
fn parser_scope_reuse_keeps_custom_inference_checked() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static CALLS: AtomicUsize = AtomicUsize::new(0);
    struct CustomStructure;
    impl StructureFromAtom for CustomStructure {
        fn structure_from_atom(
            value: AtomView<'_>,
            matcher: &mut SlotMatcher,
        ) -> Result<Canonicalized<Self>, StructureError> {
            CALLS.fetch_add(1, Ordering::SeqCst);
            OrderedStructure::<LibraryRep, AbstractIndex>::structure_from_atom(value, matcher)
                .map(|structure| structure.map_canonical(|_| Self))
        }
    }
    let rep = mink4();
    let source = tensor!(parser_scope_reuse_custom, mink!(4, scope_reuse_i));
    source.validate_chain_like_nesting().unwrap();
    let state = ParseState::<AbstractIndex> {
        chain_scope_validated: true,
        ..Default::default()
    }
    .with_view(source.as_view());
    assert_eq!(state.current_view(), source.as_view());
    CustomStructure::structure_from_parser(&state).unwrap();
    assert_eq!(CALLS.load(Ordering::SeqCst), 1);

    // An unvalidated state, including one rebound after normalization, retains
    // the public checked entry for both built-in structure implementations.
    let nested = SPENSO_TAG.trace(
        rep.to_symbolic([]),
        [SPENSO_TAG.trace(
            rep.to_symbolic([]),
            [chain_factor(tensor_symbol!(scope_reuse_inner))],
        )],
    );
    let generated = state.materialized().with_view(nested.as_view());
    assert!(!generated.chain_scope_validated);
    assert!(matches!(
        OrderedStructure::<LibraryRep, AbstractIndex>::structure_from_parser(&generated),
        Err(StructureError::ParsingError(message)) if message.contains("cannot be nested")
    ));
    assert!(matches!(
        ShadowedStructure::<AbstractIndex>::structure_from_parser(&generated),
        Err(StructureError::ParsingError(message)) if message.contains("cannot be nested")
    ));
    assert!(CustomStructure::structure_from_parser(&generated).is_err());
    assert_eq!(CALLS.load(Ordering::SeqCst), 2);
}

#[test]
fn scalar_broadcast_descent_does_not_inherit_scope_validation() {
    let rep = mink4();
    let inner = SPENSO_TAG.trace(
        rep.to_symbolic([]),
        [chain_factor(tensor_symbol!(scalar_broadcast_scope_leaf))],
    );
    let nested = SPENSO_TAG.trace(rep.to_symbolic([]), [inner.clone()]);
    let broadcast = symbol!("parser_scope::scalar_broadcast"; Scalar; tags = [
        SPENSO_TAG.broadcast.clone()
    ]);
    let source = function!(broadcast, nested);
    // Scalar metadata is intentionally opaque to the root validator, whereas
    // the explicit broadcast parser descends through this same function.
    source.validate_chain_like_nesting().unwrap();
    let error = source
        .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
        .unwrap_err();
    assert!(error.to_string().contains("cannot be nested"), "{error}");
    assert!(
        function!(broadcast, inner)
            .parse_to_atom_net::<AbstractIndex>(&opaque_settings())
            .is_ok()
    );
}

#[test]
fn materialized_callback_output_rechecks_chain_scope() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static LOWERED: AtomicUsize = AtomicUsize::new(0);
    let vector = crate::vector_symbol!(
        "parser_scope::callback_vector",
        norm = |value, out| {
            if let AtomView::Fun(function) = value
                && let Some(argument) = function.iter().next()
                && Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_ok()
            {
                LOWERED.fetch_add(1, Ordering::SeqCst);
                let rep = mink4();
                let inner = SPENSO_TAG.trace(
                    rep.to_symbolic([]),
                    [chain_factor(tensor_symbol!(callback_scope_leaf))],
                );
                let nested = SPENSO_TAG.trace(rep.to_symbolic([]), [inner]);
                **out = function!(tensor_symbol!(callback_scope_result), argument, nested);
            }
        }
    );
    let source = function!(
        tensor_symbol!(callback_scope_owner),
        function!(vector, mink4().to_symbolic([]))
    );
    source.validate_chain_like_nesting().unwrap();
    assert_eq!(LOWERED.load(Ordering::SeqCst), 0);
    let error = source
        .parse_to_atom_net::<AbstractIndex>(&schoonschip_only_settings())
        .unwrap_err();
    assert!(LOWERED.load(Ordering::SeqCst) > 0);
    assert!(error.to_string().contains("cannot be nested"), "{error}");
}

#[test]
fn scalar_sum_parsing_preserves_factorized_coefficients() {
    let x = Atom::var(symbol!("sum_parse_x"));
    let y = Atom::var(symbol!("sum_parse_y"));
    let expression = Atom::sum(
        (1..65).map(|i| function!(symbol!("sum_parse_f"), i) * (&x + i).pow(2) / (&y + i)),
    );

    for precontract_scalars in [true, false] {
        let settings = ParseSettings {
            precontract_scalars,
            ..Default::default()
        };
        let mut parsed = expression
            .parse_to_atom_net::<AbstractIndex>(&settings)
            .unwrap();
        assert_eq!(parsed.state, NetworkState::PureScalar);
        if precontract_scalars {
            assert_eq!(parsed.graph.n_live(), 1);
            assert_eq!(parsed.store.scalar, vec![expression.clone()]);
        }
        parsed.simple_execute();
        let actual: Atom = parsed.result_scalar().unwrap().into();
        assert_eq!(actual, expression);
    }
}

#[test]
fn scalar_sum_parsing_batches_coefficients_alongside_tensor_contractions() {
    let index = slot!(mink4(), sum_parse_i).to_atom();
    let tensors = vector!(sum_parse_p, &index) * vector!(sum_parse_q, &index)
        + vector!(sum_parse_r, &index) * vector!(sum_parse_s, &index);
    let expected_tensors = Atom::sum((0..4).map(|component| {
        let index = function!(AIND_SYMBOLS.cind, component);
        let sign = if component == 0 { 1 } else { -1 };
        Atom::num(sign) * vector!(sum_parse_p, &index) * vector!(sum_parse_q, &index)
            + Atom::num(sign) * vector!(sum_parse_r, &index) * vector!(sum_parse_s, &index)
    }));
    let coefficients = Atom::sum((1..65).map(|i| function!(symbol!("sum_parse_coefficient"), i)));
    let x = Atom::var(symbol!("sum_parse_factor_x"));
    let y = Atom::var(symbol!("sum_parse_factor_y"));
    let weights = [
        Atom::num((2, 3)) + Atom::i() * Atom::num((5, 7)),
        Atom::num(2).pow(80) + 1 + Atom::i() * Atom::num((11, 13)),
    ];
    let factorized_coefficients = Atom::sum((1..65).map(|i| {
        &weights[i % weights.len()]
            * function!(symbol!("sum_parse_factorized_coefficient"), i, &x + &y)
            * (&x + i).pow(11)
            / (&y + i)
    }));

    // Exercise both a mixed sum and the path with no pure scalar summands.
    for coefficients in [Atom::Zero, coefficients, factorized_coefficients] {
        let expression = &tensors + &coefficients;
        let mut parsed = expression
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(parsed.state, NetworkState::Scalar);
        if !coefficients.is_zero() {
            assert!(parsed.store.scalar.contains(&coefficients));
        }
        let mut aliased = parsed.clone();
        let aliases = aliased.alias_scalar_refs(|_, _| true);
        parsed.simple_execute();
        let actual: Atom = parsed.result_scalar().unwrap().into();
        assert_eq!(actual, &expected_tensors + &coefficients);
        aliased.simple_execute();
        let aliased_result: Atom = aliased.result_scalar().unwrap().into();
        assert_eq!(
            aliased.resolve_scalar_aliases(&aliases, aliased_result),
            &expected_tensors + coefficients
        );
    }
}

#[test]
fn mixed_scalar_sum_preserves_inexact_rest_then_first_order() {
    let index = slot!(mink4(), sum_parse_inexact_i).to_atom();
    let tensor = vector!(sum_parse_inexact_p, &index) * vector!(sum_parse_inexact_q, &index);
    let x = Atom::var(symbol!("sum_parse_inexact_x"));
    let coefficients = Atom::sum(
        [0.1, -0.2, 1.0e30]
            .into_iter()
            .enumerate()
            .map(|(i, weight)| {
                Atom::num(weight)
                    * function!(symbol!("sum_parse_inexact_coefficient"), i)
                    * (&x + i + 1).pow(3)
            }),
    );
    let source = &tensor + &coefficients;
    let AtomView::Add(sum) = source.as_view() else {
        unreachable!()
    };
    let mut terms = sum.iter();
    let first = terms.next().unwrap();
    // This is the pre-existing inexact accumulation contract, not an
    // associative-arithmetic identity or a tolerance-based comparison.
    let mut expected_coefficient = Atom::Zero;
    for term in terms.chain(std::iter::once(first)) {
        if term != tensor.as_view() {
            expected_coefficient += term;
        }
    }
    let mut parsed = source
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(parsed.state, NetworkState::Scalar);
    assert_eq!(parsed.store.scalar, vec![expected_coefficient.clone()]);
    let expected_tensor = Atom::sum((0..4).map(|component| {
        let index = function!(AIND_SYMBOLS.cind, component);
        let sign = if component == 0 { 1 } else { -1 };
        Atom::num(sign)
            * vector!(sum_parse_inexact_p, &index)
            * vector!(sum_parse_inexact_q, &index)
    }));
    parsed.simple_execute();
    let actual: Atom = parsed.result_scalar().unwrap().into();
    assert_eq!(actual, expected_tensor + expected_coefficient);
}

#[test]
fn scalar_sum_parsing_still_rejects_incompatible_tensor_summands() {
    let expression = Atom::var(symbol!("sum_parse_incompatible"))
        + vector!(sum_parse_open, slot!(mink4(), sum_parse_i));
    for precontract_scalars in [true, false] {
        let settings = ParseSettings {
            precontract_scalars,
            ..Default::default()
        };
        assert!(matches!(
            expression.parse_to_atom_net::<AbstractIndex>(&settings),
            Err(TensorNetworkError::IncompatibleSummand(_))
        ));
    }

    // Structure discovery deliberately skips compatibility checks on later terms.
    let settings = ParseSettings {
        take_first_term_from_sum: true,
        ..Default::default()
    };
    let parsed = expression
        .parse_to_atom_net::<AbstractIndex>(&settings)
        .unwrap();
    let AtomView::Add(sum) = expression.as_view() else {
        unreachable!()
    };
    let first = sum.iter().next().unwrap();
    let expected = first
        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(parsed.state, expected.state);
    assert_eq!(
        parsed.graph.dangling_indices(),
        expected.graph.dangling_indices()
    );
}
