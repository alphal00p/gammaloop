//! A four-dimensional declaration is a valid tensor expression by itself,
//! before any later simplification pass reads it.

use super::*;
use spenso::structure::partial::PartialStructureExt;

fn declare(expression: Atom, vectors: &[&str]) -> SymbolicTensor<PartialStructure> {
    let tensor = SymbolicTensor::infer(expression).unwrap();
    spaces()
        .declare_four_dimensional(&tensor, vectors.iter().map(|name| vector_symbol(name)))
        .unwrap()
}

/// The published interface is the one independent inference reads from the
/// declared syntax. Re-inference checks the result in this test only.
#[track_caller]
fn assert_admissible(declared: &SymbolicTensor<PartialStructure>) {
    let reinferred = SymbolicTensor::infer(declared.expression().clone())
        .unwrap_or_else(|error| panic!("{}: {error}", declared.expression()));
    assert_eq!(
        reinferred.structure().logical_slots(),
        declared.structure().logical_slots(),
        "{}",
        declared.expression()
    );
}

fn epsilon(operands: [Atom; 4]) -> Atom {
    FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_args(&operands)
        .finish()
}

fn dot(left: Atom, right: Atom) -> Atom {
    FunctionBuilder::new(SPENSO_TAG.dot)
        .add_arg(left)
        .add_arg(right)
        .finish()
}

#[test]
fn a_declared_epsilon_operand_keeps_every_port_full() {
    test_initialize();
    let operands = |p| [p, vector("q", Full), vector("r", Full), vector("s", Full)];
    let declared = declare(epsilon(operands(vector("p", Full))), &["p"]);
    assert_admissible(&declared);
    // Only the declared port reads a barred part, through its embedding.
    let [_, q, r, s] = operands(vector("p", Full));
    let expected = epsilon([slot(Full, "x"), q, r, s])
        * embedding(Bar, "x", "y")
        * BmhvSpaces::with_last_argument(vector("p", Full).as_view(), slot(Bar, "y"));
    assert_same(&canonical(declared.expression()), &canonical(&expected));
    // A hatted declared operand has no barred part.
    let hatted = ["p", "q", "r", "s"].map(|name| vector(name, Hat));
    assert_eq!(declare(epsilon(hatted), &["p"]).expression(), &Atom::Zero);
}

#[test]
fn a_declared_scalar_product_distributes_over_sums_and_weights() {
    test_initialize();
    let weight = index("w");
    for head in [SPENSO_TAG.dot, ETS.metric] {
        let product = |left: Atom, right: Atom| {
            FunctionBuilder::new(head)
                .add_arg(left)
                .add_arg(right)
                .finish()
        };
        let partner = vector("q", Full) + &weight * vector("r", Full);
        let declared = declare(product(vector("p", Full), partner), &["p"]);
        assert_admissible(&declared);
        let expected = product(vector("p", Bar), vector("q", Bar))
            + &weight * product(vector("p", Bar), vector("r", Bar));
        assert_same(declared.expression(), &expected);
    }
    // A weighted declared operand keeps its weight on each partner.
    let declared = declare(
        dot(
            &weight * vector("p", Full),
            vector("q", Full) + vector("r", Full),
        ),
        &["p"],
    );
    assert_admissible(&declared);
    let expected = &weight
        * (dot(vector("p", Bar), vector("q", Bar)) + dot(vector("p", Bar), vector("r", Bar)));
    assert_same(declared.expression(), &expected);
}

#[test]
fn a_hatted_declared_scalar_product_vanishes() {
    test_initialize();
    let partner = vector("q", Hat) + index("w") * vector("r", Hat);
    for declared in [
        declare(dot(vector("p", Hat), partner.clone()), &["p"]),
        declare(ETS.metric_literal(vector("p", Hat), partner), &["p"]),
    ] {
        assert_eq!(declared.expression(), &Atom::Zero);
    }
}

#[test]
fn a_free_compact_vector_keeps_its_full_port() {
    test_initialize();
    let declared = declare(vector("p", Full), &["p"]);
    assert_admissible(&declared);
    assert_eq!(declared.rank(), 1);
    let full = LibraryRep::from(Minkowski {}).to_symbolic([Atom::var(spaces().full())]);
    let expected = BmhvSpaces::embedding(Bar, full, slot(Bar, "x"))
        * BmhvSpaces::with_last_argument(vector("p", Full).as_view(), slot(Bar, "x"));
    assert_same(&canonical(declared.expression()), &canonical(&expected));
    assert_eq!(declare(vector("p", Hat), &["p"]).expression(), &Atom::Zero);
}

#[test]
fn a_broadcast_wrapper_keeps_its_full_port_while_a_slash_stays_barred() {
    test_initialize();
    let broadcast = spenso::broadcast_symbol!("bmhv_decl_broadcast");
    let wrap = |argument| FunctionBuilder::new(broadcast).add_arg(argument).finish();
    let declared = declare(wrap(vector("p", Full)), &["p"]);
    assert_admissible(&declared);
    assert_eq!(declared.rank(), 1);
    let full = LibraryRep::from(Minkowski {}).to_symbolic([Atom::var(spaces().full())]);
    let expected = wrap(
        BmhvSpaces::embedding(Bar, full, slot(Bar, "x"))
            * BmhvSpaces::with_last_argument(vector("p", Full).as_view(), slot(Bar, "x")),
    );
    assert_same(&canonical(declared.expression()), &canonical(&expected));
    let hatted = SymbolicTensor::infer(wrap(vector("p", Hat))).unwrap();
    assert!(matches!(
        spaces().declare_four_dimensional(&hatted, [vector_symbol("p")]),
        Err(BmhvError::UnsupportedVectorPosition(_))
    ));
    let slash = declare(open(vec![gamma!(vector("p", Full))]), &["p"]);
    assert_admissible(&slash);
    assert_same(slash.expression(), &open(vec![gamma!(vector("p", Bar))]));
    assert_eq!(
        declare(open(vec![gamma!(vector("p", Hat))]), &["p"]).expression(),
        &Atom::Zero
    );
}

#[test]
fn chain_endpoints_keep_matching_full_slots() {
    test_initialize();
    let carrier = spenso::tensor_symbol!("bmhv_decl_chain_carrier");
    let word = FunctionBuilder::new(carrier)
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .finish();
    let chain = |left: Atom, right: Atom| {
        FunctionBuilder::new(SPENSO_TAG.chain)
            .add_arg(left)
            .add_arg(right)
            .add_arg(&word)
            .finish()
    };
    let free_slot = slot(Full, "j");
    let free_expected = SymbolicTensor::infer(BmhvSpaces::with_last_argument(
        vector("q", Full).as_view(),
        free_slot.clone(),
    ))
    .unwrap();
    for (input, expected_chain) in [
        (
            chain(vector("p", Full), free_slot.clone()),
            chain(slot(Full, "x"), free_slot.clone()),
        ),
        (
            chain(free_slot.clone(), vector("p", Full)),
            chain(free_slot.clone(), slot(Full, "x")),
        ),
    ] {
        let declared = declare(input, &["p"]);
        assert_admissible(&declared);
        assert_eq!(
            declared.structure().logical_slots(),
            free_expected.structure().logical_slots()
        );
        let expected = expected_chain
            * embedding(Bar, "x", "y")
            * BmhvSpaces::with_last_argument(vector("p", Full).as_view(), slot(Bar, "y"));
        assert_same(&canonical(declared.expression()), &canonical(&expected));
    }
    assert_eq!(
        declare(chain(vector("p", Hat), slot(Hat, "j")), &["p"]).expression(),
        &Atom::Zero
    );
    assert_eq!(
        declare(chain(slot(Hat, "j"), vector("p", Hat)), &["p"]).expression(),
        &Atom::Zero
    );
}

#[test]
fn a_flat_metric_keeps_matching_full_slots() {
    test_initialize();
    let flat = |left: Atom, right: Atom| {
        FunctionBuilder::new(ETS.flat)
            .add_arg(left)
            .add_arg(right)
            .finish()
    };
    let free_slot = slot(Full, "j");
    let free_expected = SymbolicTensor::infer(BmhvSpaces::with_last_argument(
        vector("q", Full).as_view(),
        free_slot.clone(),
    ))
    .unwrap();
    for (input, expected_flat) in [
        (
            flat(vector("p", Full), free_slot.clone()),
            flat(slot(Full, "x"), free_slot.clone()),
        ),
        (
            flat(free_slot.clone(), vector("p", Full)),
            flat(free_slot.clone(), slot(Full, "x")),
        ),
    ] {
        let declared = declare(input, &["p"]);
        assert_admissible(&declared);
        assert_eq!(
            declared.structure().logical_slots(),
            free_expected.structure().logical_slots()
        );
        let expected = expected_flat
            * embedding(Bar, "x", "y")
            * BmhvSpaces::with_last_argument(vector("p", Full).as_view(), slot(Bar, "y"));
        assert_same(&canonical(declared.expression()), &canonical(&expected));
    }
    assert_eq!(
        declare(flat(vector("p", Hat), slot(Hat, "j")), &["p"]).expression(),
        &Atom::Zero
    );
    // A mixed hatted sum drops only the declared term and keeps the hatted port.
    let hat_slot = slot(Hat, "j");
    let hat_expected = SymbolicTensor::infer(BmhvSpaces::with_last_argument(
        vector("q", Hat).as_view(),
        hat_slot.clone(),
    ))
    .unwrap();
    for (input, expected) in [
        (
            flat(vector("p", Hat) + vector("q", Hat), hat_slot.clone()),
            flat(vector("q", Hat), hat_slot.clone()),
        ),
        (
            flat(hat_slot.clone(), vector("p", Hat) + vector("q", Hat)),
            flat(hat_slot.clone(), vector("q", Hat)),
        ),
    ] {
        let declared = declare(input, &["p"]);
        assert_admissible(&declared);
        assert_eq!(
            declared.structure().logical_slots(),
            hat_expected.structure().logical_slots()
        );
        assert_same(declared.expression(), &expected);
    }
    let mixed_epsilon = declare(
        epsilon([
            vector("p", Hat) + vector("q", Hat),
            vector("r", Hat),
            vector("s", Hat),
            vector("t", Hat),
        ]),
        &["p"],
    );
    assert_admissible(&mixed_epsilon);
    assert_same(
        mixed_epsilon.expression(),
        &epsilon([
            vector("q", Hat),
            vector("r", Hat),
            vector("s", Hat),
            vector("t", Hat),
        ]),
    );
    // A vanishing scalar weight on an undeclared operand zeroes the enclosing tensor.
    let hatted_norm = dot(vector("k", Hat), vector("k", Hat));
    assert_eq!(
        declare(flat(&hatted_norm * vector("q", Hat), hat_slot), &["k"]).expression(),
        &Atom::Zero
    );
    assert_eq!(
        declare(
            dot(&hatted_norm * vector("q", Full), vector("r", Full)),
            &["k"]
        )
        .expression(),
        &Atom::Zero
    );
    assert_eq!(
        declare(
            epsilon([
                &hatted_norm * vector("q", Hat),
                vector("r", Hat),
                vector("s", Hat),
                vector("t", Hat),
            ]),
            &["k"],
        )
        .expression(),
        &Atom::Zero
    );
    // Literal or rewritten zero scalar metadata on a generic tensor leaf is preserved.
    let bis_slot = |name| {
        LibraryRep::from(Bispinor {})
            .new_rep(4)
            .to_symbolic([index(name)])
    };
    let gammaadj_with = |metadata: Atom| {
        FunctionBuilder::new(AGS.gammaadj)
            .add_arg(metadata)
            .add_arg(bis_slot("i"))
            .add_arg(bis_slot("j"))
            .add_arg(slot(Full, "mu"))
            .finish()
    };
    let literal_zero_meta = gammaadj_with(Atom::Zero);
    let unchanged = declare(literal_zero_meta.clone(), &[]);
    assert_admissible(&unchanged);
    assert_same(unchanged.expression(), &literal_zero_meta);
    let rewritten_zero_meta = declare(gammaadj_with(hatted_norm), &["k"]);
    assert_admissible(&rewritten_zero_meta);
    assert_same(rewritten_zero_meta.expression(), &literal_zero_meta);
    // An explicitly contracted scalar metadata prefix on PiBar is rewritten as metadata, not a port.
    let contracted_hat_scalar =
        BmhvSpaces::with_last_argument(vector("k", Hat).as_view(), slot(Hat, "x"))
            * BmhvSpaces::with_last_argument(vector("r", Hat).as_view(), slot(Hat, "x"));
    let pibar_with = |metadata: Atom| {
        FunctionBuilder::new(BMHV.bar)
            .add_arg(metadata)
            .add_arg(slot(Full, "mu"))
            .add_arg(slot(Bar, "a"))
            .finish()
    };
    let declared_pibar = declare(pibar_with(contracted_hat_scalar), &["k"]);
    assert_admissible(&declared_pibar);
    assert_same(declared_pibar.expression(), &pibar_with(Atom::Zero));
}

#[test]
fn a_scalar_weight_is_declared_in_its_own_scope() {
    test_initialize();
    let hatted_norm = dot(vector("k", Hat), vector("k", Hat));
    let weighted = || &hatted_norm * vector("p", Full);
    // The tensor-valued weight has a scalar interface, so only its
    // declaration can remove the hatted norm.
    assert_eq!(
        declare(dot(weighted(), vector("q", Full)), &["k", "p"]).expression(),
        &Atom::Zero
    );
    let operands = [
        weighted(),
        vector("q", Full),
        vector("r", Full),
        vector("s", Full),
    ];
    assert_eq!(
        declare(epsilon(operands), &["k", "p"]).expression(),
        &Atom::Zero
    );
}

#[test]
fn an_indexed_operand_contracts_with_the_declared_vector_on_a_local_label() {
    test_initialize();
    let indexed =
        |name| BmhvSpaces::with_last_argument(vector(name, Full).as_view(), slot(Full, "i"));
    for head in [SPENSO_TAG.dot, ETS.metric] {
        let product = FunctionBuilder::new(head)
            .add_arg(indexed("q"))
            .add_arg(vector("p", Full))
            .finish();
        // The outer spectator writes the label that the product binds.
        let declared = declare(&product * indexed("r"), &["p"]);
        assert_admissible(&declared);
        let expected = BmhvSpaces::with_last_argument(vector("q", Full).as_view(), slot(Full, "y"))
            * embedding(Bar, "y", "x")
            * BmhvSpaces::with_last_argument(vector("p", Full).as_view(), slot(Bar, "x"))
            * indexed("r");
        assert_same(&canonical(declared.expression()), &canonical(&expected));
    }
}

#[test]
fn a_declared_epsilon_power_keeps_each_copy_in_its_own_scope() {
    test_initialize();
    let epsilon = epsilon([
        vector("p", Full),
        vector("q", Full),
        vector("r", Full),
        vector("s", Full),
    ]);
    let scalar = declare(epsilon.clone(), &["p"]);
    let reduce = |tensor: &SymbolicTensor<PartialStructure>| {
        tensor
            .simplify_algebra(&bmhv_settings())
            .unwrap()
            .into_expression()
    };
    for exponent in [2, -1] {
        let declared = declare(epsilon.pow(Atom::num(exponent)), &["p"]);
        assert_admissible(&declared);
        let typed = scalar
            .pow(&SymbolicTensor::infer(Atom::num(exponent)).unwrap())
            .unwrap();
        assert_same(&reduce(&declared), &reduce(&typed));
    }
}
