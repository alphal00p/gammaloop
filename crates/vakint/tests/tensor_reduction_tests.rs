mod test_utils;
use symbolica::atom::AtomCore;
use test_utils::{TestVakint, compare_output, get_vakint};
use vakint::vakint_parse;
use vakint::{TensorReductionMethod, Vakint, VakintSettings};

const ONE_LOOP_TOPOLOGY: &str = "I1L(muvsq,1)";
const TWO_LOOP_TOPOLOGY: &str = "I2L(mUVsq,1,2,1)";

// Open rank-two and scalar terms have different Lorentz domains and must
// be projected independently. Odd vacuum rank still vanishes as intended.
const REDUCTION_1L_A: &[(&str, &str)] = &[
    ("k(1,1)*k(1,2)", "-(2*ε-4)^-1*dot(k(1),k(1))*g(1,2)"),
    ("k(1,3)*p(1,3)", "0"),
];

// Internal scalar powers are already contracted; their indices cannot be
// reused as the free slots of a metric in the same product.
const REDUCTION_1L_B: &[(&str, &str)] = &[
    ("dot(k(1),k(1))^2*g(1,2)", "dot(k(1),k(1))^2*g(1,2)"),
    (
        "k(1,1)*k(1,2)*p(2,1)*p(3,2)",
        "-(2*ε-4)^-1*dot(p(2),p(3))*dot(k(1),k(1))",
    ),
];

const REDUCTION_2L_A: &[(&str, &str)] = &[
    (
        "dot(k(1),k(1))*dot(k(2),k(2))*g(1,2)",
        "dot(k(1),k(1))*dot(k(2),k(2))*g(1,2)",
    ),
    ("k(2,3)*p(1,3)", "0"),
    (
        "k(1,1)*k(2,2)*p(2,1)*p(3,2)",
        "-(2*ε-4)^-1*dot(p(2),p(3))*dot(k(1),k(2))",
    ),
];

fn assert_exact_reductions(vakint: &TestVakint, topology: &str, cases: &[(&str, &str)]) {
    for (numerator, expected) in cases {
        let integral = vakint_parse!(format!("({numerator})*topo({topology})")).unwrap();
        _ = compare_output(
            vakint
                .tensor_reduce(integral.as_view())
                .as_ref()
                .map(|a| a.as_view()),
            vakint_parse!(format!("({expected})*topo({topology})")).unwrap(),
        );
    }
}

/// The default FeynKit backend need not reproduce FORM's term layout, but it
/// must reproduce the pinned AlphaLoop outputs algebraically, without FORM.
fn assert_feynkit_matches_pinned_reductions(topology: &str, cases: &[(&str, &str)]) {
    let vakint = get_vakint(VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        form_exe_path: "/definitely/not/a/form/executable".into(),
        ..VakintSettings::default()
    });
    assert_eq!(
        vakint.settings.tensor_reduction_method,
        TensorReductionMethod::FeynKit
    );
    for (numerator, expected) in cases {
        let integral = vakint_parse!(format!("({numerator})*topo({topology})")).unwrap();
        let expected = vakint_parse!(format!("({expected})*topo({topology})")).unwrap();
        let actual = vakint.tensor_reduce(integral.as_view()).unwrap();
        let actual = Vakint::convert_to_dot_notation(&vakint.settings, actual.as_view()).unwrap();
        let difference = (&actual - &expected).together().cancel();
        assert!(
            difference.is_zero(),
            "FeynKit differs from the pinned AlphaLoop reduction of {numerator}:\nFeynKit: {actual}\nAlphaLoop: {expected}\nDifference: {difference}"
        );
    }
}

#[test]
fn feynkit_tensor_reduction_matches_pinned_1l_a() {
    assert_feynkit_matches_pinned_reductions(ONE_LOOP_TOPOLOGY, REDUCTION_1L_A);
}

#[test]
fn feynkit_tensor_reduction_matches_pinned_1l_b() {
    assert_feynkit_matches_pinned_reductions(ONE_LOOP_TOPOLOGY, REDUCTION_1L_B);
}

#[test]
fn feynkit_tensor_reduction_matches_pinned_2l_a() {
    assert_feynkit_matches_pinned_reductions(TWO_LOOP_TOPOLOGY, REDUCTION_2L_A);
}

#[test]
fn test_reduction_1l_a() {
    let vakint = get_vakint(VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        // Preserve these historical exact-output tests as coverage of the FORM backend.
        tensor_reduction_method: TensorReductionMethod::AlphaLoop,
        ..VakintSettings::default()
    });

    assert_exact_reductions(&vakint, ONE_LOOP_TOPOLOGY, REDUCTION_1L_A);
    let malformed = vakint_parse!("(k(1,1)*k(1,2)+k(1,3)*p(1,3))*topo(I1L(muvsq,1))").unwrap();
    assert!(matches!(
        vakint.tensor_reduce(malformed.as_view()),
        Err(vakint::VakintError::InvalidNumerator(_))
    ));
}

#[test]
fn test_reduction_1l_b() {
    let vakint = get_vakint(VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        tensor_reduction_method: TensorReductionMethod::AlphaLoop,
        ..VakintSettings::default()
    });

    assert_exact_reductions(&vakint, ONE_LOOP_TOPOLOGY, REDUCTION_1L_B);
}

#[test]
fn test_reduction_2l_a() {
    let vakint = get_vakint(VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        tensor_reduction_method: TensorReductionMethod::AlphaLoop,
        ..VakintSettings::default()
    });

    assert_exact_reductions(&vakint, TWO_LOOP_TOPOLOGY, REDUCTION_2L_A);
}

#[allow(dead_code)]
fn run_tensor_reduction_tests() {
    test_reduction_1l_a();
    test_reduction_1l_b();
    test_reduction_2l_a();
}

#[test]
fn public_parser_initializes_dot_attributes_before_first_input() {
    // Parsing is a public entry point and must also work before Vakint::new().
    let input = vakint_parse!("dot(k(1),k(2))+dot(k(2),k(1))").unwrap();
    let expected = vakint_parse!(
        "2*vakint::dot(vakint::k(1),vakint::k(2))",
        "public_parser_test"
    )
    .unwrap();
    assert_eq!(input, expected);
    assert_eq!(vakint_parse!("dot(2*k(1),k(2))").unwrap(), expected);
}

#[test]
fn dot_conversion_preserves_factorized_scalar_powers() {
    use vakint::Vakint;

    let _ = vakint::symbols::S.dot;
    for expression in [
        "(dot(p(5),k(1))+dot(k(1),k(2)))^2",
        "(dot(p(5),k(1))+dot(k(1),k(2)))^3",
        "(dot(p(5),k(1))+dot(k(1),k(2)))^4",
        "(dot(p(5),k(1))+dot(k(1),k(2)))^2*dot(p(5),k(1))",
        "((dot(p(5),k(1))+dot(k(1),k(2)))^2+dot(k(1),k(1)))^3",
        "(dot(p(5),k(1))+dot(k(1),k(2)))*(dot(p(5),k(1))+dot(k(1),k(1)))",
    ] {
        let numerator = vakint_parse!(expression).unwrap();
        let indexed = Vakint::convert_from_dot_notation(numerator.as_view());
        let round_trip =
            Vakint::convert_to_dot_notation(&VakintSettings::default(), indexed.as_view()).unwrap();
        // Every copy of a scalar contraction, including both copies in a
        // square, needs independent summed indices. The exact round trip must
        // preserve the original scalar factors without expanding either side.
        assert_eq!(
            round_trip, numerator,
            "conversion changed the scalar contractions of {expression}"
        );
    }
}

#[test]
fn tensor_reduction_of_powered_scalar_sum_matches_angular_average() {
    use symbolica::atom::AtomCore;

    for project_onto_tensor_integrals in [false, true] {
        let vakint = get_vakint(VakintSettings {
            project_onto_tensor_integrals,
            use_dot_product_notation: true,
            epsilon_symbol: "eps".into(),
            ..VakintSettings::default()
        });
        let input = vakint_parse!("(dot(k(1),p(1))+dot(k(1),p(2)))^2*topo(I1L(muvsq,1))").unwrap();
        // Vacuum isotropy gives <k_mu k_nu> = g_mu_nu k^2/D.
        // In particular, both diagonal terms need the same 1/D as the cross term.
        let expected = vakint_parse!(
            "dot(k(1),k(1))*(dot(p(1),p(1))+2*dot(p(1),p(2))+dot(p(2),p(2)))/(4-2*eps)*topo(I1L(muvsq,1))"
        )
        .unwrap();
        let input = vakint.to_canonical(input.as_view(), false).unwrap();
        let expected = vakint.to_canonical(expected.as_view(), false).unwrap();
        let actual = vakint.tensor_reduce(input.as_view()).unwrap();
        assert!(
            (actual - expected).together().cancel().is_zero(),
            "project_onto_tensor_integrals={project_onto_tensor_integrals}"
        );
    }
}

#[test]
fn tensor_reduction_preserves_factorized_scalar_cancellation() {
    use symbolica::{
        atom::{Atom, AtomCore},
        id::Replacement,
    };

    let vakint = get_vakint(VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        ..VakintSettings::default()
    });
    let a = vakint_parse!("dot(p(5),k(1))").unwrap();
    let b = vakint_parse!("dot(k(1),k(2))").unwrap();
    let c = vakint_parse!("dot(k(1),k(1))").unwrap();
    let numerator: symbolica::atom::Atom = 8 * (&a + &b) * &a * c.clone().pow(2)
        - 4 * (&a + &b).pow(2) * c.clone().pow(2)
        - 4 * a.pow(2) * c.clone().pow(2);
    let scalar: symbolica::atom::Atom = -4 * b.pow(2) * c.pow(2);
    // Both displayed expressions have degree at most two in each of a, b, c.
    // Their exact values on three distinct points per variable therefore
    // certify the complete identity, with no polynomial conversion or expansion.
    for a_value in [-1, 0, 1] {
        for b_value in [-1, 0, 1] {
            for c_value in [-1, 0, 1] {
                let replacements = [
                    Replacement::new(a.clone(), Atom::num(a_value)),
                    Replacement::new(b.clone(), Atom::num(b_value)),
                    Replacement::new(c.clone(), Atom::num(c_value)),
                ];
                assert_eq!(
                    numerator.replace_multiple(&replacements),
                    scalar.replace_multiple(&replacements),
                );
            }
        }
    }
    let topology =
        vakint_parse!("topo(prop(1,edge(1,1),k(1),muvsq,5)*prop(2,edge(1,1),k(2),muvsq,3))")
            .unwrap();
    let expected = vakint
        .to_canonical((&scalar * &topology).as_view(), false)
        .unwrap();

    // A numerator containing only internal scalar products is already tensor
    // reduced. The complete GL06 source is identically this monomial, with no
    // external p(5) dependence, before any angular or radial integration.
    for (label, input) in [
        ("scalar control", scalar),
        ("complete factorized source", numerator),
    ] {
        let canonical = vakint
            .to_canonical((input * &topology).as_view(), false)
            .unwrap();
        let actual = vakint.tensor_reduce(canonical.as_view()).unwrap();
        assert_eq!(
            actual.collect_factors(),
            expected.collect_factors(),
            "{label} tensor reduction differs from the exact scalar source"
        );
    }
}

#[test]
fn dot_conversion_preserves_existing_indices() {
    use vakint::Vakint;

    let _ = vakint::symbols::S.dot;
    let indexed = vakint_parse!("(p(5,dot_dummy_ind(9))+k(1,dot_dummy_ind(9)))^2").unwrap();
    let scalar = vakint_parse!("(dot(p(5),k(1))+dot(k(1),k(2)))^2").unwrap();
    for (label, input) in [
        ("already indexed", indexed.clone()),
        ("mixed old and new indices", indexed * scalar),
    ] {
        let converted = Vakint::convert_from_dot_notation(input.as_view());
        let twice = Vakint::convert_from_dot_notation(converted.as_view());
        let expected =
            Vakint::convert_to_dot_notation(&VakintSettings::default(), input.as_view()).unwrap();
        let actual =
            Vakint::convert_to_dot_notation(&VakintSettings::default(), converted.as_view())
                .unwrap();
        assert_eq!(converted, twice, "dot conversion must be idempotent");
        if label == "already indexed" {
            assert_eq!(
                converted, input,
                "no dot notation must require no conversion"
            );
        }
        assert_eq!(
            actual, expected,
            "{label} changed a pre-existing contraction"
        );
    }
}

#[test]
fn dot_conversion_reserves_numeric_and_represented_source_slots() {
    use vakint::Vakint;

    let _ = &*vakint::symbols::S;
    for source_slot in ["2", "spenso::mink(D,2)"] {
        let source = vakint_parse!(format!("(a+b)^7*dot(p(3),k(1))*k(1,{source_slot})")).unwrap();
        let converted = Vakint::convert_from_dot_notation(source.as_view());
        let expected = vakint_parse!(format!(
            "(a+b)^7*p(3,dot_dummy_ind(3))*k(1,dot_dummy_ind(3))*k(1,{source_slot})"
        ))
        .unwrap();
        assert_eq!(converted, expected);
        assert_eq!(
            Vakint::convert_from_dot_notation(converted.as_view()),
            converted
        );
    }
}

#[test]
fn dot_conversion_binds_native_vector_representations() {
    use vakint::Vakint;

    let _ = &*vakint::symbols::S;
    for vector in [
        "spenso::δ(spenso::cind(1),spenso::mink(D))",
        "v(5,spenso::mink(D))",
    ] {
        let source = vakint_parse!(format!("(a+b)^7*dot({vector},p(3))")).unwrap();
        let indexed_vector = vector.replace("spenso::mink(D)", "spenso::mink(D,dot_dummy_ind(2))");
        let expected =
            vakint_parse!(format!("(a+b)^7*{indexed_vector}*p(3,dot_dummy_ind(2))")).unwrap();
        let converted = Vakint::convert_from_dot_notation(source.as_view());
        assert_eq!(converted, expected);
        assert_eq!(
            Vakint::convert_from_dot_notation(converted.as_view()),
            converted
        );
    }
}

#[test]
fn dot_conversion_retains_independent_scopes_in_factored_products() {
    use symbolica::atom::AtomCore;
    use vakint::Vakint;

    let _ = vakint::symbols::S.dot;
    let spectator = vakint_parse!("(alpha+beta)^11").unwrap();
    let source = &spectator
        * vakint_parse!("(dot(k(1),p(1))+dot(k(1),p(2)))^3*(dot(k(2),p(1))+dot(k(2),p(2)))^2")
            .unwrap();
    let converted = Vakint::convert_from_dot_notation(source.as_view());
    assert!(converted.contains(&spectator));
    assert_eq!(
        Vakint::convert_from_dot_notation(converted.as_view()),
        converted
    );
    let restored =
        Vakint::convert_to_dot_notation(&VakintSettings::default(), converted.as_view()).unwrap();
    assert_eq!(restored, source);
}

#[test]
fn dot_conversion_preserves_reciprocal_powers() {
    use symbolica::atom::AtomCore;
    use vakint::Vakint;

    let _ = vakint::symbols::S.dot;
    for expression in [
        "dot(p(5),k(1))^-2",
        "(dot(p(5),k(1))+dot(k(1),k(2)))^-1",
        "(dot(p(5),k(1))+dot(k(1),k(2)))^-2",
        "(dot(p(5),k(1))+dot(k(1),k(2)))^-3",
    ] {
        let input = vakint_parse!(expression).unwrap();
        let converted = Vakint::convert_from_dot_notation(input.as_view());
        assert_eq!(
            converted,
            Vakint::convert_from_dot_notation(converted.as_view()),
            "dot conversion must be idempotent"
        );
        // Inverting the scalar coefficient exposes every repeated contraction
        // to the exact structural round-trip check, without integrating an
        // input with a non-polynomial energy numerator.
        let reciprocal = Vakint::convert_to_dot_notation(
            &VakintSettings::default(),
            converted.pow(-1).as_view(),
        )
        .unwrap();
        let expected = input.pow(-1);
        assert_eq!(
            reciprocal, expected,
            "{expression} changed its reciprocal scalar contractions"
        );
    }
}

#[test]
fn loop_normalization_uses_numeric_imaginary_coefficients() {
    use symbolica::atom::{Atom, AtomCore};
    use vakint::LoopNormalizationFactor;

    let settings = VakintSettings::default();
    // Canonical user symbols can be imported from a persisted Symbolica state.
    // Their registration must not change a built-in normalization's algebra.
    let symbolic_i = vakint_parse!("symbolica::{}::𝑖").unwrap();
    assert_ne!(symbolic_i, Atom::i());
    assert_eq!(vakint_parse!("1𝑖").unwrap(), Atom::i());
    for normalization in [
        LoopNormalizationFactor::pySecDec,
        LoopNormalizationFactor::FMFTandMATAD,
    ] {
        let expression = normalization.to_atom(&settings).unwrap();
        assert!(
            !expression
                .get_all_symbols(true)
                .contains(&symbolic_i.get_symbol().unwrap())
        );
        for loops in [1, 2, 3] {
            let actual = expression
                .replace(vakint_parse!("n_loops").unwrap())
                .with(Atom::num(loops))
                .replace(vakint_parse!(&settings.epsilon_symbol).unwrap())
                .with(Atom::Zero);
            let expected = vakint_parse!("1𝑖*𝜋^2").unwrap().pow(-loops);
            assert!((actual - expected).together().is_zero());
        }
    }
}

#[test]
fn tensor_reduction_preserves_complex_numeric_coefficients() {
    use symbolica::atom::AtomCore;

    let vakint = get_vakint(VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        ..VakintSettings::default()
    });
    for coefficient in [
        "1𝑖",
        "-1𝑖",
        "1𝑖/16",
        "-1𝑖/16",
        "2𝑖",
        "3𝑖/16",
        "1+1𝑖",
        "1-1𝑖/16",
        "123456789012345678901234567890𝑖/16",
    ] {
        let coefficient = vakint_parse!(coefficient).unwrap();
        let (_, sanitized, indices) = vakint
            .vakint
            .sanitize_user_expressions(&vakint.settings, coefficient.as_view(), false, &[])
            .unwrap();
        let round_trip = vakint
            .vakint
            .process_form_output(&vakint.settings, sanitized, indices, Default::default())
            .unwrap();
        assert_eq!(round_trip, coefficient);

        // Exercise FORM itself as well as the Rust round trip: a parser may
        // accept malformed products that FORM rejects (such as (*i_/16)).
        let source = &coefficient * vakint_parse!("k(1,1)*k(1,2)*topo(I1L(muvsq,1))").unwrap();
        let actual = vakint.tensor_reduce(source.as_view()).unwrap();
        let expected = coefficient
            * vakint_parse!("-(2*ε-4)^-1*dot(k(1),k(1))*g(1,2)*topo(I1L(muvsq,1))").unwrap();
        assert!((actual - expected).together().is_zero());
    }
}

#[test]
fn tensor_reduction_preserves_symbolica_user_namespaces() {
    use symbolica::atom::AtomCore;

    let vakint = get_vakint(VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        ..VakintSettings::default()
    });
    // A same-spelled user variable/function must retain its full identity when
    // escaped for FORM; only Vakint's namespace is stripped before escaping.
    for coefficient in [
        "symbolica::{}::x",
        "symbolica::{}::𝑖",
        "symbolica::{}::f(vakint::{}::x)",
    ] {
        let coefficient_atom = vakint_parse!(coefficient).unwrap();
        let (header, sanitized, indices) = vakint
            .vakint
            .sanitize_user_expressions(&vakint.settings, coefficient_atom.as_view(), false, &[])
            .unwrap();
        let round_trip = vakint
            .vakint
            .process_form_output(
                &vakint.settings,
                sanitized.clone(),
                indices,
                Default::default(),
            )
            .unwrap();
        println!(
            "FORM_NAMESPACE_ROUNDTRIP coefficient={} header={header:?} sanitized={sanitized:?} actual={} expected={}",
            coefficient,
            round_trip.to_canonical_string(),
            coefficient_atom.to_canonical_string(),
        );
        let input = vakint_parse!(format!(
            "({coefficient})*k(1,1)*k(1,2)*topo(prop(1,edge(1,1),k(1),muvsq,1))"
        ))
        .unwrap();
        let canonical = vakint.to_canonical(input.as_view(), true).unwrap();
        let reduced = vakint.tensor_reduce(canonical.as_view()).unwrap();
        let expected = vakint_parse!(format!(
            "-({coefficient})*(2*ε-4)^-1*dot(k(1),k(1))*g(1,2)*topo(I1L(muvsq,1))"
        ))
        .unwrap();
        assert!(
            round_trip == coefficient_atom,
            "no-FORM namespace round trip changed {coefficient}: actual={}, expected={}; tensor actual={}, expected={}",
            round_trip.to_canonical_string(),
            coefficient_atom.to_canonical_string(),
            reduced.to_canonical_string(),
            expected.to_canonical_string(),
        );
        assert!(
            // Normalize the scalar epsilon denominator's sign; the exact
            // namespace identity was independently checked above.
            (reduced.clone() - &expected).together().is_zero(),
            "namespace round trip changed {coefficient}: actual={}, expected={}",
            reduced.to_canonical_string(),
            expected.to_canonical_string(),
        );
    }
}

#[test]
fn whole_numerator_and_tensor_projection_preserve_structured_open_slots() {
    use symbolica::{
        atom::AtomCore,
        domains::{algebraic::AlgebraicExtension, rational::Q},
    };

    let mut vakint = get_vakint(VakintSettings::default());
    let input = vakint_parse!("(1+2𝑖)*(user_space::a+user_space::b)*tensor(user_space::chain(mink(D,mu)),mink(D,mu))*k(1,mink(D,mu))*k(1,mink(D,nu))*topo(I1L(muvsq,1))").unwrap();
    let projected = vakint.tensor_reduce(input.as_view()).unwrap();
    vakint.settings.project_onto_tensor_integrals = false;
    let whole = vakint.tensor_reduce(input.as_view()).unwrap();
    let whole = vakint::Vakint::convert_to_dot_notation(&vakint.settings, whole.as_view())
        .unwrap_or_else(|error| panic!("{error}; whole={whole}; projected={projected}"));
    let projected =
        vakint::Vakint::convert_to_dot_notation(&vakint.settings, projected.as_view()).unwrap();
    // Expansion is confined to the analytically integrated numerator. FORM
    // distributes the complete coefficient, while the projected path keeps it,
    // and cancels common factors in its rational projector denominators.
    let expected = vakint_parse!("(1+2𝑖)*(user_space::a+user_space::b)*tensor(user_space::chain(mink(D,nu)),mink(D,nu))*dot(k(1),k(1))/(4-2*ε)*topo(I1L(muvsq,1))").unwrap();
    let complex_rationals = AlgebraicExtension::complex(Q);
    for (mode, actual) in [("projected", &projected), ("whole", &whole)] {
        assert!(
            (actual - &expected)
                .try_to_rational_polynomial::<_, _, u32>(
                    &complex_rationals,
                    &complex_rationals,
                    None
                )
                .expect("the analytic tensor projector is rational over Q(i)")
                .numerator
                .is_zero(),
            "{mode}: actual={actual}; expected={expected}"
        );
    }
    // A tensor square closes its own pair of ports. Three distinct vectors
    // instead expose the invalid three-way Einstein index intended here. The
    // scoped Lorentz contraction that precedes FeynKit's reducer refuses it
    // first and names the index; FeynKit's own refusal is accepted as well.
    let malformed = vakint_parse!("k(1,mu)*p(1,mu)*p(2,mu)*topo(I1L(muvsq,1))").unwrap();
    for project_onto_tensor_integrals in [true, false] {
        vakint.settings.project_onto_tensor_integrals = project_onto_tensor_integrals;
        let result = vakint.tensor_reduce(malformed.as_view());
        assert!(
            matches!(result, Err(vakint::VakintError::FeynKitTensorReduction(
                feynkit_tensor::TensorReductionError::AmbiguousIndex { ref index, integrated: 1, outside: 2 }
            )) if index == &vakint_parse!("mu").unwrap())
                || matches!(&result, Err(vakint::VakintError::InvalidNumerator(message))
                    if message == "Lorentz index mu is contracted more than once"),
            "projection={project_onto_tensor_integrals}: {result:?}"
        );
    }
}
