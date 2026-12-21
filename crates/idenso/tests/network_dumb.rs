use idenso::{
    IndexTooling,
    representations::initialize,
    tensor::{SymbolicNetParse, SymbolicTensor, contract::ContractSettings},
};
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use spenso::{
    network::{
        ExecutionResult, Network, Sequential, SmallestDegree,
        library::{
            panicing::ErroringLibrary,
            symbolic::{ExplicitKey, TensorLibrary},
        },
        parsing::{ParseSettings, ShadowedStructure, StrictTensorFilter},
        store::{NetworkStore, TensorScalarStoreMapping},
    },
    structure::{
        abstract_index::{AIND_SYMBOLS, AbstractIndex},
        representation::{LibraryRep, Lorentz, Minkowski, RepName},
        slot::{DualSlotTo, DummyAind, IsAbstractSlot},
    },
    symbol_set,
    tensors::data::{DataTensor, StorageTensor},
};
use symbolica::printer::RenderExt;
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, parse, symbol,
};

// Generate TestSymbols with all alphabet characters and some multi-character symbols
symbol_set!(TestSymbols, TS;
    mu1 mu2 mu3 mu4 mu5 mu6 mu7 mu8 mu9 mu10 mu11
);

fn contract(input: &Atom, settings: &ContractSettings<'_>) -> Atom {
    SymbolicTensor::infer(input.clone())
        .unwrap()
        .contract(*settings)
        .unwrap()
        .into_expression()
}

fn assert_factorized_contraction(input: &Atom, output: &Atom, settings: &ContractSettings<'_>) {
    // Sum-by-sum boundaries deliberately remain factorized in this mode. A
    // metric/rank-one probe under the same settings still requires contraction
    // progress, so returning every input unchanged cannot satisfy this oracle.
    let probe =
        parse!("spenso::g(spenso::mink(4,mu6),spenso::mink(4,mu7))*k(99,spenso::mink(4,mu6))");
    assert_eq!(
        contract(&probe, settings),
        parse!("k(99,spenso::mink(4,mu7))"),
    );

    // Reuse the component-network boundary, independently of the symbolic
    // Schoonschip rewrite. Close external slots with independent probe vectors
    // and compare exact integer assignments after finite component contraction.
    let mut external = input
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap()
        .graph
        .dangling_indices();
    external.sort();
    let probes = external
        .iter()
        .enumerate()
        .fold(Atom::one(), |product, (index, slot)| {
            product * function!(symbol!("k"), 100 + index, slot.to_atom())
        });
    type ComponentLibrary =
        TensorLibrary<DataTensor<Atom, ExplicitKey<AbstractIndex>>, AbstractIndex>;
    let mut library = ComponentLibrary::new();
    library.update_ids();
    let networks = [input, output].map(|expression| {
        // Bare k(i) in an existing scalar g(k(i),k(j)) has an implicit
        // Minkowski representation. Make it explicit for the component parser,
        // whose existing shorthand materializer then contracts that dot with
        // the same metric as the indexed vectors, preserving surrounding factors.
        let expression = (expression * &probes).replace_map(|view, _, out| {
            if let AtomView::Fun(vector) = view
                && vector.get_symbol() == symbol!("k")
                && vector.get_nargs() == 1
            {
                **out = function!(
                    symbol!("k"),
                    vector.get(0),
                    function!(symbol!("spenso::mink"), 4)
                );
            }
        });
        Network::<
            NetworkStore<DataTensor<Atom, ShadowedStructure<AbstractIndex>>, Atom>,
            ExplicitKey<AbstractIndex>,
            Symbol,
            AbstractIndex,
        >::try_from_view::<ShadowedStructure<AbstractIndex>, ComponentLibrary>(
            expression.as_view(),
            &library,
            &ParseSettings {
                precontract_scalars: false,
                ..ParseSettings::default()
                    .with_strict_tensor_filter(StrictTensorFilter::ContainsReps)
            },
        )
        .unwrap()
    });
    let mut nonzero = false;
    for seed in 1..=3 {
        let assign = |expression: &Atom| {
            expression.replace_map(|view, _, out| {
                if let AtomView::Var(scalar) = view {
                    if scalar.get_symbol() == symbol!("a") {
                        **out = Atom::num(seed + 1);
                    } else if scalar.get_symbol() == symbol!("b") {
                        **out = Atom::num(2 * seed - 1);
                    }
                    return;
                }
                let AtomView::Fun(vector) = view else {
                    return;
                };
                if vector.get_symbol() != symbol!("k") {
                    return;
                }
                let Some(AtomView::Fun(component)) = vector.iter().last() else {
                    return;
                };
                if component.get_symbol() != AIND_SYMBOLS.cind {
                    return;
                }
                let id = i64::try_from(vector.get(0)).unwrap();
                let component = i64::try_from(component.get(0)).unwrap();
                **out = Atom::num(
                    ((id + 1) * (component + 2) * (seed + 3) + id * id + component * component) % 7
                        - 3,
                );
            })
        };
        // Assign exact components on the existing network store before finite
        // contraction, so this oracle never builds a symbolic numerator sum.
        let [before, after] = networks.each_ref().map(|network| {
            let mut numeric = network.map_ref(assign, |tensor| tensor.map_data_ref(assign));
            numeric
                .execute::<
                    Sequential,
                    SmallestDegree,
                    DataTensor<Atom, ExplicitKey<AbstractIndex>>,
                    ComponentLibrary,
                    ErroringLibrary<Symbol>,
                >(&library, &ErroringLibrary::new())
                .unwrap();
            match numeric.result_scalar().unwrap() {
                ExecutionResult::One => Atom::one(),
                ExecutionResult::Zero => Atom::zero(),
                ExecutionResult::Val(value) => value.into_owned(),
            }
        });
        assert!(
            matches!(before.as_view(), AtomView::Num(_)),
            "unassigned tensor components: {before}"
        );
        nonzero |= !before.is_zero();
        assert_eq!(before, after, "component assignment {seed}");
    }
    assert!(nonzero, "the component comparisons must not all vanish");
}

#[test]
fn spenso_bare_symb_vertex_substitution() {
    initialize();
    let _mu1 = TS.mu1;
    let mink = Minkowski {}.new_rep(4);

    symbol!("k";
        tags=["spenso::tensor","spenso::rank1"]);

    let v1 = parse!(
        "vx(1,-k(0,spenso::mink(4)), k(0,spenso::mink(4))-k(1,spenso::mink(4)), k(1,spenso::mink(4)), k(10,spenso::mink(4)), spenso::mink(4,mu1), spenso::mink(4,mu8))"
    );
    let v2 = parse!(
        "vx(2,-k(1,spenso::mink(4)), k(2,spenso::mink(4)), k(1,spenso::mink(4))-k(2,spenso::mink(4)), spenso::mink(4,mu1), spenso::mink(4,mu2), spenso::mink(4,mu9))"
    );
    let v3 = parse!(
        "vx(3,-k(2,spenso::mink(4)), k(3,spenso::mink(4)), k(2,spenso::mink(4))-k(3,spenso::mink(4)), spenso::mink(4,mu2), spenso::mink(4,mu3), spenso::mink(4,mu10))"
    );
    let v4 = parse!(
        "vx(4,-k(3,spenso::mink(4)), k(4,spenso::mink(4)), k(3,spenso::mink(4))-k(4,spenso::mink(4)), spenso::mink(4,mu3), spenso::mink(4,mu4), spenso::mink(4,mu11))"
    );
    let v5 = parse!(
        "vx(5,-k(4,spenso::mink(4)), k(0,spenso::mink(4)), k(4,spenso::mink(4))-k(0,spenso::mink(4)), spenso::mink(4,mu4), k(20,spenso::mink(4)), spenso::mink(4,mu5))"
    );
    let _v6 = parse!(
        "vx(6,-k(4,spenso::mink(4))+k(0,spenso::mink(4)), -k(3,spenso::mink(4))+k(4,spenso::mink(4)), k(3,spenso::mink(4))-k(0,spenso::mink(4)), spenso::mink(4,mu5), spenso::mink(4,mu11), spenso::mink(4,mu6))"
    );
    let _v7 = parse!(
        "vx(7,-k(3,spenso::mink(4))+k(0,spenso::mink(4)), -k(2,spenso::mink(4))+k(3,spenso::mink(4)), k(2,spenso::mink(4))-k(0,spenso::mink(4)), spenso::mink(4,mu6), spenso::mink(4,mu10), spenso::mink(4,mu7))"
    );
    let _v8 = parse!(
        "vx(8,-k(2,spenso::mink(4))+k(0,spenso::mink(4)), -k(1,spenso::mink(4))+k(2,spenso::mink(4)), k(1,spenso::mink(4))-k(0,spenso::mink(4)), spenso::mink(4,mu7), spenso::mink(4,mu9), spenso::mink(4,mu8))"
    );

    let gluon_rule = parse!(
        "(- spenso::g(mu1_,mu3_) * spenso::g(k1_,mu2_)
                + spenso::g(mu1_,mu2_) * spenso::g(k1_,mu3_)
                + spenso::g(mu2_,mu3_) * spenso::g(k2_,mu1_)
                - spenso::g(mu1_,mu2_) * spenso::g(k2_,mu3_)
                - spenso::g(mu2_,mu3_) * spenso::g(k3_,mu1_)
                + spenso::g(mu1_,mu3_) * spenso::g(k3_,mu2_)
                )"
    )
    .to_pattern();

    let mut r = v1 * v2 * v3 * v4 * v5; // * v6 * v7 * v8;

    for i in 0..8 {
        let gluon_rule = gluon_rule.clone();
        r = r
            .replace(parse!(format!(
                "vx({}, k1_, k2_, k3_, mu1_, mu2_, mu3_)",
                i + 1
            )))
            .min_level(0)
            .max_level(Some(0))
            .rhs_cache_size(1000)
            .with_map(move |matches| gluon_rule.replace_wildcards_with_matches(matches));
    }

    let result = r.to_string();
    assert!(!result.contains("vx("), "{result}");
    assert!(result.contains("mink"), "{result}");
    let mut settings = SpensoPrintSettings::compact().nice_symbolica();
    settings.layout.max_line_length = Some(80);
    println!("in:{}", r.render().with(&settings));

    let contraction_settings = ContractSettings::default();
    let out = contract(&r, &contraction_settings);

    println!("out:{}", out.render().with(&settings));

    // The four internal indices remain bound even when a contraction keeps
    // products of tensor sums. Check physical external slots, not whether the
    // bound names disappear from a distributed expression.
    let mut expected = [TS.mu5, TS.mu8, TS.mu9, TS.mu10, TS.mu11]
        .map(|index| mink.slot::<AbstractIndex, _>(index).cast::<LibraryRep>());
    expected.sort();
    for expression in [&r, &out] {
        let net = expression
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings {
                take_first_term_from_sum: false,
                ..Default::default()
            })
            .unwrap();
        let mut external = net.graph.dangling_indices();
        external.sort();
        assert_eq!(external, expected, "{expression}");
    }
    assert_factorized_contraction(&r, &out, &contraction_settings);
}

fn substituted_three_vertex_reproducer() -> (Atom, [(&'static str, Atom); 3]) {
    initialize();
    let mu1 = TS.mu1;
    let _mink = Minkowski {}.new_rep(4);

    symbol!("k";
        tags=["spenso::tensor","spenso::rank1"]);

    let v1 = parse!(
        "vx(1,-k(0,spenso::mink(4)), k(0,spenso::mink(4))-k(1,spenso::mink(4)), k(1,spenso::mink(4)), k(10,spenso::mink(4)), spenso::mink(4,mu1), spenso::mink(4,mu8))"
    );
    let v2 = parse!(
        "vx(2,-k(1,spenso::mink(4)), k(2,spenso::mink(4)), k(1,spenso::mink(4))-k(2,spenso::mink(4)), spenso::mink(4,mu1), spenso::mink(4,mu2), spenso::mink(4,mu9))"
    );
    let v8 = parse!(
        "vx(8,-k(2,spenso::mink(4))+k(0,spenso::mink(4)), -k(1,spenso::mink(4))+k(2,spenso::mink(4)), k(1,spenso::mink(4))-k(0,spenso::mink(4)), spenso::mink(4,mu7), spenso::mink(4,mu9), spenso::mink(4,mu8))"
    );

    let gluon_rule = parse!(
        "(- spenso::g(mu1_,mu3_) * spenso::g(k1_,mu2_)
                + spenso::g(mu1_,mu2_) * spenso::g(k1_,mu3_)
                + spenso::g(mu2_,mu3_) * spenso::g(k2_,mu1_)
                - spenso::g(mu1_,mu2_) * spenso::g(k2_,mu3_)
                - spenso::g(mu2_,mu3_) * spenso::g(k3_,mu1_)
                + spenso::g(mu1_,mu3_) * spenso::g(k3_,mu2_)
                )"
    )
    .to_pattern();

    let mut r = v1 * v2 * v8;

    for i in [1, 2, 8] {
        let gluon_rule = gluon_rule.clone();
        r = r
            .replace(parse!(format!("vx({i}, k1_, k2_, k3_, mu1_, mu2_, mu3_)",)))
            .min_level(0)
            .max_level(Some(0))
            .rhs_cache_size(1000)
            .with_map(move |matches| gluon_rule.replace_wildcards_with_matches(matches));
    }

    (
        r,
        [
            ("mu1", mu1.into()),
            ("mu8", TS.mu8.into()),
            ("mu9", TS.mu9.into()),
        ],
    )
}

fn residual_dummy_names<'a>(out: &Atom, dummies: &'a [(&'a str, Atom)]) -> Vec<&'a str> {
    dummies
        .iter()
        .filter_map(|(name, dummy)| {
            out.replace(dummy.clone())
                .match_iter()
                .next()
                .map(|_| *name)
        })
        .collect()
}

fn print_three_vertex_method(name: &str, out: Atom, dummies: &[(&str, Atom)]) {
    let residuals = residual_dummy_names(&out, dummies);
    println!(
        "{name:<56} ok={:<5} residual={residuals:?} terms={} bytes={}",
        residuals.is_empty(),
        out.nterms(),
        out.as_view().get_byte_size()
    );
}

fn print_two_dummy_method(name: &str, out: Atom, mu1: &Atom, mu9: &Atom) {
    let dummies = [("mu1", mu1.clone()), ("mu9", mu9.clone())];
    print_three_vertex_method(name, out, &dummies);
}

#[test]
fn three_vertex_shared_contraction_preserves_external_ports() {
    initialize();
    let _ = TS.mu1;
    let (r, _) = substituted_three_vertex_reproducer();
    let contraction_settings = ContractSettings::default();
    let out = contract(&r, &contraction_settings);

    // Only mu2 and mu7 are physical external slots. Parsing every sum branch
    // validates the internal contractions without distributing the numerator.
    let mink = Minkowski {}.new_rep(4);
    let mut expected =
        [TS.mu2, TS.mu7].map(|index| mink.slot::<AbstractIndex, _>(index).cast::<LibraryRep>());
    expected.sort();
    for expression in [&r, &out] {
        let net = expression
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings {
                take_first_term_from_sum: false,
                ..Default::default()
            })
            .unwrap();
        let mut external = net.graph.dangling_indices();
        external.sort();
        assert_eq!(external, expected, "{expression}");
    }
    assert_factorized_contraction(&r, &out, &contraction_settings);
}

#[test]
fn compare_two_slot_boundary_shapes() {
    initialize();
    let _mink = Minkowski {}.new_rep(4);

    let (mu1, mu9) = symbol!("mu1", "mu9"; tags=["spenso::index"]);
    symbol!("k"; tags=["spenso::tensor","spenso::rank1"]);

    let mu1: Atom = mu1.into();
    let mu9: Atom = mu9.into();
    let settings = ContractSettings::default();

    let cases = [
        (
            "sum side scalar metric terms times simple target sum",
            parse!(
                "(a * spenso::g(spenso::mink(4,mu1), spenso::mink(4,mu9))
                   + b * spenso::g(spenso::mink(4,mu1), spenso::mink(4,mu9)))
                 * (spenso::g(k(2,spenso::mink(4)), spenso::mink(4,mu1))
                   * spenso::g(k(3,spenso::mink(4)), spenso::mink(4,mu9))
                   + spenso::g(k(4,spenso::mink(4)), spenso::mink(4,mu1))
                   * spenso::g(k(5,spenso::mink(4)), spenso::mink(4,mu9)))"
            ),
        ),
        (
            "metric times simple vector product",
            parse!(
                "spenso::g(spenso::mink(4,mu1), spenso::mink(4,mu9))
                 * spenso::g(k(0,spenso::mink(4)), spenso::mink(4,mu1))
                 * spenso::g(k(1,spenso::mink(4)), spenso::mink(4,mu9))"
            ),
        ),
        (
            "metric times vector product with summed momenta",
            parse!(
                "spenso::g(spenso::mink(4,mu1), spenso::mink(4,mu9))
                 * spenso::g(k(0,spenso::mink(4))-k(1,spenso::mink(4)), spenso::mink(4,mu1))
                 * spenso::g(k(1,spenso::mink(4))-k(0,spenso::mink(4)), spenso::mink(4,mu9))"
            ),
        ),
        (
            "sum side metric term times simple target sum",
            parse!(
                "(spenso::g(spenso::mink(4,mu1), spenso::mink(4,mu9))
                   + spenso::g(k(0,spenso::mink(4)), spenso::mink(4,mu1))
                     * spenso::g(k(1,spenso::mink(4)), spenso::mink(4,mu9)))
                 * (spenso::g(k(2,spenso::mink(4)), spenso::mink(4,mu1))
                   * spenso::g(k(3,spenso::mink(4)), spenso::mink(4,mu9))
                   + spenso::g(k(4,spenso::mink(4)), spenso::mink(4,mu1))
                   * spenso::g(k(5,spenso::mink(4)), spenso::mink(4,mu9)))"
            ),
        ),
        (
            "sum side metric term times summed-momentum target sum",
            parse!(
                "(spenso::g(spenso::mink(4,mu1), spenso::mink(4,mu9))
                   + spenso::g(k(0,spenso::mink(4)), spenso::mink(4,mu1))
                     * spenso::g(k(1,spenso::mink(4)), spenso::mink(4,mu9)))
                 * (spenso::g(k(2,spenso::mink(4))-k(3,spenso::mink(4)), spenso::mink(4,mu1))
                   * spenso::g(k(3,spenso::mink(4))-k(2,spenso::mink(4)), spenso::mink(4,mu9))
                   + spenso::g(k(4,spenso::mink(4))-k(5,spenso::mink(4)), spenso::mink(4,mu1))
                   * spenso::g(k(5,spenso::mink(4))-k(4,spenso::mink(4)), spenso::mink(4,mu9)))"
            ),
        ),
    ];

    for (name, expr) in cases {
        let output = contract(&expr, &settings);
        print_two_dummy_method(name, output.clone(), &mu1, &mu9);
        assert_factorized_contraction(&expr, &output, &settings);
    }
}

#[test]
fn metric_sum_boundary_contracts_without_expanding_inputs() {
    initialize();
    let _mink = Minkowski {}.new_rep(4);

    let (mu1, mu9) = symbol!("mu1", "mu9"; tags=["spenso::index"]);
    symbol!("k"; tags=["spenso::tensor","spenso::rank1"]);

    let mu1: Atom = mu1.into();
    let mu9: Atom = mu9.into();
    let dummies = [("mu1", mu1.clone()), ("mu9", mu9.clone())];
    let settings = ContractSettings::default();

    let target_after_metric_identification = parse!(
        "spenso::g(k(2,spenso::mink(4)), spenso::mink(4,mu9))
         * spenso::g(k(3,spenso::mink(4)), spenso::mink(4,mu9))
         + spenso::g(k(4,spenso::mink(4)), spenso::mink(4,mu9))
         * spenso::g(k(5,spenso::mink(4)), spenso::mink(4,mu9))"
    );
    assert_eq!(
        residual_dummy_names(&target_after_metric_identification, &dummies),
        ["mu9"]
    );
    assert!(
        residual_dummy_names(
            &contract(&target_after_metric_identification, &settings),
            &dummies
        )
        .is_empty()
    );

    let boundary_expression = parse!(
        "(a * spenso::g(spenso::mink(4,mu1), spenso::mink(4,mu9))
           + b * spenso::g(spenso::mink(4,mu1), spenso::mink(4,mu9)))
         * (spenso::g(k(2,spenso::mink(4)), spenso::mink(4,mu1))
           * spenso::g(k(3,spenso::mink(4)), spenso::mink(4,mu9))
           + spenso::g(k(4,spenso::mink(4)), spenso::mink(4,mu1))
           * spenso::g(k(5,spenso::mink(4)), spenso::mink(4,mu9)))"
    );
    assert!(residual_dummy_names(&contract(&boundary_expression, &settings), &dummies).is_empty());
    assert_factorized_contraction(
        &boundary_expression,
        &contract(&boundary_expression, &settings),
        &settings,
    );
}

#[test]
fn non_linear_metric_simplifies_summed_momentum_boundary_without_expansion() {
    initialize();
    let _mink = Minkowski {}.new_rep(4);

    let (mu1, mu9) = symbol!("mu1", "mu9"; tags=["spenso::index"]);
    symbol!("k"; tags=["spenso::tensor","spenso::rank1"]);

    let mu1: Atom = mu1.into();
    let mu9: Atom = mu9.into();
    let dummies = [("mu1", mu1.clone()), ("mu9", mu9.clone())];
    let settings = ContractSettings::default();

    let metric_identified_target = parse!(
        "spenso::g(k(2,spenso::mink(4))-k(3,spenso::mink(4)), spenso::mink(4,mu9))
         * spenso::g(k(3,spenso::mink(4))-k(2,spenso::mink(4)), spenso::mink(4,mu9))
         + spenso::g(k(4,spenso::mink(4))-k(5,spenso::mink(4)), spenso::mink(4,mu9))
         * spenso::g(k(5,spenso::mink(4))-k(4,spenso::mink(4)), spenso::mink(4,mu9))"
    );

    let simplified = contract(&metric_identified_target, &settings);

    let res = residual_dummy_names(&simplified, &dummies);
    assert!(
        res.is_empty(),
        "residual dummy names: {}, for {}",
        res.join(","),
        simplified
    );

    let boundary_expression = parse!(
        "(spenso::g(spenso::mink(4,mu1), spenso::mink(4,mu9))
           + spenso::g(k(0,spenso::mink(4)), spenso::mink(4,mu1))
             * spenso::g(k(1,spenso::mink(4)), spenso::mink(4,mu9)))
         * (spenso::g(k(2,spenso::mink(4))-k(3,spenso::mink(4)), spenso::mink(4,mu1))
           * spenso::g(k(3,spenso::mink(4))-k(2,spenso::mink(4)), spenso::mink(4,mu9))
           + spenso::g(k(4,spenso::mink(4))-k(5,spenso::mink(4)), spenso::mink(4,mu1))
           * spenso::g(k(5,spenso::mink(4))-k(4,spenso::mink(4)), spenso::mink(4,mu9)))"
    );

    assert!(residual_dummy_names(&contract(&boundary_expression, &settings), &dummies).is_empty());
    assert_factorized_contraction(
        &boundary_expression,
        &contract(&boundary_expression, &settings),
        &settings,
    );
}

#[test]
fn metric_vector_product_preserves_its_free_metric_slot() {
    initialize();
    let _mu1 = TS.mu1;
    let _mink = Minkowski {}.new_rep(4);

    symbol!("k"; tags=["spenso::tensor","spenso::rank1"]);

    let mu9: Atom = TS.mu9.into();
    let dummies = [("mu9", mu9.clone())];
    let settings = ContractSettings::default();
    let expr = parse!(
        "spenso::g(spenso::mink(4,mu7), spenso::mink(4,mu9))
         * spenso::g(k(0,spenso::mink(4))-k(1,spenso::mink(4)), spenso::mink(4,mu9))"
    );

    let output = contract(&expr, &settings);
    assert!(residual_dummy_names(&output, &dummies).is_empty());
    let network = output
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(
        network.graph.dangling_indices(),
        vec![
            Minkowski {}
                .new_rep(4)
                .slot::<AbstractIndex, _>(TS.mu7)
                .cast::<LibraryRep>()
        ]
    );
}

#[test]
fn three_vertex_contraction_preserves_components() {
    let (input, dummies) = substituted_three_vertex_reproducer();
    let settings = ContractSettings::default();
    let output = contract(&input, &settings);
    print_three_vertex_method("shared contraction", output.clone(), &dummies);
    assert_factorized_contraction(&input, &output, &settings);
}

#[test]
fn canonicalization_keeps_explicit_dummies_distinct_from_compact_dot_indices() {
    initialize();
    let mink = Minkowski {}.new_rep(4);
    let vector = spenso::tensor_symbol!("capture_probe");
    let spectator = parse!("(capture_a+capture_b)*(capture_c+capture_d)");
    for dots in 1..=2 {
        let compact = (0..dots).fold(Atom::one(), |product, index| {
            product
                * function!(
                    spenso::network::tags::SPENSO_TAG.dot,
                    function!(vector, 3 + 2 * index, mink.to_symbolic([])),
                    function!(vector, 4 + 2 * index, mink.to_symbolic([]))
                )
        });
        // The control differs only by the explicit dummy's name. Both forms
        // contain three or fewer independent closed Lorentz contractions.
        let mut expected = None;
        for reserved in [17, 1_000_000, 1_000_001] {
            let slot = mink.slot::<AbstractIndex, _>(AbstractIndex::new_dummy_at(reserved));
            let input = &spectator
                * &compact
                * function!(vector, 1, slot.to_atom())
                * function!(vector, 2, slot.to_atom());
            let actual = input.canonize(AbstractIndex::Dummy).unwrap();
            if let Some(expected) = &expected {
                assert_eq!(
                    &actual, expected,
                    "reserved dummy {reserved}, {dots} compact dots"
                );
            } else {
                expected = Some(actual.clone());
            }
            for factor in [parse!("capture_a+capture_b"), parse!("capture_c+capture_d")] {
                assert!(
                    actual
                        .pattern_match(&factor.to_pattern(), None, None)
                        .next()
                        .is_some()
                );
            }
        }
    }
}

#[test]
fn canonicalization_preserves_dual_occurrences_in_a_closed_metric_cycle() {
    initialize();
    let spectator = parse!("(dual_cycle_a+dual_cycle_b)^17");
    let mut reference = None;
    for (left, right) in [("i", "j"), ("renamed_right", "renamed_left")] {
        let cycle = parse!(format!(
            "spenso::g(spenso::cof(3,{left}),spenso::dind(spenso::cof(3,{right})))*spenso::g(spenso::cof(3,{right}),spenso::dind(spenso::cof(3,{left})))"
        ));
        let canonical = (&spectator * cycle).canonize(AbstractIndex::Dummy).unwrap();
        let tensor = SymbolicTensor::infer(canonical.clone()).unwrap();
        assert!(tensor.is_scalar());
        assert!(canonical.contains(&spectator));
        assert_eq!(
            tensor
                .contract(Default::default())
                .unwrap()
                .into_expression(),
            &spectator * 3
        );
        assert_eq!(canonical.canonize(AbstractIndex::Dummy).unwrap(), canonical);
        if let Some(reference) = &reference {
            assert_eq!(&canonical, reference);
        } else {
            reference = Some(canonical);
        }
    }
}

#[test]
fn canonicalization_keeps_external_dummy_names_distinct_from_canonical_dummies() {
    initialize();
    let mink = Minkowski {}.new_rep(4);
    for reserved in [0, 1] {
        let external = mink
            .slot::<AbstractIndex, _>(AbstractIndex::new_dummy_at(reserved))
            .to_atom();
        let expression = |dummy| {
            let slot = mink
                .slot::<AbstractIndex, _>(AbstractIndex::new_dummy_at(dummy))
                .to_atom();
            (function!(symbol!("capture_open_a"), slot.clone())
                + function!(symbol!("capture_open_b"), slot.clone()))
                * (function!(symbol!("capture_open_c"), slot.clone(), external.clone())
                    + function!(symbol!("capture_open_d"), slot, external.clone()))
        };
        let canonical = expression(17).canonize(AbstractIndex::Dummy).unwrap();
        assert_eq!(
            canonical,
            expression(18).canonize(AbstractIndex::Dummy).unwrap()
        );
        assert_eq!(canonical, canonical.canonize(AbstractIndex::Dummy).unwrap());
        assert_eq!(
            canonical.list_dangling::<AbstractIndex>().unwrap(),
            vec![external]
        );
        assert!(matches!(canonical.as_view(), AtomView::Mul(product)
            if product.iter().filter(|factor| matches!(factor, AtomView::Add(_))).count() == 2));
    }
}

#[test]
fn canonicalization_keeps_dual_external_slots_distinct_from_canonical_dummies() {
    initialize();
    let rep = Lorentz {}.new_rep(4);
    let external = rep
        .slot::<AbstractIndex, _>(AbstractIndex::Dummy(0))
        .dual()
        .to_atom();
    let spectator = parse!("(capture_a+capture_b)*(capture_c+capture_d)");
    let expression = |dummy| {
        let slot = rep.slot::<AbstractIndex, _>(AbstractIndex::Dummy(dummy));
        &spectator
            * function!(symbol!("capture_dual_t"), slot.to_atom(), external.clone())
            * function!(symbol!("capture_dual_u"), slot.dual().to_atom())
    };
    let canonical = expression(17).canonize(AbstractIndex::Dummy).unwrap();
    assert_eq!(
        canonical,
        expression(18).canonize(AbstractIndex::Dummy).unwrap()
    );
    assert_eq!(canonical, canonical.canonize(AbstractIndex::Dummy).unwrap());
    assert_eq!(
        canonical.list_dangling::<AbstractIndex>().unwrap(),
        vec![external]
    );
    assert!(
        canonical
            .pattern_match(&spectator.to_pattern(), None, None)
            .next()
            .is_some()
    );
}

#[test]
fn canonicalization_ignores_indices_from_canceled_representation_groups() {
    initialize();
    let expressions = [17, 18].map(|dummy| {
        let index = AbstractIndex::Dummy(dummy);
        let mink = Minkowski {}.new_rep(4).slot::<AbstractIndex, _>(index);
        let lorentz = Lorentz {}.new_rep(4).slot::<AbstractIndex, _>(index);
        [
            (mink.to_atom(), mink.to_atom()),
            (lorentz.to_atom(), lorentz.dual().to_atom()),
        ]
        .map(|(slot, dual)| {
            function!(symbol!("capture_cancel_a"), slot)
                * function!(symbol!("capture_cancel_b"), dual)
        })
    });
    // Exercise both representation orderings: canceled terms must not consume
    // a canonical dummy number ahead of the surviving contraction.
    for canceled in 0..2 {
        let survivor = &expressions[0][1 - canceled];
        let input = &expressions[0][canceled] - &expressions[1][canceled] + survivor;
        let canonical = input.canonize(AbstractIndex::Dummy).unwrap();
        assert_eq!(canonical, survivor.canonize(AbstractIndex::Dummy).unwrap());
        assert_eq!(canonical, canonical.canonize(AbstractIndex::Dummy).unwrap());
        assert!(
            canonical
                .list_dangling::<AbstractIndex>()
                .unwrap()
                .is_empty()
        );
    }
}

#[test]
fn tensor_canonicalization_closes_contractions_inside_nested_sums() {
    initialize();
    let input = parse!(
        "nested_spectator*((nested_a(nested_mu)+nested_b(nested_mu))
            *(nested_c(nested_mu)+nested_d(nested_mu))
          +(nested_e(nested_mu)+nested_f(nested_mu))
            *(nested_g(nested_mu)+nested_h(nested_mu)))"
    );
    // Each alternative closes the same index inside two vector sums. Keep
    // both products of sums intact while validating the canonicalizer's scope.
    let canonical = input.canonize_tensors([(parse!("nested_mu"), 0)]).unwrap();
    assert!(canonical.external_indices.is_empty());
    assert_eq!(canonical.canonical_form, input);
}

mod colour_wildcards {
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};

    use idenso::color::ColorSimplifySettings;
    use idenso::color_f;
    use idenso::representations::{ColorAdjoint, ColorFundamental, ColorSextet, initialize};
    use idenso::tensor::{AlgebraContraction, AlgebraSettings, ReductionStatus, SymbolicTensor};
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::structure::partial::PartialStructure;
    use spenso::structure::representation::RepName;
    use spenso::{dind, g, mink, tensor_symbol, vector_symbol};
    use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
    use symbolica::{function, symbol};

    fn adjoint(label: Symbol) -> Atom {
        ColorAdjoint {}.new_rep(8).to_symbolic([Atom::var(label)])
    }

    fn settings(contract: AlgebraContraction) -> AlgebraSettings {
        AlgebraSettings {
            color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
            contract,
            ..Default::default()
        }
    }

    fn assert_capped(source: &SymbolicTensor<PartialStructure>, options: &AlgebraSettings) {
        let capped = source
            .simplify_algebra(&AlgebraSettings {
                max_passes: Some(0),
                ..options.clone()
            })
            .unwrap();
        assert_eq!(&capped, source);
        assert_eq!(capped.reduction_status(), ReductionStatus::Capped);
    }

    #[test]
    fn compact_wildcard_colour_metric_substitutes_vector_in_one_pass() {
        initialize();
        let rep = ColorAdjoint {}.new_rep(8);
        let a = adjoint(symbol!("test_compact_colour_metric::a_"));
        let plain = adjoint(symbol!("test_compact_colour_metric::plain"));
        let v = vector_symbol!("test_compact_colour_metric::v");
        let compact = function!(v, rep.to_symbolic([]));
        assert_eq!(g!(&plain, &compact), function!(v, &plain));

        let options = settings(AlgebraContraction::None);
        for coefficient in [Atom::one(), Atom::num(3)] {
            let vector = &coefficient * &compact;
            let expression = g!(&a, &vector);
            assert_eq!(expression, g!(&vector, &a));
            let source = SymbolicTensor::infer(expression).unwrap();
            assert_capped(&source, &options);
            let result = source
                .simplify_algebra(&AlgebraSettings {
                    max_passes: Some(1),
                    ..options.clone()
                })
                .unwrap();
            assert_eq!(result.expression(), &(&coefficient * function!(v, &a)));
            assert_eq!(result.structure(), source.structure());
            assert_eq!(result.reduction_status(), ReductionStatus::Complete);
        }
    }

    #[test]
    fn compact_wildcard_colour_metric_runs_callback_only_on_substitution() {
        initialize();
        let rep = ColorAdjoint {}.new_rep(8);
        let a = adjoint(symbol!("test_compact_colour_callback::a_"));
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let explicit = a.clone();
        let v = vector_symbol!(
            "test_compact_colour_callback::v",
            norm = move |node, _| {
                if let AtomView::Fun(function) = node
                    && function.get(0) == explicit.as_view()
                {
                    observed.fetch_add(1, Ordering::Relaxed);
                }
            }
        );
        let expected = function!(v, &a);
        let source = SymbolicTensor::infer(g!(&a, function!(v, rep.to_symbolic([])))).unwrap();
        calls.store(0, Ordering::Relaxed);
        let options = settings(AlgebraContraction::None);
        assert_capped(&source, &options);
        assert_eq!(calls.load(Ordering::Relaxed), 0);
        let result = source.simplify_algebra(&options).unwrap();
        assert_eq!(result.expression(), &expected);
        assert_eq!(result.structure(), source.structure());
        assert_eq!(calls.load(Ordering::Relaxed), 1);
    }

    #[test]
    fn closed_wildcard_colour_metric_is_an_exact_zero() {
        initialize();
        let slot = adjoint(symbol!("test_colour_metric::u_"));
        let metric = g!(&slot, &slot);
        let trace_minus_dimension = &metric - 8;
        assert!(!trace_minus_dimension.is_zero());
        let options = settings(AlgebraContraction::None);
        for spectator in [Atom::one(), g!(mink!(4, 17), mink!(4, 18))] {
            let source = SymbolicTensor::infer(&trace_minus_dimension * spectator).unwrap();
            let capped = source
                .simplify_algebra(&AlgebraSettings {
                    max_passes: Some(0),
                    ..options.clone()
                })
                .unwrap();
            let result = capped
                .simplify_algebra(&AlgebraSettings {
                    max_passes: Some(1),
                    ..options.clone()
                })
                .unwrap();
            assert!(
                result.expression().is_zero(),
                "retained numerator: {}",
                result.expression()
            );
            assert_eq!(capped, source);
            assert_eq!(capped.reduction_status(), ReductionStatus::Capped);
            assert_eq!(result.reduction_status(), ReductionStatus::Complete);
            assert_eq!(result.structure(), source.structure());
            // The zero keeps its nominal ports; the closed pair is gone.
            let contracted = AbstractIndex::Symbol(symbol!("test_colour_metric::u_").into());
            assert_eq!(
                result.explicit_indices().unwrap().collect::<Vec<_>>(),
                source
                    .explicit_indices()
                    .unwrap()
                    .filter(|&index| index != contracted)
                    .collect::<Vec<_>>(),
            );
        }
    }

    #[test]
    fn closed_wildcard_colour_metrics_respect_variance_and_policy() {
        initialize();
        let label = Atom::var(symbol!("test_colour_metric::index_"));
        let fundamental = ColorFundamental {}.new_rep(3).to_symbolic([label.clone()]);
        let sextet = ColorSextet {}.new_rep(6).to_symbolic([label.clone()]);
        let lorentz_slot = mink!(4, label);
        let spectator = g!(&lorentz_slot, &lorentz_slot);
        let options = settings(AlgebraContraction::None);
        for (slot, dimension) in [(fundamental, 3), (sextet, 6)] {
            let metric = g!(&slot, dind!(&slot));
            let source = SymbolicTensor::infer((&metric - (dimension - 1)) * &spectator).unwrap();
            let disabled = source
                .simplify_algebra(&AlgebraSettings {
                    color: None,
                    ..options.clone()
                })
                .unwrap();
            assert_eq!(disabled, source);
            assert_eq!(disabled.reduction_status(), ReductionStatus::Complete);
            let result = disabled
                .simplify_algebra(&AlgebraSettings {
                    max_passes: Some(1),
                    ..options.clone()
                })
                .unwrap();
            assert_eq!(result.expression(), &spectator);
            assert_eq!(result.reduction_status(), ReductionStatus::Complete);
        }
        let open = g!(
            adjoint(symbol!("test_colour_metric::left_")),
            adjoint(symbol!("test_colour_metric::right_"))
        );
        for expression in [open, spectator] {
            let source = SymbolicTensor::infer(expression).unwrap();
            let result = source
                .simplify_algebra(&AlgebraSettings {
                    max_passes: Some(0),
                    ..options.clone()
                })
                .unwrap();
            assert_eq!(result, source);
            assert_eq!(result.reduction_status(), ReductionStatus::Complete);
        }
    }

    #[test]
    fn colour_wildcard_contraction_keeps_live_indices() {
        initialize();
        let wildcard = symbol!("test_colour_history::c_");
        // The former temporary name remains a legitimate user index.
        let hidden = symbol!(&format!("idenso::wildcard_label_{}_0", wildcard.get_id()));
        let [a, b, c, d, h] = [
            symbol!("test_colour_history::a_"),
            symbol!("test_colour_history::b"),
            wildcard,
            symbol!("test_colour_history::d"),
            hidden,
        ]
        .map(adjoint);
        let lorentz = g!(mink!(4, 17), mink!(4, 18));
        let source = SymbolicTensor::infer(
            color_f!(&a, &b, &c) * color_f!(&h, &b, &d) * g!(&a, &h) * &lorentz,
        )
        .unwrap();
        let specialized = source
            .with_checked_expression(color_f!(&a, &b, &c) * color_f!(&a, &b, &d) * &lorentz)
            .unwrap();
        assert!(!specialized.expression().contains_symbol(hidden));
        // The checked rewrite observes its payload, so the contraction it
        // removed no longer reserves the former temporary name.
        assert!(
            !specialized
                .explicit_indices()
                .unwrap()
                .any(|index| index == AbstractIndex::Symbol(hidden.into()))
        );
        let expected = Atom::num(3) * g!(&c, &d) * lorentz;
        for contract in [
            AlgebraContraction::None,
            AlgebraContraction::Selected(vec![ColorAdjoint {}.into()]),
            AlgebraContraction::Fully,
        ] {
            let options = settings(contract);
            assert_capped(&specialized, &options);
            let result = specialized
                .simplify_algebra(&AlgebraSettings {
                    max_passes: Some(1),
                    ..options.clone()
                })
                .unwrap();
            assert_eq!(result.expression(), &expected);
            assert_eq!(result.structure(), specialized.structure());
            assert_eq!(result.reduction_status(), ReductionStatus::Complete);
            // Only the live indices of the reduced payload remain.
            assert_eq!(
                result.explicit_indices().unwrap().collect::<Vec<_>>(),
                SymbolicTensor::infer(expected.clone())
                    .unwrap()
                    .explicit_indices()
                    .unwrap()
                    .collect::<Vec<_>>(),
            );
        }
    }

    #[test]
    fn colour_round_preserves_callback_arguments_with_unrelated_and_shared_wildcards() {
        initialize();
        let shared = symbol!("test_colour_callback::shared_");
        let unrelated = symbol!("test_colour_callback::unrelated_");
        let kept = mink!(4, Atom::var(shared));
        let callback = tensor_symbol!(
            "test_colour_callback::vector",
            norm = move |node, output| {
                if let AtomView::Fun(function) = node
                    && function.iter().any(|argument| argument != kept.as_view())
                {
                    **output = Atom::Zero;
                }
            }
        );
        let spectator = function!(callback, mink!(4, Atom::var(shared)));
        let plain = symbol!("test_colour_callback::plain");
        for label in [plain, unrelated, shared] {
            let [a, b, c, d] = [
                symbol!("test_colour_callback::a"),
                symbol!("test_colour_callback::b"),
                label,
                symbol!("test_colour_callback::d"),
            ]
            .map(adjoint);
            let source =
                SymbolicTensor::infer(color_f!(&a, &b, &c) * color_f!(&a, &b, &d) * &spectator)
                    .unwrap();
            let expected = Atom::num(3) * g!(&c, &d) * &spectator;
            for contract in [
                AlgebraContraction::None,
                AlgebraContraction::Selected(vec![ColorAdjoint {}.into()]),
                AlgebraContraction::Fully,
            ] {
                let options = settings(contract);
                assert_capped(&source, &options);
                let result = source.simplify_algebra(&options).unwrap();
                assert_eq!(result.expression(), &expected);
                assert_eq!(result.structure(), source.structure());
                assert_eq!(result.reduction_status(), ReductionStatus::Complete);
            }
        }
    }

    #[test]
    fn colour_round_leaves_unrelated_antisymmetric_wildcard_spectator_literal() {
        initialize();
        let [a, b, c, d] = [
            symbol!("test_lorentz_wildcard::a"),
            symbol!("test_lorentz_wildcard::b"),
            symbol!("test_lorentz_wildcard::c"),
            symbol!("test_lorentz_wildcard::d"),
        ]
        .map(adjoint);
        let x = mink!(4, Atom::var(symbol!("test_lorentz_wildcard::x_")));
        let antisymmetric = tensor_symbol!("test_lorentz_wildcard::alt"; Antisymmetric);
        let spectator = function!(antisymmetric, &x, &x);
        assert!(!spectator.is_zero());
        let source =
            SymbolicTensor::infer(color_f!(&a, &b, &c) * color_f!(&a, &b, &d) * &spectator)
                .unwrap();
        let options = settings(AlgebraContraction::None);
        assert_capped(&source, &options);
        let result = source.simplify_algebra(&options).unwrap();
        assert_eq!(
            result.expression(),
            &(Atom::num(3) * g!(&c, &d) * &spectator)
        );
        assert_eq!(result.structure(), source.structure());
        assert_eq!(result.reduction_status(), ReductionStatus::Complete);

        let no_work = SymbolicTensor::infer(spectator).unwrap();
        let result = no_work
            .simplify_algebra(&AlgebraSettings {
                max_passes: Some(0),
                ..options
            })
            .unwrap();
        assert_eq!(result, no_work);
        assert_eq!(result.reduction_status(), ReductionStatus::Complete);
    }
}
