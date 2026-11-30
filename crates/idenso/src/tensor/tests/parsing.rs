use std::collections::BTreeMap;

use linnet::half_edge::involution::{Flow, HedgePair, Orientation};
use spenso::network::graph::NetworkEdge;
use spenso::network::parsing::{
    ParseSettings, SchoonschipExpansionMode, ShadowedStructure, ShorthandParsing, StructureFromAtom,
};
use spenso::network::{
    ContractScalars, ExecutionResult, Network, NetworkState, Sequential, SequentialExtract,
    SingleSmallestDegree, SmallestDegree, Steps, tags::SPENSO_TAG,
};
use spenso::structure::{OrderedStructure, representation::LibraryRep};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    printer::PrintOptions,
};

use symbolica::symbol;

use spenso::network::library::DummyLibrary;
use spenso::network::library::panicing::ErroringLibrary;
use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
use symbolica_utils::AtomPrintExt;

// use log::trace;

use crate::test_support::test_initialize;

use core::panic;

use spenso::{
    chain, chain_factor, mink,
    structure::{
        HasName, ToSymbolic,
        representation::{Euclidean, Lorentz, Minkowski, RepName},
        slot::IsAbstractSlot,
    },
    tensor_symbol, vector,
};

use crate::tensor::{SymbolicNet, SymbolicNetExt, SymbolicNetParse, SymbolicTensor};
use insta::assert_snapshot;
use symbolica::{parse, parse_lit};

fn symbolic_net_result_atom(net: &SymbolicNet<AbstractIndex>) -> Atom {
    let lib = DummyLibrary::<SymbolicTensor<OrderedStructure<LibraryRep, AbstractIndex>>>::new();
    match net.result_tensor(&lib).unwrap() {
        ExecutionResult::One => Atom::num(1),
        ExecutionResult::Zero => Atom::Zero,
        ExecutionResult::Val(tensor) => tensor.expression.clone(),
    }
}

fn symbolic_net_result_string(net: &SymbolicNet<AbstractIndex>) -> String {
    symbolic_net_result_atom(net).to_bare_ordered_string()
}

fn schoonschip_only_settings() -> ParseSettings {
    ParseSettings {
        shorthand_parsing: ShorthandParsing::expand_schoonschip_only(),
        ..Default::default()
    }
}

fn no_schoonschip_inside_chain_settings() -> ParseSettings {
    ParseSettings {
        shorthand_parsing: ShorthandParsing::Expand {
            schoonschip: SchoonschipExpansionMode::full().outside_chains(),
            trace: true,
            chain: true,
        },
        ..Default::default()
    }
}

#[test]
fn schoonschip_only_symbolic_chain_without_compact_vector_stays_opaque() {
    let expr = chain!(
        mink!(4, i),
        mink!(4, j),
        chain_factor!(schoonschip_only_factor)
    );

    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&schoonschip_only_settings())
        .unwrap();

    assert_eq!(net.state, NetworkState::SelfDualTensor);
    assert_eq!(net.graph.n_nodes(), 1);
    assert_eq!(net.graph.dangling_indices().len(), 2);
    assert_eq!(net.store.tensors.len(), 1);
    assert_eq!(net.store.tensors[0].name(), Some(SPENSO_TAG.chain));
}

#[test]
fn symbolic_chain_can_keep_compact_vector_argument_opaque() {
    let factor_name = tensor_symbol!(parse_factor_f);
    let expr = chain!(
        mink!(4, i),
        mink!(4, j),
        chain_factor!(parse_factor_f, in, out, (vector!(compact_p, mink!(4))))
    );

    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&no_schoonschip_inside_chain_settings())
        .unwrap();

    assert_eq!(net.state, NetworkState::SelfDualTensor);
    assert_eq!(net.graph.dangling_indices().len(), 2);
    assert_eq!(net.store.tensors.len(), 1);
    assert_eq!(net.store.tensors[0].name(), Some(factor_name));
}

#[test]
fn parse_scalar() {
    let expr = parse!("1");

    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn batched_sequential_matches_legacy_extract_result() {
    test_initialize();
    let expr = parse!(
        "c*a*b(spenso::mink(4,1))*d(spenso::mink(4,2))*d(spenso::mink(4,1))*d(spenso::mink(4,2))"
    );
    let mut batched = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    let mut legacy = batched.clone();
    let lib = DummyLibrary::<_>::new();
    let fnlib = ErroringLibrary::<Symbol>::new();

    batched
        .execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
        .unwrap();
    legacy
        .execute::<SequentialExtract, SmallestDegree, _, _, _>(&lib, &fnlib)
        .unwrap();

    let batched_string = symbolic_net_result_string(&batched);
    let legacy_string = symbolic_net_result_string(&legacy);

    assert_eq!(batched_string, legacy_string);
}

#[test]
fn parallel_ready_batches_match_sequential_result() {
    test_initialize();
    let expr = parse!(
        "a(spenso::mink(4,1))*b(spenso::mink(4,1)) + c(spenso::mink(4,2))*d(spenso::mink(4,2))"
    );
    let mut sequential = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    let mut parallel = sequential.clone();
    let lib = DummyLibrary::<_>::new();
    let fnlib = ErroringLibrary::<Symbol>::new();

    sequential
        .execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
        .unwrap();
    parallel
        .execute_parallel::<SmallestDegree, _, _, _>(&lib, &fnlib)
        .unwrap();

    assert_eq!(
        symbolic_net_result_string(&parallel),
        symbolic_net_result_string(&sequential)
    );
}

#[test]
fn parse_pow() {
    test_initialize();
    let _sqrt = symbol!("sqrt_scalar", tag = SPENSO_TAG.broadcast);
    let expr = parse!("ee^3*sqrt_scalar((m+d(spenso::mink(4,1))^2)^(-5))");

    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    println!("{}", net.snapshot_dot());
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn parse_ratio() {
    test_initialize();
    // Symbolica orders the factors of a product by symbol registration, and the
    // rendered node order follows the factors. Names used by this test alone,
    // registered here, keep that order independent of the tests that ran before.
    let _ = spenso::vector_symbol!(parse_ratio_p);
    let _ = symbol!("parse_ratio_f");
    let expr = parse_lit!(
        (parse_ratio_p(1, spenso::mink(4, 1)) * parse_ratio_p(2, spenso::mink(4, 1)))
            / parse_ratio_f(mul(
                parse_ratio_p(3, spenso::mink(4, 1)) * parse_ratio_p(4, spenso::mink(4, 1))
            ))
    );
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    assert_snapshot!(net.snapshot_dot(),@r#"
    digraph {
      node	 [shape=circle,height=0.1,label=""];
      overlap = "scale";
      layout = "neato";

      0	 [label = "∏"];
      1	 [label = "S:(parse_ratio_f(mul(parse_ratio_p(3,mink(4,1))*parse_ratio_p(4,mink(4,1)))))^(-1)"];
      2	 [label = "T:parse_ratio_p(2,mink(4,1))"];
      3	 [label = "T:parse_ratio_p(1,mink(4,1))"];
      ext0	 [style=invis];
      0:0:s	-> ext0	 [id=0 color="red"];
      1:4:s	-> 0:3:s	 [id=1  color="red:blue;0.5"];
      2:5:s	-> 0:2:s	 [id=2  color="red:blue;0.5"];
      2:6:s	-> 3:8:s	 [id=3 dir=none  color="red:blue;0.5" label="mink4|1"];
      3:7:s	-> 0:1:s	 [id=4  color="red:blue;0.5"];
    }
    "#);

    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn parse_div() {
    test_initialize();
    let _ = symbol!("parse_div_b"; tags = ["spenso::tensor", "spenso::rank1"]);
    let _ = symbol!("parse_div_d"; tags = ["spenso::tensor", "spenso::rank1"]);
    let expr = parse_lit!(
        c * a
            / spenso::bracket(parse_div_d(spenso::mink(4, 1)) * parse_div_b(spenso::mink(4, 1)))(
                spenso::bracket(parse_div_d(spenso::mink(4, 1)) * parse_div_b(spenso::mink(4, 1)))
                    ^ -3
            )(
                spenso::bracket(parse_div_d(spenso::mink(4, 1)) * parse_div_b(spenso::mink(4, 1)))
                    ^ -2
            )
    );
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_snapshot!(net.simple_execute::<()>().unwrap().to_bare_ordered_string(), @"(bracket(parse_div_b(mink(4,1))*parse_div_d(mink(4,1))))^(-6)*a*c");

    let expr = parse_lit!(st(Q(1, mink(4, 1)) * Q(2, mink(4, 1))) ^ -1);
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    println!("{}", net.snapshot_dot());
    assert_snapshot!(net.simple_execute::<()>().unwrap().to_bare_ordered_string(), @"(st(Q(1,mink(4,1))*Q(2,mink(4,1))))^(-1)");
}

#[test]
fn inverse_bracket_preserves_the_contracted_denominator() {
    test_initialize();
    let denominator = spenso::bracket!(
        vector!(inverse_bracket_p, mink!(4, 1)) * vector!(inverse_bracket_q, mink!(4, 1))
    );
    for exponent in [-1, -2, -3] {
        let expression = Atom::num(2) * denominator.clone().pow(exponent);
        let expanded = expression
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap()
            .simple_execute::<()>()
            .unwrap();
        assert_eq!(expanded, expression);
    }
}

#[test]
fn inverse_bracket_preserves_a_sum_that_collapses_to_a_product() {
    test_initialize();
    let product = vector!(inverse_sum_p, mink!(4, 1)) * vector!(inverse_sum_q, mink!(4, 1));
    let expression = spenso::bracket!(spenso::bracket!(product.clone()) + product.clone()).pow(-1);
    let expected = spenso::bracket!(Atom::num(2) * product).pow(-1);
    let result = expression
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap()
        .simple_execute::<()>()
        .unwrap();

    assert_eq!(result, expected);
}

#[test]
fn parse_scalar_tensor() {
    test_initialize();
    let expr = parse!(
        "(
            (
                  -1*gammalooprs::mUV^2+gammalooprs::Q(6,spenso::mink(4,gammalooprs::uv_mink_1337))
                    *gammalooprs::Q(7,spenso::mink(4,gammalooprs::uv_mink_1337))
                 )
            )*2"
    );
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    println!("{}", net.dot_pretty());
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn parse_val() {
    test_initialize();
    let expr = parse_lit!(
        ((Q(5, cind(0)))
            ^ 2 + (Q(5, cind(1)))
            ^ 2 * -1 + (Q(5, cind(2)))
            ^ 2 * -1 + (Q(5, cind(3)))
            ^ 2 * -1)
            ^ (-1)
                * ((Q(6, cind(0)))
                    ^ 2 + (Q(6, cind(1)))
                    ^ 2 * -1 + (Q(6, cind(2)))
                    ^ 2 * -1 + (Q(6, cind(3)))
                    ^ 2 * -1)
            ^ (-1) * 1𝑖 / 3
            ^ 3 * Q(5, mink(4, edge_5_1))
                * Q(6, mink(4, edge_6_1))
                * u(1, bis(4, hedge_1))
                * vbar(2, bis(4, hedge_2))
                * ebar(0, mink(4, hedge_0))
                * ebar(3, mink(4, hedge_3))
                * ebar(4, mink(4, hedge_4))
                * g(cof(3, hedge_1), dind(cof(3, hedge_2)))
                * g(cof(3, hedge_2), dind(cof(3, hedge_1)))
                * gamma(bis(4, hedge_2), bis(4, hedge_8), mink(4, hedge_0))
                * gamma(bis(4, hedge_5), bis(4, hedge_1), mink(4, hedge_3))
                * gamma(bis(4, hedge_6), bis(4, hedge_5), mink(4, edge_5_1))
                * gamma(bis(4, hedge_7), bis(4, hedge_6), mink(4, hedge_4))
                * gamma(bis(4, hedge_8), bis(4, hedge_7), mink(4, edge_6_1)),
        default_namespace = "spenso"
    );
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_snapshot!(net.snapshot_dot(),@r#"
    digraph {
      node	 [shape=circle,height=0.1,label=""];
      overlap = "scale";
      layout = "neato";

      0	 [label = "∏"];
      1	 [label = "S:((Q(5,cind(0)))^2+(Q(5,cind(1)))^2*-1+(Q(5,cind(2)))^2*-1+(Q(5,cind(3)))^2*-1)^(-1)*((Q(6,cind(0)))^2+(Q(6,cind(1)))^2*-1+(Q(6,cind(2)))^2*-1+(Q(6,cind(3)))^2*-1)^(-1)*(𝑖/27)"];
      2	 [label = "T:g(cof(3,hedge_1),dind(cof(3,hedge_2)))"];
      3	 [label = "T:g(cof(3,hedge_2),dind(cof(3,hedge_1)))"];
      4	 [label = "T:gamma(bis(4,hedge_2),bis(4,hedge_8),mink(4,hedge_0))"];
      5	 [label = "T:gamma(bis(4,hedge_5),bis(4,hedge_1),mink(4,hedge_3))"];
      6	 [label = "T:gamma(bis(4,hedge_6),bis(4,hedge_5),mink(4,edge_5_1))"];
      7	 [label = "T:gamma(bis(4,hedge_7),bis(4,hedge_6),mink(4,hedge_4))"];
      8	 [label = "T:gamma(bis(4,hedge_8),bis(4,hedge_7),mink(4,edge_6_1))"];
      9	 [label = "T:Q(5,mink(4,edge_5_1))"];
      10	 [label = "T:Q(6,mink(4,edge_6_1))"];
      11	 [label = "T:u(1,bis(4,hedge_1))"];
      12	 [label = "T:vbar(2,bis(4,hedge_2))"];
      13	 [label = "T:ebar(0,mink(4,hedge_0))"];
      14	 [label = "T:ebar(3,mink(4,hedge_3))"];
      15	 [label = "T:ebar(4,mink(4,hedge_4))"];
      ext0	 [style=invis];
      0:0:s	-> ext0	 [id=0 color="red"];
      1:16:s	-> 0:15:s	 [id=1  color="red:blue;0.5"];
      2:17:s	-> 0:14:s	 [id=2  color="red:blue;0.5"];
      2:18:s	-> 3:22:s	 [id=3  color="red:blue;0.5" label="cof🠑3|^hedge_1"];
      2:19:s	-> 3:21:s	 [id=4 dir=back  color="red:blue;0.5" label="cof🠓3|_hedge_2"];
      3:20:s	-> 0:13:s	 [id=5  color="red:blue;0.5"];
      7:38:s	-> 15:56:s	 [id=6 dir=none  color="red:blue;0.5" label="mink4|hedge_4"];
      15:55:s	-> 0:1:s	 [id=7  color="red:blue;0.5"];
      4:23:s	-> 0:12:s	 [id=8  color="red:blue;0.5"];
      4:24:s	-> 12:50:s	 [id=9 dir=none  color="red:blue;0.5" label="bis4|hedge_2"];
      4:25:s	-> 8:41:s	 [id=10 dir=none  color="red:blue;0.5" label="bis4|hedge_8"];
      4:26:s	-> 13:52:s	 [id=11 dir=none  color="red:blue;0.5" label="mink4|hedge_0"];
      5:27:s	-> 0:11:s	 [id=12  color="red:blue;0.5"];
      5:28:s	-> 11:48:s	 [id=13 dir=none  color="red:blue;0.5" label="bis4|hedge_1"];
      5:29:s	-> 6:32:s	 [id=14 dir=none  color="red:blue;0.5" label="bis4|hedge_5"];
      5:30:s	-> 14:54:s	 [id=15 dir=none  color="red:blue;0.5" label="mink4|hedge_3"];
      6:31:s	-> 0:10:s	 [id=16  color="red:blue;0.5"];
      10:45:s	-> 0:6:s	 [id=17  color="red:blue;0.5"];
      6:33:s	-> 7:36:s	 [id=18 dir=none  color="red:blue;0.5" label="bis4|hedge_6"];
      6:34:s	-> 9:44:s	 [id=19 dir=none  color="red:blue;0.5" label="mink4|edge_5_1"];
      7:35:s	-> 0:9:s	 [id=20  color="red:blue;0.5"];
      14:53:s	-> 0:2:s	 [id=21  color="red:blue;0.5"];
      7:37:s	-> 8:40:s	 [id=22 dir=none  color="red:blue;0.5" label="bis4|hedge_7"];
      11:47:s	-> 0:5:s	 [id=23  color="red:blue;0.5"];
      8:39:s	-> 0:8:s	 [id=24  color="red:blue;0.5"];
      12:49:s	-> 0:4:s	 [id=25  color="red:blue;0.5"];
      13:51:s	-> 0:3:s	 [id=26  color="red:blue;0.5"];
      8:42:s	-> 10:46:s	 [id=27 dir=none  color="red:blue;0.5" label="mink4|edge_6_1"];
      9:43:s	-> 0:7:s	 [id=28  color="red:blue;0.5"];
    }
    "#);
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
    println!("{}", expr.printer(PrintOptions::typst()))
}

#[test]
fn parse_scalar_tensors_step_by() {
    test_initialize();
    let expr = parse!(
        "c*a*b(spenso::mink(4,1))*d(spenso::mink(4,2))*d(spenso::mink(4,1))*d(spenso::mink(4,2))"
    );

    let mut net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    let lib = DummyLibrary::<_>::new();
    let fnlib = ErroringLibrary::<Symbol>::new();

    let mut netc = net.clone();
    // Tensor powers lower to explicit products so repeated indices contract
    // between tensor copies before the result becomes a scalar.
    assert_snapshot!(
        net.snapshot_dot(),@r#"
    digraph {
      node	 [shape=circle,height=0.1,label=""];
      overlap = "scale";
      layout = "neato";

      0	 [label = "∏"];
      1	 [label = "S:a*c"];
      2	 [label = "T:b(mink(4,1))"];
      3	 [label = "T:d(mink(4,1))"];
      4	 [label = "∏"];
      5	 [label = "T:d(mink(4,2))"];
      6	 [label = "T:d(mink(4,2))"];
      ext0	 [style=invis];
      0:0:s	-> ext0	 [id=0 color="red"];
      1:5:s	-> 0:4:s	 [id=1  color="red:blue;0.5"];
      2:6:s	-> 0:3:s	 [id=2  color="red:blue;0.5"];
      2:7:s	-> 3:9:s	 [id=3 dir=none  color="red:blue;0.5" label="mink4|1"];
      3:8:s	-> 0:2:s	 [id=4  color="red:blue;0.5"];
      6:15:s	-> 4:11:s	 [id=5  color="red:blue;0.5"];
      4:10:s	-> 0:1:s	 [id=6  color="red:blue;0.5"];
      5:13:s	-> 4:12:s	 [id=7  color="red:blue;0.5"];
      5:14:s	-> 6:16:s	 [id=8 dir=none  color="red:blue;0.5" label="mink4|2"];
    }
    "#
    );
    net.execute::<Steps<1>, ContractScalars, _, _, _>(&lib, &fnlib)
        .unwrap();
    assert_snapshot!(
        net.snapshot_dot(),@r#"
    digraph {
      node	 [shape=circle,height=0.1,label=""];
      overlap = "scale";
      layout = "neato";

      5	 [label = "∏"];
      4	 [label = "T:d(mink(4,2))"];
      1	 [label = "S:a*c"];
      2	 [label = "T:b(mink(4,1))"];
      3	 [label = "T:d(mink(4,1))"];
      0	 [label = "T:d(mink(4,2))"];
      ext0	 [style=invis];
      5:0:s	-> ext0	 [id=0 color="red"];
      1:5:s	-> 5:4:s	 [id=1  color="red:blue;0.5"];
      2:6:s	-> 5:3:s	 [id=2  color="red:blue;0.5"];
      2:7:s	-> 3:9:s	 [id=3 dir=none  color="red:blue;0.5" label="mink4|1"];
      3:8:s	-> 5:2:s	 [id=4  color="red:blue;0.5"];
      4:10:s	-> 5:11:s	 [id=5  color="red:blue;0.5"];
      0:14:s	-> 4:1:s	 [id=6 dir=none  color="red:blue;0.5" label="mink4|2"];
      0:13:s	-> 5:12:s	 [id=7  color="red:blue;0.5"];
    }
    "#
    );
    net.execute::<Steps<1>, SingleSmallestDegree<false>, _, _, _>(&lib, &fnlib)
        .unwrap();
    assert_snapshot!(
        net.snapshot_dot(),@r#"
    digraph {
      node	 [shape=circle,height=0.1,label=""];
      overlap = "scale";
      layout = "neato";

      4	 [label = "∏"];
      3	 [label = "T:(d(mink(4,2)))^2"];
      1	 [label = "S:a*c"];
      2	 [label = "T:b(mink(4,1))"];
      0	 [label = "T:d(mink(4,1))"];
      ext0	 [style=invis];
      4:0:s	-> ext0	 [id=0 color="red"];
      1:5:s	-> 4:4:s	 [id=1  color="red:blue;0.5"];
      2:6:s	-> 4:3:s	 [id=2  color="red:blue;0.5"];
      2:7:s	-> 0:9:s	 [id=3 dir=none  color="red:blue;0.5" label="mink4|1"];
      0:8:s	-> 4:2:s	 [id=4  color="red:blue;0.5"];
      3:1:s	-> 4:10:s	 [id=5  color="red:blue;0.5"];
    }
    "#
    );
    net.execute::<Steps<1>, SingleSmallestDegree<false>, _, _, _>(&lib, &fnlib)
        .unwrap();
    assert_snapshot!(
        net.snapshot_dot(),@r#"
    digraph {
      node	 [shape=circle,height=0.1,label=""];
      overlap = "scale";
      layout = "neato";

      2	 [label = "∏"];
      0	 [label = "T:(d(mink(4,2)))^2"];
      1	 [label = "S:a*c"];
      3	 [label = "T:b(mink(4,1))*d(mink(4,1))"];
      ext0	 [style=invis];
      2:0:s	-> ext0	 [id=0 color="red"];
      1:5:s	-> 2:4:s	 [id=1  color="red:blue;0.5"];
      0:1:s	-> 2:3:s	 [id=2  color="red:blue;0.5"];
      3:6:s	-> 2:2:s	 [id=3  color="red:blue;0.5"];
    }
    "#
    );
    net.execute::<Steps<1>, ContractScalars, _, _, _>(&lib, &fnlib)
        .unwrap();
    assert_snapshot!(
        net.snapshot_dot(),@r#"
    digraph {
      node	 [shape=circle,height=0.1,label=""];
      overlap = "scale";
      layout = "neato";

      0	 [label = "S:(d(mink(4,2)))^2*a*b(mink(4,1))*c*d(mink(4,1))"];
      ext0	 [style=invis];
      0:0:s	-> ext0	 [id=0 color="red"];
    }
    "#
    );
    netc.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
        .unwrap();
    assert_snapshot!(
        netc.snapshot_dot(),@r#"
    digraph {
      node	 [shape=circle,height=0.1,label=""];
      overlap = "scale";
      layout = "neato";

      0	 [label = "S:(d(mink(4,2)))^2*a*b(mink(4,1))*c*d(mink(4,1))"];
      ext0	 [style=invis];
      0:0:s	-> ext0	 [id=0 color="red"];
    }
    "#
    );
    let net_expression = symbolic_net_result_atom(&net);
    let netc_expression = symbolic_net_result_atom(&netc);

    assert_eq!(net_expression, netc_expression);
    assert_eq!(net_expression, expr);
}

#[test]
fn parse_scalar_expr() {
    test_initialize();
    let expr = parse!("(y+x(spenso::mink(4,1))*y(spenso::mink(4,1))) *(1+1+2*x*(3*sin(r))/t)");
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn parse_dot_delta_sum_executes_back_to_atom_without_concretization() {
    test_initialize();
    let _delta = spenso::network::library::symbolic::ETS.delta;
    let _q = spenso::vector_symbol!(Q);
    let _q3 = spenso::vector_symbol!(
        Q3,
        norm = |f, out| {
            if let AtomView::Fun(ff) = f
                && ff.get_nargs() == 2
            {
                let mut iter = ff.iter();
                let eid = iter.next().unwrap();
                if let AtomView::Fun(cind) = iter.next().unwrap()
                    && cind.get_symbol() == AIND_SYMBOLS.cind
                    && let Some(i) = cind.iter().next()
                    && let Ok(i) = i64::try_from(i)
                {
                    if i == 0 {
                        **out = Atom::Zero;
                    } else {
                        **out = FunctionBuilder::new(spenso::vector_symbol!(Q))
                            .add_arg(eid)
                            .add_arg(cind.as_view())
                            .finish()
                    }
                }
            }
        }
    );
    let expr = parse!(
        "t*Q(0,spenso::mink(4,e))^2
        -(spenso::dot(
            spenso::δ(spenso::cind(0),spenso::mink(4)),
            Q3(4,spenso::mink(4))
        )*s+1)"
    );
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    let out = net.simple_execute::<()>().unwrap();

    assert_snapshot!(out.to_bare_ordered_string(), @"(1+Q3(4,mink(4,d_1000000))*s*δ(cind(0),mink(4,d_1000000)))*-1+(Q(0,mink(4,e)))^2*t");
}

#[test]
fn parse_tensor_expr() {
    test_initialize();
    let tensor1 = ShadowedStructure::<AbstractIndex>::from_iter(
        [
            Minkowski {}.new_slot(4, 1).to_lib(),
            Euclidean {}.new_slot(4, 2).to_lib(),
            Minkowski {}.new_slot(symbol!("d"), symbol!("mu")).to_lib(),
        ],
        symbol!("T"),
        None,
    )
    .to_symbolic(None)
    .unwrap();

    let tensor2 = ShadowedStructure::<AbstractIndex>::from_iter(
        [
            Minkowski {}.new_slot(4, 1).to_lib(),
            Lorentz {}.new_slot(7, 1).to_lib(),
            Lorentz {}.new_slot(3, 2).to_lib(),
        ],
        symbol!("TT"),
        None,
    )
    .to_symbolic(None)
    .unwrap();

    let tensor3 = ShadowedStructure::<AbstractIndex>::from_iter(
        [
            Lorentz {}.dual().new_slot(7, 1).to_lib(),
            Euclidean {}.new_slot(4, 2).to_lib(),
            Minkowski {}.new_slot(symbol!("d"), symbol!("mu")).to_lib(),
        ],
        symbol!("TTT"),
        None,
    )
    .to_symbolic(None)
    .unwrap();

    let tensor4 = ShadowedStructure::<AbstractIndex>::from_iter(
        [Lorentz {}.new_slot(3, 2).to_lib()],
        symbol!("L"),
        None,
    )
    .to_symbolic(None)
    .unwrap();

    let tensor5 = ShadowedStructure::<AbstractIndex>::from_iter(
        [Lorentz {}.dual().new_slot(3, 2).to_lib()],
        symbol!("P"),
        None,
    )
    .to_symbolic(None)
    .unwrap();

    let expr = (parse!("a*sin(x/2)") * tensor1 * tensor2 * tensor3 + tensor4) * tensor5;

    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

// -G^2*(-g(mink(4,5),mink(4,6))*Q(2,mink(4,7))+g(mink(4,5),mink(4,6))*Q(3,mink(4,7))+g(mink(4,5),mink(4,7))*Q(2,mink(4,6))+g(mink(4,5),mink(4,7))*Q(4,mink(4,6))-g(mink(4,6),mink(4,7))*Q(3,mink(4,5))-g(mink(4,6),mink(4,7))*Q(4,mink(4,5)))*id(mink(4,2),mink(4,5))*id(mink(4,3),mink(4,6))*id(euc(4,0),euc(4,5))*id(euc(4,1),euc(4,4))*g(mink(4,4),mink(4,7))*vbar(1,euc(4,1))*u(0,euc(4,0))*ebar(2,mink(4,2))*ebar(3,mink(4,3))*gamma(mink(4,4),euc(4,5),euc(4,4))

#[test]
fn parse_big_tensors() {
    test_initialize();
    let expr = parse!(
        "-G^2*(-g(mink(4,5),mink(4,6))*Q(2,mink(4,7))+g(mink(4,5),mink(4,6))*Q(3,mink(4,7))+g(mink(4,5),mink(4,7))*Q(2,mink(4,6))+g(mink(4,5),mink(4,7))*Q(4,mink(4,6))-g(mink(4,6),mink(4,7))*Q(3,mink(4,5))-g(mink(4,6),mink(4,7))*Q(4,mink(4,5)))*g(mink(4,2),mink(4,5))*g(mink(4,3),mink(4,6))*g(euc(4,0),euc(4,5))*g(euc(4,1),euc(4,4))*g(mink(4,4),mink(4,7))*vbar(1,euc(4,1))*u(0,euc(4,0))*ebar(2,mink(4,2))*ebar(3,mink(4,3))*gamma(euc(4,5),euc(4,4),mink(4,4))",
        default_namespace = "spenso"
    );
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn equal_duals() {
    test_initialize();
    let expr = parse_lit!(
        ((Q(5, cind(0)))
            ^ 2 + (Q(5, cind(1)))
            ^ 2 * -1 + (Q(5, cind(2)))
            ^ 2 * -1 + (Q(5, cind(3)))
            ^ 2 * -1)
            ^ (-1)
                * ((Q(6, cind(0)))
                    ^ 2 + (Q(6, cind(1)))
                    ^ 2 * -1 + (Q(6, cind(2)))
                    ^ 2 * -1 + (Q(6, cind(3)))
                    ^ 2 * -1)
            ^ (-1)
                * ((Q(7, cind(0)))
                    ^ 2 + (Q(7, cind(1)))
                    ^ 2 * -1 + (Q(7, cind(2)))
                    ^ 2 * -1 + (Q(7, cind(3)))
                    ^ 2 * -1)
            ^ (-1)
                * ((Q(8, cind(0)))
                    ^ 2 + (Q(8, cind(1)))
                    ^ 2 * -1 + (Q(8, cind(2)))
                    ^ 2 * -1 + (Q(8, cind(3)))
                    ^ 2 * -1)
            ^ (-1)
                * ((Q(9, cind(0)))
                    ^ 2 + (Q(9, cind(1)))
                    ^ 2 * -1 + (Q(9, cind(2)))
                    ^ 2 * -1 + (Q(9, cind(3)))
                    ^ 2 * -1)
            ^ (-1) * -1𝑖 / 3 * UFO::GC_11
            ^ 2 * UFO::GC_1
            ^ 3 * UFO::Gamma(mink(4, hedge_13), bis(4, hedge_11), 2)
                * Q(5, mink(4, edge_5_1))
                * Q(6, mink(4, edge_6_1))
                * Q(7, mink(4, edge_7_1))
                * Q(8, mink(4, edge_8_1))
                * u(1)
                * vbar(2, bis(4, hedge_2))
                * ebar(0, mink(4, hedge_0))
                * ebar(3, mink(4, hedge_3))
                * ebar(4, mink(4, hedge_4))
                * g(dind(cof(3, hedge_1)), cof(3, hedge_2))
                * g(mink(4, hedge_13), mink(4, hedge_14))
                * gamma(bis(4, hedge_10), bis(4, hedge_9), mink(4, edge_8_1))
                * gamma(bis(4, hedge_12), bis(4, hedge_11), mink(4, edge_7_1))
                * gamma(bis(4, hedge_2), bis(4, hedge_10), mink(4, hedge_14))
                * gamma(bis(4, hedge_5), bis(4, hedge_12), mink(4, hedge_3))
                * gamma(bis(4, hedge_6), bis(4, hedge_5), mink(4, edge_5_1))
                * gamma(bis(4, hedge_7), bis(4, hedge_6), mink(4, hedge_4))
                * gamma(bis(4, hedge_8), bis(4, hedge_7), mink(4, edge_6_1))
                * gamma(bis(4, hedge_9), bis(4, hedge_8), mink(4, hedge_0))
                * t(coad(8, hedge_13), cof(2), dind(cof(3, hedge_11)))
                * t(coad(8, hedge_13), cof(3, hedge_11), dind(cof(3, hedge_2))),
        default_namespace = "spenso"
    );

    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn gammaloop_six_photon() {
    test_initialize();
    let expr = parse_lit!(
        -64 / 243 * ee
            ^ 6 * (MT * g(euc(4, hedge3), euc(4, hedge4))
                + gamma(euc(4, hedge3), euc(4, hedge4), mink(4, edge_3_1))
                    * Q(3, mink(4, edge_3_1)))
                * (MT * g(euc(4, hedge6), euc(4, hedge7))
                    + gamma(euc(4, hedge6), euc(4, hedge7), mink(4, edge_5_1))
                        * Q(5, mink(4, edge_5_1)))
                * (MT * g(euc(4, hedge9), euc(4, hedge10))
                    + gamma(euc(4, hedge9), euc(4, hedge10), mink(4, edge_7_1))
                        * Q(7, mink(4, edge_7_1)))
                * (MT * g(euc(4, hedge11), euc(4, hedge12))
                    + gamma(euc(4, hedge11), euc(4, hedge12), mink(4, edge_8_1))
                        * Q(8, mink(4, edge_8_1)))
                * (MT * g(euc(4, hedge13), euc(4, hedge14))
                    + gamma(euc(4, hedge13), euc(4, hedge14), mink(4, edge_9_1))
                        * Q(9, mink(4, edge_9_1)))
                * (MT * g(euc(4, hedge16), euc(4, hedge17))
                    + gamma(euc(4, hedge16), euc(4, hedge17), mink(4, edge_11_1))
                        * Q(11, mink(4, edge_11_1)))
                * gamma(euc(4, hedge4), euc(4, hedge6), mink(4, hedge5))
                * gamma(euc(4, hedge7), euc(4, hedge9), mink(4, hedge8))
                * gamma(euc(4, hedge10), euc(4, hedge11), mink(4, hedge0))
                * gamma(euc(4, hedge12), euc(4, hedge13), mink(4, hedge1))
                * gamma(euc(4, hedge14), euc(4, hedge16), mink(4, hedge15))
                * gamma(euc(4, hedge17), euc(4, hedge3), mink(4, hedge2))
                * eps(0, mink(4, hedge0))
                * eps(1, mink(4, hedge1))
                * epsbar(2, mink(4, hedge2))
                * epsbar(4, mink(4, hedge5))
                * epsbar(6, mink(4, hedge8))
                * epsbar(10, mink(4, hedge15)),
        default_namespace = "spenso"
    );
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn parse_neg_tensors() {
    test_initialize();
    let expr = parse!(
        "-d(mink(4,6),mink(4,5))*Q(2,mink(4,7))+d(mink(4,6),mink(4,5))*Q(3,mink(4,7))",
        default_namespace = "spenso"
    );
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn many_sums() {
    test_initialize();
    let expr = parse_lit!(
        (P(4, mink(4, r_2)) + N(4, mink(4, r_2)))
            * (P(5, mink(4, r_3)) + N(5, mink(4, r_3)))
            * (A(mink(4, r_2), mink(4, r_3)) + B(mink(4, r_3), mink(4, r_2))),
        default_namespace = "spenso"
    );
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
fn contract_problem() {
    test_initialize();

    let expr = parse_lit!(
        (-1 * Q(EMRID(0, 4), mink(4, l_20))
            * gamma(euc(4, l_3), euc(4, l_6), mink(4, l_0))
            * gamma(euc(4, l_5), euc(4, l_2), mink(4, l_20))
            * gamma(euc(4, l_6), euc(4, l_5), mink(4, l_1))
            + 2 * Q(EMRID(0, 4), mink(4, l_1)) * gamma(euc(4, l_3), euc(4, l_2), mink(4, l_0)))
            * 1𝑖
            * G
            ^ 2,
        default_namespace = "spenso"
    );

    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}

#[test]
// #[should_panic]
fn parse_problem() {
    test_initialize();
    let expr = parse_lit!(
        1 / 18 * ee
            ^ 2 * G
            ^ 4 * ((mUV
                ^ 2 - (mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4))))
                    - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                    + OSE(
                        3,
                        Q3(3, mink(4)),
                        mUV ^ 2,
                        mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                    ))
                ^ (1 / 2)
                    + (mUV
                        ^ 2 - (mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4))))
                            - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                            + OSE(
                                4,
                                -Q3(3, mink(4)),
                                mUV ^ 2,
                                mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                            ))
                ^ (1 / 2))
            ^ -1 * ((mUV
                ^ 2 - (mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4))))
                    - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                    + OSE(
                        3,
                        Q3(3, mink(4)),
                        mUV ^ 2,
                        mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                    ))
                ^ (1 / 2)
                    + (mUV
                        ^ 2 - (mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4))))
                            - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                            + OSE(
                                5,
                                -Q3(3, mink(4)),
                                mUV ^ 2,
                                mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                            ))
                ^ (1 / 2))
            ^ -1 * (-Q3(3, mink(4, edge_4_1))
                + (mUV
                    ^ 2 - (mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4))))
                        - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                        + OSE(
                            4,
                            -Q3(3, mink(4)),
                            mUV ^ 2,
                            mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                        ))
                ^ (1 / 2) * sigma(4) * delta(cind(0), mink(4, edge_4_1)))
                * (-Q3(3, mink(4, edge_5_1))
                    + (mUV
                        ^ 2 - (mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4))))
                            - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                            + OSE(
                                5,
                                -Q3(3, mink(4)),
                                mUV ^ 2,
                                mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                            ))
                    ^ (1 / 2) * sigma(5) * delta(cind(0), mink(4, edge_5_1)))
                * (mUV
                    ^ 2 - (mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4))))
                        - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                        + OSE(
                            3,
                            Q3(3, mink(4)),
                            mUV ^ 2,
                            mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                        ))
            ^ (-1 / 2)
                * (mUV
                    ^ 2 - (mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4))))
                        - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                        + OSE(
                            4,
                            -Q3(3, mink(4)),
                            mUV ^ 2,
                            mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                        ))
            ^ (-1 / 2)
                * (mUV
                    ^ 2 - (mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4))))
                        - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                        + OSE(
                            5,
                            -Q3(3, mink(4)),
                            mUV ^ 2,
                            mUV ^ 2 - dot(Q3(3, mink(4)), Q3(3, mink(4)))
                        ))
            ^ (-1 / 2)
                * g(mink(4, hedge_3), mink(4, hedge_4))
                * gamma(bis(4, hedge(1)), bis(4, hedge(8)), mink(4, hedge_4))
            ^ 2 * gamma(bis(4, hedge(5)), bis(4, hedge(0)), mink(4, hedge_3))
            ^ 2 * gamma(bis(4, hedge(6)), bis(4, hedge(5)), mink(4, edge_4_1))
                * gamma(bis(4, hedge(7)), bis(4, hedge(6)), mink(4, hedge_2))
            ^ 2 * gamma(bis(4, hedge(8)), bis(4, hedge(7)), mink(4, edge_5_1)),
        default_namespace = "spenso"
    );

    // Untagged function-shaped labels need an explicit reversible admission
    // boundary; their ports must not disappear into scalar metadata.
    let cooking = crate::cook::CookSettings::reversible()
        .with_index_payload_filter(None)
        .with_output_tags(["idenso::parse_problem_index"]);
    let cooked = cooking.cook_indices(expr.as_view());
    assert_eq!(cooking.uncook(cooked.as_view()), expr);
    let net = cooked
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    let exposed = net
        .graph
        .dangling_indices()
        .into_iter()
        .map(|slot| cooking.uncook(slot.to_atom().as_view()))
        .collect::<std::collections::HashSet<_>>();
    // The three tensor squares close their own ports. These four spinor
    // endpoints and the two metric endpoints remain outside those squares.
    let expected = parse_lit!(
        parse_problem_ports(
            bis(4, hedge(5)),
            bis(4, hedge(6)),
            bis(4, hedge(7)),
            bis(4, hedge(8)),
            mink(4, hedge_3),
            mink(4, hedge_4)
        ),
        default_namespace = "spenso"
    );
    let AtomView::Fun(expected) = expected.as_view() else {
        unreachable!()
    };
    assert_eq!(
        exposed,
        expected
            .iter()
            .map(|port| port.to_owned())
            .collect::<std::collections::HashSet<_>>()
    );
    let result = net.simple_execute::<()>().unwrap();
    assert_eq!(cooking.uncook(result.as_view()), expr);
}
#[test]
// #[should_panic]
fn infinite_execution() {
    test_initialize();
    let _s = symbol!("spenso::dim");

    let _ = parse_lit!(
        (N(0, mink(dim, l(0))) * P(0, mink(dim, r(0)))
            + N(0, mink(dim, r(0))) * P(0, mink(dim, l(0))))
            * N(0, mink(dim, dummy_ss(0, 1)))
            * P(0, mink(dim, dummy_ss(0, 1)))
            + -1 * N(0, mink(dim, dummy_ss(0, 3)))
                * N(0, mink(dim, dummy_ss(0, 4)))
                * P(0, mink(dim, dummy_ss(0, 3)))
                * P(0, mink(dim, dummy_ss(0, 4)))
                * g(mink(dim, l(0)), mink(dim, r(0))),
        default_namespace = "spenso"
    )
    .replace(parse_lit!(dim))
    .with(Atom::num(4));

    let expr = parse_lit!(
        -1𝑖 * G
            ^ 3 * (g(mink(4, l_6), mink(4, l_8)) * g(mink(4, l_7), mink(4, l_9))
                - g(mink(4, l_6), mink(4, l_9)) * g(mink(4, l_8), mink(4, l_7)))
                * g(mink(4, l_0), mink(4, l_6))
                * g(mink(4, l_1), mink(4, l_7))
                * g(mink(4, l_4), mink(4, l_8))
                * g(mink(4, l_5), mink(4, l_9))
                * g(bis(4, l_2), bis(4, l_5))
                * g(bis(4, l_3), bis(4, l_6))
                * gamma(bis(4, l_6), bis(4, l_5), mink(4, l_5)),
        default_namespace = "spenso"
    );

    let lib = DummyLibrary::<_>::new();
    let fnlib = ErroringLibrary::<Symbol>::new();
    let mut net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();

    let mut net_iter = net.clone();

    loop {
        let old = net_iter.clone();
        net_iter
            .execute::<Steps<1>, SingleSmallestDegree<false>, _, _, _>(&lib, &fnlib)
            .unwrap();
        net_iter
            .execute::<Steps<1>, ContractScalars, _, _, _>(&lib, &fnlib)
            .unwrap();
        if net_iter == old {
            break;
        }
    }
    // DOT ports are raw half-edge IDs. Check the named tensor boundary and
    // exact result independently before retaining its storage-layout snapshot.
    let boundary = |network: &SymbolicNet<AbstractIndex>| {
        network.graph.graph.check().unwrap();
        assert_eq!(network.graph.n_nodes(), 1);
        let mut ports = BTreeMap::new();
        for (pair, _, edge) in network.graph.graph.iter_edges() {
            let HedgePair::Unpaired { flow, .. } = pair else {
                panic!("the completed tensor must expose only dangling ports");
            };
            let slot = match edge.data {
                NetworkEdge::Head => None,
                NetworkEdge::Slot(slot) => Some(slot.to_atom()),
                NetworkEdge::BoundPort { .. } => {
                    panic!("the symbolic tensor must not have filled ports")
                }
            };
            assert!(ports.insert(slot, (flow, edge.orientation)).is_none());
        }
        assert_eq!(ports.len(), 6);
        ports
    };
    let mut expected_boundary = BTreeMap::from([(None, (Flow::Source, Orientation::Default))]);
    let expected_slots = parse_lit!(
        open_ports(
            mink(4, l_0),
            mink(4, l_1),
            mink(4, l_4),
            bis(4, l_2),
            bis(4, l_3)
        ),
        default_namespace = "spenso"
    );
    let AtomView::Fun(expected_slots) = expected_slots.as_view() else {
        unreachable!()
    };
    for slot in expected_slots.iter() {
        assert!(
            expected_boundary
                .insert(
                    Some(slot.to_owned()),
                    (Flow::Source, Orientation::Undirected)
                )
                .is_none()
        );
    }
    assert_eq!(boundary(&net_iter), expected_boundary);
    assert_eq!(symbolic_net_result_atom(&net_iter).expand(), expr.expand());

    assert_snapshot!(
        net_iter.snapshot_dot(),@r#"
    digraph {
      node	 [shape=circle,height=0.1,label=""];
      overlap = "scale";
      layout = "neato";

      0	 [label = "TT:(-1*g(mink(4,l_6),mink(4,l_9))*g(mink(4,l_7),mink(4,l_8))+g(mink(4,l_6),mink(4,l_8))*g(mink(4,l_7),mink(4,l_9)))*g(bis(4,l_2),bis(4,l_5))*g(bis(4,l_3),bis(4,l_6))*g(mink(4,l_0),mink(4,l_6))*g(mink(4,l_1),mink(4,l_7))*g(mink(4,l_4),mink(4,l_8))*g(mink(4,l_5),mink(4,l_9))*gamma(bis(4,l_6),bis(4,l_5),mink(4,l_5))*(-𝑖)*G^3"];
      ext0	 [style=invis];
      0:0:s	-> ext0	 [id=0 color="red"];
      ext1	 [style=invis];
      0:3:s	-> ext1	 [id=1 dir=none color="red" label="mink4|l_0"];
      ext2	 [style=invis];
      0:1:s	-> ext2	 [id=2 dir=none color="red" label="mink4|l_4"];
      ext3	 [style=invis];
      0:5:s	-> ext3	 [id=3 dir=none color="red" label="bis4|l_3"];
      ext4	 [style=invis];
      0:2:s	-> ext4	 [id=4 dir=none color="red" label="mink4|l_1"];
      ext5	 [style=invis];
      0:4:s	-> ext5	 [id=5 dir=none color="red" label="bis4|l_2"];
    }
    "#
    );
    net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
        .unwrap();
    assert_eq!(boundary(&net), expected_boundary);
    assert_eq!(symbolic_net_result_atom(&net).expand(), expr.expand());
}

#[test]
fn gammaloop_input() {
    test_initialize();
    let expr = parse_lit!(
        16 / 81 * ee
            ^ 4 * (MT * g(euc(4, hedge_3), euc(4, hedge_4))
                    + gamma(euc(4, hedge_3), euc(4, hedge_4), mink(4, edge_3_1))
                        * Q(3, mink(4, edge_3_1)))
                    * (MT * g(euc(4, hedge_6), euc(4, hedge_7))
                    + gamma(euc(4, hedge_6), euc(4, hedge_7), mink(4, edge_5_1))
                            * Q(5, mink(4, edge_5_1)))
                    * (MT * g(euc(4, hedge_10), euc(4, hedge_11))
                    + gamma(euc(4, hedge_10), euc(4, hedge_11), mink(4, edge_8_1))
                            * Q(8, mink(4, edge_8_1)))
                    // * (-1 / 8 * (-Q(1, cind(0)) + Q(7, cind(0)) + OSE(8))
                    //     ^ -1 * (-Q(1, cind(0)) + Q(2, cind(0)) + Q(7, cind(0)) + OSE(3))
                    //     ^ -1 * (-Q(1, cind(0))
                    //         + Q(2, cind(0))
                    //         + Q(4, cind(0))
                    //         + Q(7, cind(0))
                    //         + OSE(5))
                    //     ^ -1 * delta_sigma(1, 1, 1, 1, 1, 1, 1, 1, 1) * OSE(3)
                    //     ^ -1 * OSE(5)
                    //     ^ -1 * OSE(8)
                    //     ^ -1 - 1 / 8 * (-Q(1, cind(0)) + Q(7, cind(0)) + OSE(8))
                    //     ^ -1 * (-Q(1, cind(0)) + Q(2, cind(0)) + Q(7, cind(0)) + OSE(3))
                    //     ^ -1 * (Q(1, cind(0)) - Q(2, cind(0)) - Q(4, cind(0)) - Q(7, cind(0))
                    //         + OSE(5))
                    //     ^ -1 * delta_sigma(1, 1, 1, 1, 1, -1, 1, 1, 1) * OSE(3)
                    //     ^ -1 * OSE(5)
                    //     ^ -1 * OSE(8)
                    //     ^ -1 - 1 / 8 * (-Q(1, cind(0)) + Q(7, cind(0)) + OSE(8))
                    //     ^ -1 * (Q(1, cind(0)) - Q(2, cind(0)) - Q(7, cind(0)) + OSE(3))
                    //     ^ -1 * (-Q(1, cind(0))
                    //         + Q(2, cind(0))
                    //         + Q(4, cind(0))
                    //         + Q(7, cind(0))
                    //         + OSE(5))
                    //     ^ -1 * delta_sigma(1, 1, 1, -1, 1, 1, 1, 1, 1) * OSE(3)
                    //     ^ -1 * OSE(5)
                    //     ^ -1 * OSE(8)
                    //     ^ -1 - 1 / 8 * (-Q(1, cind(0)) + Q(7, cind(0)) + OSE(8))
                    //     ^ -1 * (Q(1, cind(0)) - Q(2, cind(0)) - Q(7, cind(0)) + OSE(3))
                    //     ^ -1 * (Q(1, cind(0)) - Q(2, cind(0)) - Q(4, cind(0)) - Q(7, cind(0))
                    //         + OSE(5))
                    //     ^ -1 * delta_sigma(1, 1, 1, -1, 1, -1, 1, 1, 1) * OSE(3)
                    //     ^ -1 * OSE(5)
                    //     ^ -1 * OSE(8)
                    //     ^ -1 - 1 / 8 * (Q(1, cind(0)) - Q(7, cind(0)) + OSE(8))
                    //     ^ -1 * (-Q(1, cind(0)) + Q(2, cind(0)) + Q(7, cind(0)) + OSE(3))
                    //     ^ -1 * (-Q(1, cind(0))
                    //         + Q(2, cind(0))
                    //         + Q(4, cind(0))
                    //         + Q(7, cind(0))
                    //         + OSE(5))
                    //     ^ -1 * delta_sigma(1, 1, 1, 1, 1, 1, 1, 1, -1) * OSE(3)
                    //     ^ -1 * OSE(5)
                    //     ^ -1 * OSE(8)
                    //     ^ -1 - 1 / 8 * (Q(1, cind(0)) - Q(7, cind(0)) + OSE(8))
                    //     ^ -1 * (-Q(1, cind(0)) + Q(2, cind(0)) + Q(7, cind(0)) + OSE(3))
                    //     ^ -1 * (Q(1, cind(0)) - Q(2, cind(0)) - Q(4, cind(0)) - Q(7, cind(0))
                    //         + OSE(5))
                    //     ^ -1 * delta_sigma(1, 1, 1, 1, 1, -1, 1, 1, -1) * OSE(3)
                    //     ^ -1 * OSE(5)
                    //     ^ -1 * OSE(8)
                    //     ^ -1 - 1 / 8 * (Q(1, cind(0)) - Q(7, cind(0)) + OSE(8))
                    //     ^ -1 * (Q(1, cind(0)) - Q(2, cind(0)) - Q(7, cind(0)) + OSE(3))
                    //     ^ -1 * (-Q(1, cind(0))
                    //         + Q(2, cind(0))
                    //         + Q(4, cind(0))
                    //         + Q(7, cind(0))
                    //         + OSE(5))
                    //     ^ -1 * delta_sigma(1, 1, 1, -1, 1, 1, 1, 1, -1) * OSE(3)
                    //     ^ -1 * OSE(5)
                    //     ^ -1 * OSE(8)
                    //     ^ -1 - 1 / 8 * (Q(1, cind(0)) - Q(7, cind(0)) + OSE(8))
                    //     ^ -1 * (Q(1, cind(0)) - Q(2, cind(0)) - Q(7, cind(0)) + OSE(3))
                    //     ^ -1 * (Q(1, cind(0)) - Q(2, cind(0)) - Q(4, cind(0)) - Q(7, cind(0))
                    //         + OSE(5))
                    //     ^ -1 * delta_sigma(1, 1, 1, -1, 1, -1, 1, 1, -1) * OSE(3)
                    //     ^ -1 * OSE(5)
                    //     ^ -1 * OSE(8)
                    //     ^ -1)
                    * g(dind(cof(3, hedge_8)), cof(3, hedge_1))
                    * gamma(euc(4, hedge_1), euc(4, hedge_10), mink(4, hedge_9))
                    * gamma(euc(4, hedge_4), euc(4, hedge_6), mink(4, hedge_5))
                    * gamma(euc(4, hedge_7), euc(4, hedge_8), mink(4, hedge_0))
                    * gamma(euc(4, hedge_11), euc(4, hedge_3), mink(4, hedge_2))
                    * ubar(6, euc(4, hedge_8))
                    * u(1, euc(4, hedge_1))
                    * eps(0, mink(4, hedge_0))
                    * eps(2, mink(4, hedge_2))
                    * eps(4, mink(4, hedge_5))
                    * eps(7, mink(4, hedge_9)),
        default_namespace = "spenso"
    );

    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    assert_eq!(net.simple_execute::<()>().unwrap(), expr);
}
#[test]
fn wrapping() {
    test_initialize();
    let expr = parse_lit!(
        A * g(euc(4, hedge_3), euc(4, hedge_5)),
        default_namespace = "spenso"
    );

    let expr2 = parse_lit!(
        B * gg(euc(4, hedge_3), euc(4, hedge_4)),
        default_namespace = "spenso"
    );
    let expr3 = parse_lit!(
        C * ggg(euc(4, hedge_5), euc(4, hedge_4)),
        default_namespace = "spenso"
    );

    let lib = DummyLibrary::<SymbolicTensor>::new();
    let fnlib = ErroringLibrary::<Symbol>::new();
    let settings = &ParseSettings::default();
    let net = expr
        .parse_to_symbolic_net::<AbstractIndex>(settings)
        .unwrap();
    let net2 = expr2
        .parse_to_symbolic_net::<AbstractIndex>(settings)
        .unwrap();
    let net3 = expr3
        .parse_to_symbolic_net::<AbstractIndex>(settings)
        .unwrap();

    let mut acc = Network::one();
    println!("{}", expr);

    acc *= net;
    acc *= net2;
    acc *= net3;
    println!("{}", acc.snapshot_dot());

    acc.merge_ops();

    println!("{}", acc.snapshot_dot());

    // acc.execute::<Sequential, SmallestDegree, _, _,_>(&lib,&fnlib)
    //     .unwrap();

    acc.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
        .unwrap();
    println!("{}", acc.snapshot_dot());
    let obt: Atom = acc.result_scalar().unwrap().into();
    assert_eq!(obt, expr * expr2 * expr3)
}
#[test]
fn scalar_mult() {
    test_initialize();
    let _ = symbol!("spenso::scalar_mult_g"; tags = ["spenso::tensor"]);
    let _ = symbol!("spenso::scalar_mult_gg"; tags = ["spenso::tensor"]);
    let _ = symbol!("spenso::scalar_mult_ggg"; tags = ["spenso::tensor"]);
    let expr = parse_lit!(
        A * B * C * scalar_mult_g(euc(4, hedge_3)),
        default_namespace = "spenso"
    );

    let expr2 = parse_lit!(
        B * scalar_mult_gg(euc(4, hedge_3)),
        default_namespace = "spenso"
    );
    let expr3 = parse_lit!(
        C * scalar_mult_ggg(euc(4, hedge_5)) * scalar_mult_g(euc(4, hedge_4)),
        default_namespace = "spenso"
    );
    let expr4 = parse_lit!(
        A * B * scalar_mult_ggg(euc(4, hedge_5)) * scalar_mult_g(euc(4, hedge_4)),
        default_namespace = "spenso"
    );
    let fnlib = ErroringLibrary::<Symbol>::new();
    let lib = DummyLibrary::<SymbolicTensor>::new();

    for ex in [expr, expr2, expr3, expr4] {
        println!("Expr:{ex}");
        let mut acc = ex
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        // acc *= net3;
        println!("{}", acc.snapshot_dot());

        acc.execute::<Steps<1>, ContractScalars, _, _, _>(&lib, &fnlib)
            .unwrap();

        println!("{}", acc.snapshot_dot());
        acc.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();

        println!("{}", acc.snapshot_dot());

        let tensor_expression = symbolic_net_result_atom(&acc);
        // println!("YaY:{}", (&expr - &tensor_expression).expand());
        assert_eq!(ex, tensor_expression);
    }
}

#[test]
fn symbolic_structure_parsing() {
    test_initialize();

    let a = parse_lit!(
        (g(mink(4, mu1), mink(4, mu8)) * g(mink(4), k(0), k(10))
            - 2 * g(mink(4, mu1), mink(4, mu8)) * g(mink(4), k(1), k(10))
            + k(0, mink(4, mu1)) * k(10, mink(4, mu8))
            - 2 * k(0, mink(4, mu8)) * k(10, mink(4, mu1))
            + k(1, mink(4, mu1)) * k(10, mink(4, mu8))
            + k(1, mink(4, mu8)) * k(10, mink(4, mu1)))
            * (-g(mink(4, mu4), mink(4, mu5)) * g(mink(4), k(0), k(20))
                + 2 * g(mink(4, mu4), mink(4, mu5)) * g(mink(4), k(4), k(20))
                + 2 * k(0, mink(4, mu4)) * k(20, mink(4, mu5))
                - k(0, mink(4, mu5)) * k(20, mink(4, mu4))
                - k(4, mink(4, mu4)) * k(20, mink(4, mu5))
                - k(4, mink(4, mu5)) * k(20, mink(4, mu4))),
        default_namespace = "spenso"
    );

    let _a =
        SymbolicTensor::<OrderedStructure<LibraryRep, AbstractIndex>>::parse(a.as_view()).unwrap();
}

#[test]
fn structural_network_borrows_source_leaves_and_owns_generated_shorthand() {
    use spenso::network::store::TensorScalarStoreMapping;
    use symbolica::atom::AtomOrView;
    type Tensor<'a> = SymbolicTensor<OrderedStructure, AtomOrView<'a>>;
    type Net<'a> = SymbolicNet<AbstractIndex, AtomOrView<'a>>;
    test_initialize();
    let source = symbolica::function!(tensor_symbol!(borrowed_network_left), mink!(4, i))
        + symbolica::function!(tensor_symbol!(borrowed_network_right), mink!(4, i));
    let settings = ParseSettings {
        precontract_scalars: false,
        ..ParseSettings::default()
    };
    let network = Net::try_from_view::<OrderedStructure, _>(
        source.as_view(),
        &DummyLibrary::<Tensor<'_>>::new(),
        &settings,
    )
    .unwrap();
    assert_eq!(network.store.tensors.len(), 2);
    assert!(
        network
            .store
            .tensors
            .iter()
            .all(|tensor| matches!(tensor.expression, AtomOrView::View(_)))
    );
    let owned = network.map(AtomOrView::into_owned, |tensor| SymbolicTensor {
        proofs: Default::default(),
        structure: tensor.structure,
        expression: tensor.expression.into_owned(),
        is_metric: tensor.is_metric,
        is_composite: tensor.is_composite,
    });
    let reference = source
        .parse_to_symbolic_net::<AbstractIndex>(&settings)
        .unwrap();
    assert_eq!(owned, reference);

    let compact = symbolica::function!(
        tensor_symbol!(borrowed_network_compact),
        vector!(p, mink!(4))
    );
    let materialized = Net::try_from_view::<OrderedStructure, _>(
        compact.as_view(),
        &DummyLibrary::<Tensor<'_>>::new(),
        &schoonschip_only_settings(),
    )
    .unwrap();
    assert!(!materialized.store.tensors.is_empty());
    assert!(
        materialized
            .store
            .tensors
            .iter()
            .all(|tensor| matches!(tensor.expression, AtomOrView::Atom(_)))
    );
    let owned = materialized.map(AtomOrView::into_owned, |tensor| SymbolicTensor {
        proofs: Default::default(),
        structure: tensor.structure,
        expression: tensor.expression.into_owned(),
        is_metric: tensor.is_metric,
        is_composite: tensor.is_composite,
    });
    assert_eq!(
        owned,
        compact
            .parse_to_symbolic_net::<AbstractIndex>(&schoonschip_only_settings())
            .unwrap()
    );
}

#[test]
fn structural_network_requires_materialization_before_execution() {
    use spenso::network::{
        graph::{NetworkLeaf, NetworkNode, ScalarRef},
        store::TensorScalarStore,
    };
    test_initialize();
    let source = symbolica::function!(tensor_symbol!(bound_network_leaf), mink!(4, i));
    let mut network = source
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
        .unwrap();
    let node = network
        .graph
        .graph
        .iter_nodes()
        .find_map(|(node, _, data)| {
            matches!(data, NetworkNode::Leaf(NetworkLeaf::LocalTensor(_))).then_some(node)
        })
        .unwrap();
    let value = network.store.add_scalar(vector!(p, mink!(4)));
    assert!(
        network
            .graph
            .bind_dangling_port(node, 0, ScalarRef::Store(value))
    );
    let before = network.clone();
    let library = DummyLibrary::<SymbolicTensor>::new();
    assert!(
        network
            .execute::<Sequential, SmallestDegree, _, _, _>(&library, &ErroringLibrary::new())
            .is_err()
    );
    assert_eq!(network, before);
}

#[test]
fn borrowed_scalar_power_base_preserves_implicit_contractions() {
    use spenso::structure::{HasStructure, ScalarStructure};
    use symbolica::atom::AtomOrView;
    test_initialize();
    let source = vector!(p, mink!(4, i)) * vector!(q, mink!(4, i));
    let make = |expression| SymbolicTensor {
        proofs: Default::default(),
        structure: OrderedStructure::<LibraryRep, AbstractIndex>::scalar_structure(),
        expression,
        is_metric: false,
        is_composite: true,
    };
    let owned = make(AtomOrView::Atom(source.clone()))
        .scalar_power_base()
        .unwrap();
    let borrowed = make(AtomOrView::View(source.as_view()))
        .scalar_power_base()
        .unwrap();
    assert_eq!(borrowed, owned);
    assert_eq!(
        borrowed.as_view(),
        spenso::bracket!(source.as_view()).as_view()
    );
}

#[test]
fn aliased_scalar_power_base_keeps_definition_registry() {
    use spenso::structure::{HasStructure, ScalarStructure};
    use symbolica::atom::AliasedAtom;
    test_initialize();
    let alias = parse_lit!(structural_alias);
    let source = vector!(p, mink!(4, i)) * vector!(q, mink!(4, i)) * &alias;
    let mut expression = AliasedAtom::from(source.clone());
    expression.register_alias(alias.clone(), parse_lit!(x + y));
    let tensor = SymbolicTensor {
        proofs: Default::default(),
        structure: OrderedStructure::<LibraryRep, AbstractIndex>::scalar_structure(),
        expression,
        is_metric: false,
        is_composite: true,
    };
    let result = tensor.scalar_power_base().unwrap();
    assert_eq!(result.get_root(), &spenso::bracket!(source));
    assert_eq!(result.get_aliases().get(&alias), Some(&parse_lit!(x + y)));
}
