//! A sum is its own dummy scope: an index closed inside a sum may be reused
//! beside that sum (issue #475). Contraction must keep those scopes apart,
//! and a power of a contracted product must keep its summed index.

use crate::shorthands::bracket::BracketNormalizer;
use crate::shorthands::schoonschip::{DotNormalizer, Schoonschip, SlotContraction};
use crate::tensor::inference::tests::{
    INFERENCE_CALLS, INFERENCE_VISITS, OCCURRENCE_FUNCTION_VISITS,
};
use crate::tensor::{ContractSettings, ReductionStatus, SymbolicTensor};
use crate::test_support;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{IsAbstractSlot, Slot};
use spenso::tensor_symbol;
use std::cell::Cell;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::parser::ParseSettings;
use symbolica::symbol;

fn setup() {
    test_support::test_initialize();
    for head in ["p", "q", "r", "s", "k", "t", "u", "A", "B", "C", "D"] {
        SPENSO_TAG.rank_one_tensor_symbol(&format!("reuse::{head}"));
    }
    for head in ["T", "S", "U", "V", "W", "X"] {
        SPENSO_TAG.tensor_symbol(&format!("reuse::{head}"));
    }
}

/// Write `v[i]` for `v(mink(4,i))` and `T[i,j]` for `T(mink(4,i),mink(4,j))`.
/// A slot `@p` holds the vector `p(mink(4))` contracted into it.
fn parse(source: &str) -> Atom {
    let mut expanded = String::with_capacity(4 * source.len());
    let mut rest = source;
    while let Some(open) = rest.find('[') {
        let close = open + rest[open..].find(']').expect("every slot list is closed");
        let slots = rest[open + 1..close]
            .split(',')
            .map(|slot| match slot.strip_prefix('@') {
                Some(vector) => format!("{vector}(spenso::mink(4))"),
                None => format!("spenso::mink(4,{slot})"),
            })
            .collect::<Vec<_>>();
        expanded.push_str(&rest[..open]);
        expanded.push('(');
        expanded.push_str(&slots.join(","));
        expanded.push(')');
        rest = &rest[close + 1..];
    }
    expanded.push_str(rest);
    Atom::parse(&expanded, "reuse", ParseSettings::symbolica()).unwrap()
}

fn contract(source: &str, settings: ContractSettings<'_>) -> SymbolicTensor<PartialStructure> {
    SymbolicTensor::infer(parse(source))
        .unwrap()
        .contract(settings)
        .unwrap()
}

/// The result is reduced to completion, fully contracted when expanded (kept
/// sums may retain their alternatives), admissible with the source interface,
/// and a fixed point of the same contraction.
fn assert_complete(
    source: &str,
    result: &SymbolicTensor<PartialStructure>,
    settings: ContractSettings<'_>,
) {
    let expression = &result.expression;
    assert_eq!(
        result.reduction_status(),
        ReductionStatus::Complete,
        "{source} -> {expression}"
    );
    assert!(
        !settings.expand || result.contraction_complete(),
        "{source} -> {expression}"
    );
    let readmitted = SymbolicTensor::infer(expression.clone())
        .unwrap_or_else(|error| panic!("{source} -> {expression}: {error}"));
    assert_eq!(
        readmitted.structure,
        SymbolicTensor::infer(parse(source)).unwrap().structure,
        "{source}"
    );
    assert_eq!(
        &readmitted.contract(settings).unwrap().expression,
        expression,
        "{source}"
    );
}

fn contract_completely(source: &str, settings: ContractSettings<'_>) -> Atom {
    let result = contract(source, settings);
    assert_complete(source, &result, settings);
    result.expression
}

/// Rename the fresh dummies of `value`, in their order of appearance, to
/// `names`, which may name more dummies than `value` holds.
fn rename_fresh(value: &Atom, names: &[&str]) -> Atom {
    let mut fresh = Vec::new();
    value.visitor(&mut |atom| {
        let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(atom) else {
            return true;
        };
        if matches!(slot.aind(), AbstractIndex::Dummy(_)) && !fresh.contains(&slot.aind()) {
            fresh.push(slot.aind());
        }
        false
    });
    assert!(fresh.len() <= names.len(), "{value}");
    let names = names
        .iter()
        .map(|name| {
            let slot = parse(&format!("spenso::mink(4,{name})"));
            Slot::<LibraryRep, AbstractIndex>::try_from(slot.as_view())
                .unwrap()
                .aind()
        })
        .collect::<Vec<_>>();
    value.replace_map(|atom, _, out| {
        if let Ok(mut slot) = Slot::<LibraryRep, AbstractIndex>::try_from(atom)
            && let Some(position) = fresh.iter().position(|&index| index == slot.aind())
        {
            slot.aind = names[position];
            **out = slot.to_atom();
        }
    })
}

/// A freshened flat product of `source`: no bracket remains, it is admitted
/// with the interface of the admissible `interface`, and it is a fixed point
/// of `pass`.
fn assert_freshened(source: &str, interface: &str, result: &Atom, pass: impl Fn(&Atom) -> Atom) {
    assert!(
        !result.contains_symbol(SPENSO_TAG.bracket),
        "{source} -> {result}"
    );
    let admitted = SymbolicTensor::infer(result.clone())
        .unwrap_or_else(|error| panic!("{source} -> {result}: {error}"));
    assert_eq!(
        admitted.structure,
        SymbolicTensor::infer(parse(interface)).unwrap().structure,
        "{source} -> {result}"
    );
    assert_eq!(&pass(result), result, "{source}: fixed point");
}

#[test]
fn a_further_term_leaves_the_rest_unchanged() {
    setup();
    let contract = |source: &str| contract(source, ContractSettings::default()).expression;
    for (expression, term) in [
        ("(a+p[x]*q[x])*(b+p[x]*r[x])", "m"),
        ("(p[x]*q[x]+r[x]*s[x])*k[x]", "t[x]"),
    ] {
        let change =
            (contract(&format!("{expression}+{term}")) - contract(expression) - parse(term))
                .expand();
        assert!(change.is_zero(), "{expression}+{term}: changed by {change}");
    }
}

#[test]
fn reused_closed_dummies_keep_their_sum_scopes() {
    setup();
    // Each source reuses a dummy closed inside a sum. Its oracle writes every
    // scope with its own name, which is the same value without any reuse; the
    // fully contracted value is written out.
    for (source, renamed, value) in [
        // A reused name between multiplied sums, beside a further term.
        (
            "(a+p[x]*q[x])*(b+p[x]*r[x])+m",
            "(a+p[x]*q[x])*(b+p[y]*r[y])+m",
            "(a+spenso::g[@p,@q])*(b+spenso::g[@p,@r])+m",
        ),
        (
            "(a+p[x]*q[x])*(b+r[x]*s[x])+m",
            "(a+p[x]*q[x])*(b+r[y]*s[y])+m",
            "(a+spenso::g[@p,@q])*(b+spenso::g[@r,@s])+m",
        ),
        (
            "(a+p[x]*q[x])*(b+p[x]*q[x])+m",
            "(a+p[x]*q[x])*(b+p[y]*q[y])+m",
            "(a+spenso::g[@p,@q])*(b+spenso::g[@p,@q])+m",
        ),
        (
            "(a+p[x]*q[x])*(b+p[x]*r[x])*(c+p[x]*s[x])+m",
            "(a+p[x]*q[x])*(b+p[y]*r[y])*(c+p[z]*s[z])+m",
            "(a+spenso::g[@p,@q])*(b+spenso::g[@p,@r])*(c+spenso::g[@p,@s])+m",
        ),
        (
            "(a+p[x]*q[x])^2*(b+p[x]*r[x])+m",
            "(a+p[x]*q[x])^2*(b+p[y]*r[y])+m",
            "(a+spenso::g[@p,@q])^2*(b+spenso::g[@p,@r])+m",
        ),
        (
            "c*((a+p[x]*q[x])*(b+p[x]*r[x])+m)+n",
            "c*((a+p[x]*q[x])*(b+p[y]*r[y])+m)+n",
            "c*((a+spenso::g[@p,@q])*(b+spenso::g[@p,@r])+m)+n",
        ),
        (
            "((a+p[x]*q[x])*(b+p[x]*r[x])+m)*(c+p[x]*s[x])+n",
            "((a+p[x]*q[x])*(b+p[y]*r[y])+m)*(c+p[z]*s[z])+n",
            "((a+spenso::g[@p,@q])*(b+spenso::g[@p,@r])+m)*(c+spenso::g[@p,@s])+n",
        ),
        (
            "(a+p[x]*q[x])*(b+p[x]*r[x])*k[y]+t[y]",
            "(a+p[x]*q[x])*(b+p[z]*r[z])*k[y]+t[y]",
            "(a+spenso::g[@p,@q])*(b+spenso::g[@p,@r])*k[y]+t[y]",
        ),
        // An outer vector beside a sum that closes the same name.
        (
            "(p[x]*q[x]+r[x]*s[x])*k[x]+t[x]",
            "(p[y]*q[y]+r[y]*s[y])*k[x]+t[x]",
            "(spenso::g[@p,@q]+spenso::g[@r,@s])*k[x]+t[x]",
        ),
        (
            "(p[x]*q[x]+r[x]*s[x])*k[x]*c+t[x]",
            "(p[y]*q[y]+r[y]*s[y])*k[x]*c+t[x]",
            "(spenso::g[@p,@q]+spenso::g[@r,@s])*k[x]*c+t[x]",
        ),
        (
            "(spenso::g[x,y]*p[x]*q[y]+r[x]*s[x])*k[x]+t[x]",
            "(spenso::g[z,y]*p[z]*q[y]+r[z]*s[z])*k[x]+t[x]",
            "(spenso::g[@p,@q]+spenso::g[@r,@s])*k[x]+t[x]",
        ),
        (
            "(p[x]*T[x,y]+r[x]*T[x,y])*k[x]+t[x]*u[y]",
            "(p[z]*T[z,y]+r[z]*T[z,y])*k[x]+t[x]*u[y]",
            "(T[@p,y]+T[@r,y])*k[x]+t[x]*u[y]",
        ),
        (
            "((p[x]*q[x]+r[x]*s[x])*k[x]+t[x])*u[x]+a",
            "((p[y]*q[y]+r[y]*s[y])*k[x]+t[x])*u[x]+a",
            "(spenso::g[@p,@q]+spenso::g[@r,@s])*spenso::g[@k,@u]+spenso::g[@t,@u]+a",
        ),
    ] {
        let value = parse(value);
        for expand in [true, false] {
            let settings = ContractSettings {
                expand,
                ..Default::default()
            };
            let result = contract_completely(source, settings);
            let expected = contract(renamed, settings).expression;
            assert!(
                (&result - &expected).expand().is_zero(),
                "expand={expand}: {source} -> {result}, expected {expected}"
            );
            assert!(
                !expand || (&result - &value).expand().is_zero(),
                "{source} -> {result}, expected {value}"
            );
        }
    }
}

#[test]
fn independent_pairings_do_not_cancel_in_one_term() {
    setup();
    // Written out on one tape, p(x) q(x) r(x) s(x) from either product would
    // be one monomial, and the two would cancel. The first product closes the
    // pairs p.q and r.s, the second p.r and q.s.
    let difference = "(a+p[x]*q[x])*(b+r[x]*s[x])-(c+p[x]*r[x])*(d+q[x]*s[x])";
    let value =
        "(a+spenso::g[@p,@q])*(b+spenso::g[@r,@s])-(c+spenso::g[@p,@r])*(d+spenso::g[@q,@s])";
    for term in ["", "+m"] {
        let source = format!("{difference}{term}");
        let value = parse(&format!("{value}{term}"));
        for expand in [true, false] {
            let settings = ContractSettings {
                expand,
                ..Default::default()
            };
            let result = contract_completely(&source, settings);
            assert!(
                (&result - &value).expand().is_zero(),
                "expand={expand}: {source} -> {result}, expected {value}"
            );
        }
    }
}

#[test]
fn a_metric_does_not_rename_into_a_closed_pair() {
    setup();
    // g(x,y) renames p(y) to p(x), beside p(x) q(x) whose x is a dummy of
    // p.q. Renaming the dummy instead would give g(p,p) q(x).
    let source = "spenso::g[x,y]*(p[x]*q[x]*p[y]+t[y])+k[x]";
    let value = parse("spenso::g[@p,@q]*p[x]+t[x]+k[x]");
    for expand in [true, false] {
        let settings = ContractSettings {
            expand,
            ..Default::default()
        };
        assert_eq!(
            contract_completely(source, settings),
            value,
            "expand={expand}"
        );
    }
    assert_eq!(parse(source).schoonschip(), value);
}

#[test]
fn an_ordered_power_keeps_its_contracted_base_in_one_scope() {
    setup();
    // Both summands of the inverse contract to T(p,n) T(n,q) and merge into
    // twice that product. Rebuilding the inverse must not distribute it over
    // the two factors, which loses the sum over n.
    let pair = "p[m]*T[m,n]*T[n,o]*q[o]+p[k]*T[k,n]*T[n,s]*q[s]";
    let bracketed = "spenso::bracket(T[@p,n]*T[n,@q])^-1/2";
    let chain = "spenso::chain(p(spenso::mink(4)),q(spenso::mink(4)),T(spenso::in,spenso::out),T(spenso::in,spenso::out))^-1/2";
    let source = format!("(a+p[x]*q[x])*(b+p[x]*r[x])+1/({pair})");
    for (notation, inverse) in [(true, chain), (false, bracketed)] {
        let value = parse(&format!(
            "(a+spenso::g[@p,@q])*(b+spenso::g[@p,@r])+{inverse}"
        ));
        for expand in [true, false] {
            let settings = ContractSettings {
                expand,
                collect_chains: notation,
                collect_traces: notation,
                ..Default::default()
            };
            let result = contract_completely(&source, settings);
            assert!(
                (&result - &value).expand().is_zero(),
                "expand={expand}, chains={notation}: {result}, expected {value}"
            );
        }
    }
    // The ordered rewrite, also the fallback of a declined factorized
    // contraction, rebuilds the inverse around its contracted base.
    assert_eq!(
        parse(&format!("1/({pair})")).schoonschip(),
        parse(bracketed)
    );
}

#[test]
fn powers_of_self_loops_keep_their_trace() {
    setup();
    // Both summands contract to the self-loop T(y,y), so the base is twice
    // the trace of T. Its square is four times the squared trace, which
    // T(y,y)^2 would turn into a sum over y of squares.
    let base = "spenso::g[x,y]*T[x,y]+spenso::g[z,y]*T[z,y]";
    let trace = "spenso::trace(spenso::mink(4),spenso::cyclic(T(spenso::in,spenso::out)))";
    let looped = "spenso::bracket(T[y,y])";
    for (power, coefficient) in [("2", "4"), ("-1", "1/2")] {
        for term in ["", "+m"] {
            let source = format!("({base})^{power}{term}");
            // Trace notation names no dummy. Without it the trace is a bracket,
            // and kept sums leave their alternatives apart instead of merged.
            for (expand, notation, value) in [
                (true, true, format!("{coefficient}*{trace}^{power}{term}")),
                (false, true, format!("{coefficient}*{trace}^{power}{term}")),
                (true, false, format!("{coefficient}*{looped}^{power}{term}")),
                (false, false, format!("(T[y,y]+T[z,z])^{power}{term}")),
            ] {
                let settings = ContractSettings {
                    expand,
                    collect_chains: notation,
                    collect_traces: notation,
                    ..Default::default()
                };
                assert_eq!(
                    contract_completely(&source, settings),
                    parse(&value),
                    "expand={expand}, traces={notation}: {source}"
                );
            }
        }
    }
}

#[test]
fn a_partner_passes_dummies_that_a_term_does_not_close() {
    setup();
    // A(x) B(x) closes x in its own term while T(x,y) carries an outer x.
    // Contracting y beside the dot product A.B leaves both scopes apart.
    let source = "(A[x]*B[x]*p[y]+C[x]*D[x]*q[y])*T[x,y]+r[x]";
    let renamed = "(A[z]*B[z]*p[y]+C[w]*D[w]*q[y])*T[x,y]+r[x]";
    for (expand, value) in [
        (
            true,
            "spenso::g[@A,@B]*T[x,@p]+spenso::g[@C,@D]*T[x,@q]+r[x]",
        ),
        // Kept sums retain their alternatives, as they do without any reuse.
        (
            false,
            "(spenso::g[@A,@B]*p[y]+spenso::g[@C,@D]*q[y])*T[x,y]+r[x]",
        ),
    ] {
        let settings = ContractSettings {
            expand,
            ..Default::default()
        };
        let result = contract_completely(source, settings);
        assert_eq!(result, parse(value), "expand={expand}");
        assert_eq!(
            result,
            contract(renamed, settings).expression,
            "expand={expand}"
        );
    }
    // The self-loop S(x,x) closes x in its own term. Collected as the trace of
    // S, it no longer writes x, and contracting y leaves T(x,p) beside it.
    let trace = "spenso::trace(spenso::mink(4),spenso::cyclic(S(spenso::in,spenso::out)))";
    let value = parse(&format!("{trace}*T[x,@p]+c*T[x,@q]"));
    for expand in [true, false] {
        let settings = ContractSettings {
            expand,
            ..Default::default()
        };
        assert_eq!(
            contract_completely("(S[x,x]*p[y]+c*q[y])*T[x,y]", settings),
            value,
            "expand={expand}"
        );
    }
    // The ordered rewrite absorbs the partner T(x,y) into each term, unless
    // the term itself closes x: T would then write a third x into it. An x
    // that only nested sums close stays theirs, while the self-loop S(x,x)
    // closes x in the term itself and keeps the partner outside.
    for (source, value) in [
        (
            "(A[x]*B[x]*p[y]+C[x]*D[x]*q[y])*T[x,y]",
            "spenso::g[@A,@B]*T[x,@p]+spenso::g[@C,@D]*T[x,@q]",
        ),
        (
            "((U[x,z]*V[x,z]+c)*(W[x,w]*X[x,w]+d)*p[y]+q[y])*T[x,y]",
            "(U[x,z]*V[x,z]+c)*(W[x,w]*X[x,w]+d)*T[x,@p]+T[x,@q]",
        ),
        ("(S[x,x]*p[y]+c*q[y])*T[x,y]", "(S[x,x]*p[y]+c*q[y])*T[x,y]"),
    ] {
        assert_eq!(parse(source).schoonschip(), parse(value), "{source}");
    }
}

#[test]
fn an_outer_vector_does_not_absorb_an_index_closed_inside_a_sum() {
    setup();
    let expected = parse("(spenso::g[@p,@q]+spenso::g[@r,@s])*k[x]+t[x]");
    for expand in [true, false] {
        let settings = ContractSettings {
            expand,
            ..Default::default()
        };
        assert_eq!(
            contract_completely("(p[x]*q[x]+r[x]*s[x])*k[x]+t[x]", settings),
            expected,
            "expand={expand}"
        );
    }
    // The ordered rewrite, also the fallback of a declined factorized
    // contraction, passes an outer partner into a sum only through branch
    // ports. Here every branch closes the name, so k keeps its own index.
    assert_eq!(
        parse("(p[x]*q[x]+r[x]*s[x])*k[x]").schoonschip(),
        parse("(spenso::g[@p,@q]+spenso::g[@r,@s])*k[x]")
    );
}

#[test]
fn powers_of_contracted_products_keep_their_summed_index() {
    setup();
    // The two alpha-equivalent summands merge into 2 T(p,n) T(n,q). A power
    // of that product must not stand on each factor, which would lose the
    // sum over n; the oracle brackets the contracted product explicitly.
    let pair = "p[m]*T[m,n]*T[n,o]*q[o]+p[k]*T[k,l]*T[l,s]*q[s]";
    let bracketed = "spenso::bracket(p[m]*T[m,n]*T[n,o]*q[o])";
    // Chain notation names no dummy, so equal values compare literally. A
    // chain collected inside an explicit bracket keeps that bracket, which
    // around a single closed chain is notation only.
    let bracketed_chain = parse("spenso::bracket(spenso::chain(x__))").to_pattern();
    let chain = parse("spenso::chain(x__)").to_pattern();
    let chains = |tensor: &SymbolicTensor<PartialStructure>| {
        tensor
            .contract(ContractSettings::default())
            .unwrap()
            .expression
            .replace(&bracketed_chain)
            .with(&chain)
    };
    for (source, oracle) in [
        (format!("1/({pair})"), format!("{bracketed}^-1/2")),
        (format!("({pair})^2"), format!("4*{bracketed}^2")),
        (format!("({pair})^-2"), format!("{bracketed}^-2/4")),
        (format!("x+({pair})^-1"), format!("x+{bracketed}^-1/2")),
        (
            format!("({pair})^-1*r[a]"),
            format!("{bracketed}^-1/2*r[a]"),
        ),
    ] {
        for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
            let settings = ContractSettings {
                expand,
                collect_chains: notation,
                collect_traces: notation,
                ..Default::default()
            };
            let result = contract(&source, settings);
            assert_complete(&source, &result, settings);
            assert_eq!(
                chains(&result),
                chains(&contract(&oracle, settings)),
                "expand={expand}, chains={notation}: {source} -> {}",
                result.expression
            );
        }
    }
}

#[test]
fn exponents_contract_with_their_power() {
    setup();
    // An exponent is a scalar scope of its own. Its contractions cancel here,
    // which leaves no power at all, or contract beside those of the base.
    for (source, value) in [
        ("a^(p[x]*q[x]-p[y]*q[y])", "1"),
        ("a^(p[x]*q[x]-p[y]*q[y])*b+c", "b+c"),
        ("a^(p[x]*q[x])", "a^spenso::g[@p,@q]"),
        (
            "(p[x]*q[x])^(r[x]*s[x])",
            "spenso::g[@p,@q]^spenso::g[@r,@s]",
        ),
    ] {
        let value = parse(value);
        assert_eq!(parse(source).schoonschip(), value, "{source}");
        for expand in [true, false] {
            let settings = ContractSettings {
                expand,
                ..Default::default()
            };
            assert_eq!(
                contract_completely(source, settings),
                value,
                "expand={expand}: {source}"
            );
        }
    }
}

#[test]
fn ordered_self_loop_powers_reach_a_fixed_point() {
    setup();
    // A normalization callback keeps the contraction result outside the
    // intrinsic fast path, so bracket normalization runs on it immediately.
    tensor_symbol!("reuse::N", norm = |_, _| {});
    // Symbol order decides which index a metric keeps: it renames its first
    // index to its second. Register the dummies in a fixed order.
    let _ = parse("x*w*y*z");
    for (head, factorized) in [("T", true), ("N", false)] {
        let protected = parse(&format!("spenso::bracket({head}[y,y])^2"));
        // Each pass keeps the bracket of a self-loop under its power: the
        // square of the trace is not the sum over y of squares.
        let mut normalized = protected.clone();
        let mut contracted = protected.clone();
        for pass in 0..2 {
            normalized = BracketNormalizer::normalize(normalized.as_view());
            contracted = contracted.schoonschip();
            assert_eq!(normalized, protected, "{head}: normalization pass {pass}");
            assert_eq!(contracted, protected, "{head}: schoonschip pass {pass}");
        }
        // A coefficient leaves the bracket, while the self-loop keeps it.
        assert_eq!(
            BracketNormalizer::normalize(
                parse(&format!("spenso::bracket(2*a*{head}[y,y])^2")).as_view()
            ),
            parse(&format!("4*a^2*spenso::bracket({head}[y,y])^2"))
        );
        // Without a power the self-loop is atomic and leaves its bracket.
        assert_eq!(
            BracketNormalizer::normalize(
                parse(&format!("a*spenso::bracket({head}[y,y])")).as_view()
            ),
            parse(&format!("a*{head}[y,y]"))
        );
        // Both summands contract to a self-loop. The ordered rewrite merges
        // them into twice the bracketed trace when they keep the same dummy,
        // and keeps them in their sum otherwise. The factorized contraction
        // always merges them, while a callback takes the ordered fallback of
        // the contraction instead. Further ordered passes keep every form,
        // also beside a sibling that reuses the dummy y.
        let merged = format!("4*spenso::bracket({head}[y,y])^2");
        let settings = ContractSettings {
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        };
        for (second, ordered) in [
            ("w", merged.clone()),
            ("z", format!("({head}[y,y]+{head}[z,z])^2")),
        ] {
            let base =
                format!("(spenso::g[x,y]*{head}[x,y]+spenso::g[{second},y]*{head}[{second},y])^2");
            for (sibling, value) in [
                ("", ""),
                ("+m", "+m"),
                ("+p[y]*q[y]", "+spenso::g[@p,@q]"),
                ("*p[y]*q[y]", "*spenso::g[@p,@q]"),
            ] {
                let source = format!("{base}{sibling}");
                let contraction = if factorized { &merged } else { &ordered };
                let contraction = parse(&format!("{contraction}{value}"));
                let ordered = parse(&format!("{ordered}{value}"));
                let contracted = contract(&source, settings).expression;
                assert_eq!(contracted, contraction, "{source}: contraction");
                for (mut result, value) in [(parse(&source), ordered), (contracted, contraction)] {
                    for pass in 0..2 {
                        result = result.schoonschip();
                        assert_eq!(result, value, "{source}: schoonschip pass {pass}");
                        assert_eq!(
                            BracketNormalizer::normalize(result.as_view()),
                            value,
                            "{source}: normalization after pass {pass}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_colliding_sibling_keeps_the_trace_of_a_contracted_power() {
    setup();
    // The factor p(y) q(y) reuses the dummy y that the power base closes. The
    // result equals that of the renamed factor p(w) q(w).
    let base = "(spenso::g[x,y]*T[x,y]+spenso::g[z,y]*T[z,y])^2";
    for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
        let settings = ContractSettings {
            expand,
            collect_chains: notation,
            collect_traces: notation,
            ..Default::default()
        };
        for (source, renamed) in [
            (format!("{base}*p[y]*q[y]"), format!("{base}*p[w]*q[w]")),
            (format!("{base}*p[y]*q[y]+m"), format!("{base}*p[w]*q[w]+m")),
        ] {
            assert_eq!(
                contract_completely(&source, settings),
                contract(&renamed, settings).expression,
                "expand={expand}, traces={notation}: {source}"
            );
        }
    }
}

#[test]
fn scope_decisions_read_written_slots_without_inference() {
    setup();
    let counters = [
        &INFERENCE_CALLS,
        &INFERENCE_VISITS,
        &OCCURRENCE_FUNCTION_VISITS,
    ];
    let reset = || {
        for counter in counters {
            counter.with(|count| count.set(0));
        }
    };
    let observed = || counters.map(|counter| counter.with(Cell::get));
    // Power bases decide their bracket scope from their written slots alone.
    for (base, value) in [
        ("2*a*T[y,y]", "2*a*spenso::bracket(T[y,y])"),
        ("a*T[@p,x]*T[x,@q]", "a*spenso::bracket(T[@p,x]*T[x,@q])"),
        ("a*T[@p,x]^2", "a*spenso::bracket(T[@p,x]^2)"),
        ("a*T[@p,x]", "a*T[@p,x]"),
        ("a*(T[@p,x]*T[x,@q]+b)", "a*(T[@p,x]*T[x,@q]+b)"),
        ("a*spenso::bracket(T[y,y])^2", "a*spenso::bracket(T[y,y])^2"),
    ] {
        let base = parse(base);
        reset();
        let scoped = BracketNormalizer::power_base(base.clone());
        assert_eq!(observed(), [0; 3], "{base}");
        assert_eq!(scoped, parse(value), "{base}");
    }
    // So do the ordered rewrites that keep a partner or a metric replacement
    // out of a term which closes its index. Dot normalization of their
    // compact vectors follows in a separate pass.
    for (source, value) in [
        (
            "(A[x]*B[x]*p[y]+C[x]*D[x]*q[y])*T[x,y]",
            "spenso::g[@A,@B]*T[x,@p]+spenso::g[@C,@D]*T[x,@q]",
        ),
        ("(S[x,x]*p[y]+c*q[y])*T[x,y]", "(S[x,x]*p[y]+c*q[y])*T[x,y]"),
        (
            "spenso::g[x,y]*(p[x]*q[x]*p[y]+t[y])+k[x]",
            "spenso::g[@p,@q]*p[x]+t[x]+k[x]",
        ),
    ] {
        let source = parse(source);
        reset();
        let contracted = SlotContraction::new().run(source.as_view(), true, true);
        assert_eq!(observed(), [0; 3], "{source}");
        assert_eq!(contracted.schoonschip(), parse(value), "{source}");
    }
}

#[test]
fn wide_sums_of_independent_contractions_contract_linearly() {
    setup();
    // Each summand closes its own dummy, as an amplitude written term by term
    // does. Counting their uses before the tape must not merge one growing
    // record per summand.
    let terms = 2000;
    let source = (0..terms)
        .map(|term| format!("w({term})*p[x{term}]*q[x{term}]"))
        .collect::<Vec<_>>()
        .join("+");
    let source = format!("c*({source})*(b+r[y]*s[y])+m");
    let weights = (0..terms)
        .map(|term| format!("w({term})"))
        .collect::<Vec<_>>()
        .join("+");
    let value = parse(&format!(
        "c*({weights})*spenso::g[@p,@q]*(b+spenso::g[@r,@s])+m"
    ));
    let result = contract(&source, ContractSettings::default());
    assert_eq!(result.reduction_status(), ReductionStatus::Complete);
    assert!((&result.expression - &value).expand().is_zero());
}

#[test]
fn exponent_rewrites_keep_an_indexed_base_in_one_scope() {
    setup();
    // Opening only the exponent rebuilds the power. Rebuilt with an integer
    // exponent, an unscoped base would distribute it over p(x) q(x) and give
    // (p.p)(q.q) instead of (p.q)^2.
    for (source, value) in [
        (
            "(p[x]*q[x])^spenso::bracket(2)",
            "spenso::bracket(p[x]*q[x])^2",
        ),
        ("spenso::bracket(T[y,y])^2", "spenso::bracket(T[y,y])^2"),
        (
            "spenso::bracket(T[y,y])^spenso::bracket(2)",
            "spenso::bracket(T[y,y])^2",
        ),
        // A unit exponent leaves no power to scope.
        ("spenso::bracket(T[y,y])^spenso::bracket(1)", "T[y,y]"),
        ("(p[x]*q[x])^spenso::bracket(1)", "p[x]*q[x]"),
    ] {
        let value = parse(value);
        let normalized = BracketNormalizer::normalize(parse(source).as_view());
        assert_eq!(normalized, value, "{source}");
        assert_eq!(
            BracketNormalizer::normalize(normalized.as_view()),
            value,
            "{source}: second pass"
        );
    }
    // Dot normalization of an operand, here a metric square that becomes the
    // number 4, rebuilds the power as well. (A metric trace already becomes
    // a number when it is constructed, before any normalization.)
    let squared = "spenso::g(spenso::mink(4,a),spenso::mink(4,b))^2";
    for (source, value) in [
        (
            format!("(p[x]*q[x])^({squared})"),
            "spenso::bracket(p[x]*q[x])^4",
        ),
        (
            format!("(p[x]*q[x])^({squared})*a"),
            "spenso::bracket(p[x]*q[x])^4*a",
        ),
    ] {
        assert_eq!(
            DotNormalizer::run(parse(&source).as_view()),
            parse(value),
            "{source}"
        );
    }
    let value = parse("spenso::g[@p,@q]^4");
    for source in [
        format!("(p[x]*q[x])^({squared})"),
        "(p[x]*q[x])^spenso::bracket(4)".into(),
    ] {
        let mut result = parse(&source);
        for pass in 0..2 {
            result = result.schoonschip();
            assert_eq!(result, value, "{source}: schoonschip pass {pass}");
        }
    }
}

#[test]
fn a_partner_index_in_scalar_metadata_does_not_block_absorption() {
    setup();
    let metadata = symbol!("reuse::meta"; Scalar);
    assert!(SPENSO_TAG.is_scalar_metadata(metadata));
    // The metadata of the partner T writes x but has no port: the self-loop
    // S(x,x) does not capture it, and T contracts through y as it does with
    // a fresh metadata name.
    for name in ["x", "w"] {
        let partner = |slot: &str| format!("T(meta(spenso::mink(4,{name})),{slot})");
        let source = format!("(S[x,x]*p[y]+c*q[y])*{}", partner("spenso::mink(4,y)"));
        let value = parse(&format!(
            "S[x,x]*{}+c*{}",
            partner("p(spenso::mink(4))"),
            partner("q(spenso::mink(4))")
        ));
        let mut result = parse(&source);
        for pass in 0..2 {
            result = result.schoonschip();
            assert_eq!(result, value, "{source}: schoonschip pass {pass}");
        }
    }
}

#[test]
fn an_exponent_contracting_to_one_leaves_no_bracket() {
    setup();
    // Symbol order decides which index a metric keeps.
    let _ = parse("x*y*u*v");
    let source = "(spenso::g[x,y]*T[x,y])^(1+p[u]*q[u]-p[v]*q[v])";
    let value = parse("T[y,y]");
    let mut result = parse(source);
    for pass in 0..2 {
        result = result.schoonschip();
        assert_eq!(result, value, "schoonschip pass {pass}");
    }
    for expand in [true, false] {
        let settings = ContractSettings {
            expand,
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        };
        assert_eq!(
            contract_completely(source, settings),
            value,
            "expand={expand}"
        );
    }
}

#[test]
fn a_unit_exponent_keeps_a_closed_base_apart_from_its_siblings() {
    setup();
    // Symbol order decides which index a metric keeps.
    let _ = parse("x*y*u*v*w");
    let exponent = "(1+p[u]*q[u]-p[v]*q[v])";
    // The power base closes y, which the sibling k(y) uses as well. Without
    // its power, the trace joins the flat product with a fresh dummy: its
    // value is the trace times k(y), as for the renamed dummy w, never
    // T(k, y).
    let source = format!("(spenso::g[x,y]*T[x,y])^{exponent}*k[y]");
    let renamed = format!("(spenso::g[x,w]*T[x,w])^{exponent}*k[y]");
    let value = parse("T[w,w]*k[y]");
    assert_eq!(parse(&renamed).schoonschip(), value, "{renamed}");
    let mut result = parse(&source).schoonschip();
    assert_eq!(rename_fresh(&result, &["w"]), value, "{source}");
    assert_freshened(&source, &source, &result, Schoonschip::schoonschip);
    // A second call keeps the fresh dummy.
    result = result.schoonschip();
    assert_eq!(
        rename_fresh(&result, &["w"]),
        value,
        "{source}: second pass"
    );
    for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
        let settings = ContractSettings {
            expand,
            collect_chains: notation,
            collect_traces: notation,
            ..Default::default()
        };
        let contracted = contract_completely(&source, settings);
        let context = format!("expand={expand}, traces={notation}: {source}");
        assert!(
            !contracted.contains_symbol(SPENSO_TAG.bracket),
            "{context} -> {contracted}"
        );
        assert_eq!(
            rename_fresh(&contracted, &["w"]),
            contract(&renamed, settings).expression,
            "{context}"
        );
    }
    // Alone, or beside a sibling that does not use y, the trace keeps its
    // dummy and leaves its bracket in the same pass.
    for (source, value) in [
        (format!("(spenso::g[x,y]*T[x,y])^{exponent}"), "T[y,y]"),
        (
            format!("(spenso::g[x,y]*T[x,y])^{exponent}*k[u]"),
            "T[y,y]*k[u]",
        ),
    ] {
        assert_eq!(parse(&source).schoonschip(), parse(value), "{source}");
    }
}

#[test]
fn reopened_siblings_freshen_dummies_against_each_other() {
    setup();
    // Symbol order decides which index a metric keeps.
    let _ = parse("x*y*u*v*w");
    let exponent = "(1+p[u]*q[u]-p[v]*q[v])";
    // Both power bases close y. The factor freshened first keeps y apart
    // from the other, which then collides with no sibling and keeps y.
    let factor =
        |head: &str, dummy: &str| format!("(spenso::g[x,{dummy}]*{head}[x,{dummy}])^{exponent}");
    let source = format!("{}*{}", factor("T", "y"), factor("S", "y"));
    let oracles = [
        format!("{}*{}", factor("T", "w"), factor("S", "y")),
        format!("{}*{}", factor("T", "y"), factor("S", "w")),
    ];
    let values = oracles.each_ref().map(|oracle| parse(oracle).schoonschip());
    assert_eq!(values, [parse("T[w,w]*S[y,y]"), parse("T[y,y]*S[w,w]")]);
    let result = parse(&source).schoonschip();
    assert!(
        values.contains(&rename_fresh(&result, &["w"])),
        "{source} -> {result}"
    );
    assert_freshened(&source, &source, &result, Schoonschip::schoonschip);
    for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
        let settings = ContractSettings {
            expand,
            collect_chains: notation,
            collect_traces: notation,
            ..Default::default()
        };
        let contracted = contract_completely(&source, settings);
        let values = oracles
            .each_ref()
            .map(|oracle| contract(oracle, settings).expression);
        assert!(
            values.contains(&rename_fresh(&contracted, &["w"])),
            "expand={expand}, traces={notation}: {source} -> {contracted}"
        );
    }
}

#[test]
fn an_exponent_cancelling_over_passes_reaches_a_fixed_point() {
    setup();
    // Symbol order decides which index a metric keeps.
    let _ = parse("x*y*u*v*m*w");
    // The first pass contracts the outer vector pairs of the exponent, the
    // second cancels it to one. One call reaches the fixed point.
    let exponent = "(1+(a+p[u]*q[u])*r[m]*s[m]-(a+p[v]*q[v])*r[m]*s[m])";
    for (sibling, value) in [("", "T[y,y]"), ("*k[y]", "T[w,w]*k[y]")] {
        let source = format!("(spenso::g[x,y]*T[x,y])^{exponent}{sibling}");
        let result = parse(&source).schoonschip();
        assert_eq!(rename_fresh(&result, &["w"]), parse(value), "{source}");
        assert_freshened(&source, &source, &result, Schoonschip::schoonschip);
    }
}

#[test]
fn a_unit_exponent_bracket_keeps_a_closed_product_apart_from_its_siblings() {
    setup();
    // The base sums over a fresh dummy apart from k(y): (p.q) k(y), not
    // (p.k) q(y).
    let source = "(p[y]*q[y])^spenso::bracket(1)*k[y]";
    let normalized = BracketNormalizer::normalize(parse(source).as_view());
    assert_eq!(
        rename_fresh(&normalized, &["w"]),
        parse("p[w]*q[w]*k[y]"),
        "{source}"
    );
    assert_freshened(source, "p[w]*q[w]*k[y]", &normalized, |value| {
        BracketNormalizer::normalize(value.as_view())
    });
    let value = parse("spenso::g[@p,@q]*k[y]");
    let mut result = parse(source);
    for pass in 0..2 {
        result = result.schoonschip();
        assert_eq!(result, value, "schoonschip pass {pass}");
    }
    // A bracket opens beside a sibling, which keeps its dummy, and freshens
    // the closed index that the sibling uses.
    for (source, value) in [
        ("spenso::bracket(T[y,y])*k[y]", "T[w,w]*k[y]"),
        ("spenso::bracket(T[y,y])*k[z]", "T[y,y]*k[z]"),
        ("spenso::bracket(T[y,y])", "T[y,y]"),
    ] {
        let normalized = BracketNormalizer::normalize(parse(source).as_view());
        assert_eq!(rename_fresh(&normalized, &["w"]), parse(value), "{source}");
        assert_freshened(source, value, &normalized, |value| {
            BracketNormalizer::normalize(value.as_view())
        });
    }
}

#[test]
fn a_collapsing_sum_keeps_a_closed_dummy_apart_from_its_siblings() {
    setup();
    // Symbol order decides which index a metric keeps: both summands keep y.
    let _ = parse("x*w*y*z");
    // Each summand closes y, and the sum collapses to 2 T(y, y) beside the
    // sibling k(y). That sum is the trace times k(y), as for the renamed
    // dummy z, never 2 T(k, y).
    let sum = |dummy: &str| {
        format!("(spenso::g[x,{dummy}]*T[x,{dummy}]+spenso::g[w,{dummy}]*T[w,{dummy}])")
    };
    let source = format!("{}*k[y]", sum("y"));
    let renamed = format!("{}*k[y]", sum("z"));
    let value = parse("2*T[z,z]*k[y]");
    assert_eq!(parse(&renamed).schoonschip(), value, "{renamed}");
    let mut result = parse(&source);
    for pass in 0..2 {
        result = result.schoonschip();
        assert_eq!(
            rename_fresh(&result, &["z"]),
            value,
            "{source}: schoonschip pass {pass}"
        );
        assert_freshened(&source, &source, &result, Schoonschip::schoonschip);
    }
    for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
        let settings = ContractSettings {
            expand,
            collect_chains: notation,
            collect_traces: notation,
            ..Default::default()
        };
        let contracted = contract_completely(&source, settings);
        let context = format!("expand={expand}, traces={notation}: {source}");
        assert!(
            !contracted.contains_symbol(SPENSO_TAG.bracket),
            "{context} -> {contracted}"
        );
        assert_eq!(
            rename_fresh(&contracted, &["z"]),
            contract(&renamed, settings).expression,
            "{context}"
        );
    }
    // Alone, the collapsed sum keeps its dummy and leaves no bracket.
    let source = sum("y");
    let value = parse("2*T[y,y]");
    let mut result = parse(&source);
    for pass in 0..2 {
        result = result.schoonschip();
        assert_eq!(result, value, "{source}: schoonschip pass {pass}");
    }
    for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
        let settings = ContractSettings {
            expand,
            collect_chains: notation,
            collect_traces: notation,
            ..Default::default()
        };
        let contracted = contract_completely(&source, settings);
        assert!(
            !contracted.contains_symbol(SPENSO_TAG.bracket),
            "expand={expand}, traces={notation}: {source} -> {contracted}"
        );
        assert_eq!(
            contracted,
            contract("2*T[y,y]", settings).expression,
            "expand={expand}, traces={notation}: {source}"
        );
    }
}

#[test]
fn a_freshened_lorentz_pair_keeps_a_color_port_of_the_same_name() {
    setup();
    // Symbol order decides which index a metric keeps: both summands keep y.
    let _ = parse("x*w*y*z");
    // Each summand closes the Lorentz pair y and leaves the color port y
    // open. The sum collapses to 2 T(y, y, c(y)) beside k(y): freshening the
    // Lorentz pair renames its two slots alone, in the expression and in the
    // port witness retained for that leaf, as for the renamed Lorentz pair z.
    let color = "spenso::cof(3,y)";
    let sum = |dummy: &str| {
        let term = |lorentz: &str| {
            format!(
                "spenso::g[{lorentz},{dummy}]*T(spenso::mink(4,{lorentz}),spenso::mink(4,{dummy}),{color})"
            )
        };
        format!("({}+{})", term("x"), term("w"))
    };
    let source = format!("{}*k[y]", sum("y"));
    let renamed = format!("{}*k[y]", sum("z"));
    let value = parse(&format!(
        "2*T(spenso::mink(4,z),spenso::mink(4,z),{color})*k[y]"
    ));
    let color = parse(color);
    assert_eq!(parse(&renamed).schoonschip(), value, "{renamed}");
    assert_eq!(rename_fresh(&parse(&source).schoonschip(), &["z"]), value);
    let interface = SymbolicTensor::infer(parse(&source)).unwrap().structure;
    for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
        let settings = ContractSettings {
            expand,
            collect_chains: notation,
            collect_traces: notation,
            ..Default::default()
        };
        let context = format!("expand={expand}, traces={notation}: {source}");
        let result = contract(&source, settings);
        assert_eq!(
            rename_fresh(&result.expression, &["z"]),
            contract(&renamed, settings).expression,
            "{context}"
        );
        // The retained interface keeps the open color port y.
        assert_eq!(result.structure, interface, "{context}");
        // The retained port witness of the freshened leaf keeps its color
        // port as written, beside the renamed Lorentz pair.
        let mut witnessed = false;
        result.expression.visitor(&mut |node| {
            if let AtomView::Fun(function) = node
                && function.get_symbol() == symbol!("reuse::T")
            {
                if let Some((_, ports)) = result.proofs.leaf_interfaces.fact(node) {
                    witnessed = true;
                    assert_eq!(
                        ports.iter().filter(|&port| port == &color).count(),
                        1,
                        "{context}: {node} -> {ports:?}"
                    );
                }
                return false;
            }
            true
        });
        assert!(notation || witnessed, "{context}: {}", result.expression);
        assert_complete(&source, &result, settings);
    }
}

#[test]
fn a_collapsing_sum_connected_to_a_sibling_keeps_its_closed_dummy_apart() {
    setup();
    // Symbol order decides which index a metric keeps: both summands keep y.
    let _ = parse("x*w*y*z");
    // The sum shares the port i with q(i), so both form one component. It
    // collapses to 2 T(y, y) p(i) beside the separate component k(y): the
    // result is the trace times k(y), as for the renamed dummy z.
    let sum = |dummy: &str| {
        format!("(spenso::g[x,{dummy}]*T[x,{dummy}]*p[i]+spenso::g[w,{dummy}]*T[w,{dummy}]*p[i])")
    };
    // Beside the open k(y), alone or with a further term s(y) of that port.
    for (sibling, value) in [
        ("q[i]*k[y]", "2*T[z,z]*spenso::g[@p,@q]*k[y]"),
        ("q[i]*k[y]+s[y]", "2*T[z,z]*spenso::g[@p,@q]*k[y]+s[y]"),
    ] {
        let source = format!("{}*{sibling}", sum("y"));
        let renamed = format!("{}*{sibling}", sum("z"));
        let value = parse(value);
        assert_eq!(parse(&renamed).schoonschip(), value, "{renamed}");
        let mut result = parse(&source);
        for pass in 0..2 {
            result = result.schoonschip();
            assert_eq!(
                rename_fresh(&result, &["z"]),
                value,
                "{source}: schoonschip pass {pass}"
            );
            assert_freshened(&source, &source, &result, Schoonschip::schoonschip);
        }
        for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
            let settings = ContractSettings {
                expand,
                collect_chains: notation,
                collect_traces: notation,
                ..Default::default()
            };
            let contracted = contract_completely(&source, settings);
            let context = format!("expand={expand}, traces={notation}: {source}");
            assert!(
                !contracted.contains_symbol(SPENSO_TAG.bracket),
                "{context} -> {contracted}"
            );
            assert_eq!(
                rename_fresh(&contracted, &["z"]),
                contract(&renamed, settings).expression,
                "{context}"
            );
        }
    }
}

#[test]
fn a_sum_collapsing_under_dot_normalization_keeps_its_closed_dummy_apart() {
    setup();
    // Both p(x)^2 and p(z)^2 normalize to p.p, so the sum collapses to
    // 2 T(y, y) p.p before any contraction. Beside k(y) that is the trace
    // times k(y), as for the renamed dummy w, never 2 T(k, y) p.p.
    let sum = |dummy: &str| format!("(T[{dummy},{dummy}]*p[x]^2+T[{dummy},{dummy}]*p[z]^2)");
    let source = format!("{}*k[y]", sum("y"));
    let renamed = format!("{}*k[y]", sum("w"));
    let value = parse("2*T[w,w]*spenso::g[@p,@p]*k[y]");
    assert_eq!(parse(&renamed).schoonschip(), value, "{renamed}");
    let mut result = parse(&source);
    for pass in 0..2 {
        result = result.schoonschip();
        assert_eq!(
            rename_fresh(&result, &["w"]),
            value,
            "{source}: schoonschip pass {pass}"
        );
        assert_freshened(&source, &source, &result, Schoonschip::schoonschip);
    }
    for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
        let settings = ContractSettings {
            expand,
            collect_chains: notation,
            collect_traces: notation,
            ..Default::default()
        };
        let contracted = contract_completely(&source, settings);
        let context = format!("expand={expand}, traces={notation}: {source}");
        assert!(
            !contracted.contains_symbol(SPENSO_TAG.bracket),
            "{context} -> {contracted}"
        );
        assert_eq!(
            rename_fresh(&contracted, &["w"]),
            contract(&renamed, settings).expression,
            "{context}"
        );
    }
    // Alone, the collapsed sum keeps its dummy and leaves no bracket.
    let source = sum("y");
    let value = parse("2*T[y,y]*spenso::g[@p,@p]");
    let mut result = parse(&source);
    for pass in 0..2 {
        result = result.schoonschip();
        assert_eq!(result, value, "{source}: schoonschip pass {pass}");
    }
    for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
        let settings = ContractSettings {
            expand,
            collect_chains: notation,
            collect_traces: notation,
            ..Default::default()
        };
        let contracted = contract_completely(&source, settings);
        assert!(
            !contracted.contains_symbol(SPENSO_TAG.bracket),
            "expand={expand}, traces={notation}: {source} -> {contracted}"
        );
        assert_eq!(
            contracted,
            contract(&value.to_canonical_string(), settings).expression,
            "expand={expand}, traces={notation}: {source}"
        );
    }
}

#[test]
fn freshening_a_named_index_replays_no_callback_and_keeps_its_witness() {
    setup();
    let calls = Arc::new(AtomicUsize::new(0));
    let observed = Arc::clone(&calls);
    // A named index whose callback counts every construction. Its local zero
    // is written out, as label(7, 0), which the index identity spells label(7).
    let _ = symbol!(
        "reuse::label",
        norm = move |_, _| {
            observed.fetch_add(1, Ordering::Relaxed);
        },
        tags = [SPENSO_TAG.index.clone()]
    );
    // Symbol order decides which index a metric keeps: both summands keep y.
    let _ = parse("x*w*z");
    let y = "spenso::mink(4,label(7,0))";
    let sum = |dummy: &str| {
        let term = |lorentz: &str| {
            format!(
                "spenso::g(spenso::mink(4,{lorentz}),{dummy})*T(spenso::mink(4,{lorentz}),{dummy})"
            )
        };
        format!("({}+{})", term("x"), term("w"))
    };
    let source = format!("{}*k({y})", sum(y));
    let renamed = format!("{}*k({y})", sum("spenso::mink(4,z)"));
    for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
        let settings = ContractSettings {
            expand,
            collect_chains: notation,
            collect_traces: notation,
            ..Default::default()
        };
        let context = format!("expand={expand}, traces={notation}: {source}");
        // Neither the renamed oracle, which freshens nothing, nor the source
        // constructs the named index anew: dummy reservation and freshening
        // keep its written spelling instead of serializing its identity.
        let oracle_tensor = SymbolicTensor::infer(parse(&renamed)).unwrap();
        calls.store(0, Ordering::Relaxed);
        let oracle = oracle_tensor.contract(settings).unwrap().expression;
        assert_eq!(
            calls.load(Ordering::Relaxed),
            0,
            "{context}: oracle contraction replayed index callbacks"
        );
        let tensor = SymbolicTensor::infer(parse(&source)).unwrap();
        calls.store(0, Ordering::Relaxed);
        let result = tensor.contract(settings).unwrap();
        assert_eq!(
            calls.load(Ordering::Relaxed),
            0,
            "{context}: freshening replayed index callbacks"
        );
        assert_eq!(
            rename_fresh(&result.expression, &["z"]),
            oracle,
            "{context}"
        );
        // The freshened leaf keeps the port witness of its source leaf.
        let mut witnessed = false;
        result.expression.visitor(&mut |node| {
            if let AtomView::Fun(function) = node
                && function.get_symbol() == symbol!("reuse::T")
            {
                witnessed |= result.proofs.leaf_interfaces.fact(node).is_some();
                return false;
            }
            true
        });
        assert!(notation || witnessed, "{context}: {}", result.expression);
        assert_complete(&source, &result, settings);
    }
}

#[test]
fn a_freshened_leaf_permuted_by_its_symmetry_keeps_its_permuted_witness() {
    setup();
    let symmetric = tensor_symbol!("reuse::Sym"; Symmetric);
    let antisymmetric = tensor_symbol!("reuse::Asym"; Antisymmetric);
    // Symbol order decides which index a metric keeps: both summands keep y.
    // The open index a sorts after y but before the renamed z and any fresh
    // dummy, so the symmetry normalizer moves it in front of either.
    let _ = parse("x*w*y*a*b*z");
    let a = parse("spenso::mink(4,a)");
    for (head, term) in [
        // T(y, y, a) freshens to T(d, d, a), which sorts to T(a, d, d).
        (symmetric, "spenso::g[{l},{d}]*Sym[{l},{d},a]"),
        // A(y, a) freshens to A(d, a), which sorts to -A(a, d).
        (antisymmetric, "spenso::g[{l},{d}]*Asym[{l},a]*X[{d},b]"),
    ] {
        let sum = |dummy: &str| {
            let term = |lorentz: &str| term.replace("{l}", lorentz).replace("{d}", dummy);
            format!("({}+{})", term("x"), term("w"))
        };
        let source = format!("{}*k[y]", sum("y"));
        let renamed = format!("{}*k[y]", sum("z"));
        for (expand, notation) in [(true, true), (true, false), (false, true), (false, false)] {
            let settings = ContractSettings {
                expand,
                collect_chains: notation,
                collect_traces: notation,
                ..Default::default()
            };
            let context = format!("expand={expand}, traces={notation}: {source}");
            let result = contract(&source, settings);
            assert_eq!(
                rename_fresh(&result.expression, &["z"]),
                contract(&renamed, settings).expression,
                "{context}"
            );
            assert_complete(&source, &result, settings);
            if notation {
                // The freshened leaf closes into a trace of in/out ports.
                continue;
            }
            // The freshened leaf is permuted, and its retained witness lists
            // its ports in their permuted order.
            let mut witnessed = false;
            result.expression.visitor(&mut |node| {
                if let AtomView::Fun(function) = node
                    && function.get_symbol() == head
                {
                    assert_eq!(
                        function.iter().next(),
                        Some(a.as_view()),
                        "{context}: {node} is not permuted"
                    );
                    if let Some((positive, ports)) = result.proofs.leaf_interfaces.fact(node) {
                        witnessed = true;
                        assert!(positive, "{context}: {node}");
                        assert!(
                            function.iter().eq(ports.iter().map(Atom::as_view)),
                            "{context}: {node} -> {ports:?}"
                        );
                    }
                    return false;
                }
                true
            });
            assert!(witnessed, "{context}: {}", result.expression);
        }
    }
}
