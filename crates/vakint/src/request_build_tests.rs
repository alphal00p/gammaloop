//! The request build's one-pass replacements of pattern walks give the same
//! atoms as the pattern walks: the top-level topology grouping of
//! `split_integrals`, the vector identification of a numerator, and the
//! numerator substitutions `k(i, idx___) -> image` of a matched integral.

use super::*;

fn parsed(text: &str) -> Atom {
    vk_parse!(text).unwrap()
}

/// The former grouping of `split_integrals`: the topologies the pattern
/// `topo(props_)` finds anywhere, then `group_by_topology`, else
/// `coefficient_list`.
fn grouped_by_pattern(input: AtomView) -> Vec<(Atom, Atom)> {
    let topology = function!(S.topo, S.props_).to_pattern();
    let vars = input
        .pattern_match(&topology, None, None)
        .map(|m| function!(S.topo, m.get(&S.props_).unwrap()))
        .collect::<std::collections::BTreeSet<_>>();
    let vars = vars.iter().collect::<Vec<_>>();
    VakintExpression::group_by_topology(input, &vars)
        .unwrap_or_else(|| input.coefficient_list::<i8>(&vars))
}

fn topology(i: usize) -> String {
    format!(
        "topo(prop({i},edge(0,1),k(1),0,1)*prop({},edge(1,0),k(1)+p(1),0,1))",
        i + 10
    )
}

/// Record shapes: the one-pass grouping equals the pattern grouping (keys,
/// order, sums, a cancelling topology dropped, a bare topology, a product
/// whose sum factor is large).
#[test]
fn top_level_topology_grouping_equals_the_pattern_grouping() {
    Vakint::initialize_vakint_symbols();
    let t = topology;
    let mut terms = vec![t(3), format!("-2*a*{}", t(1))];
    for j in 0..40 {
        terms.push(format!(
            "(a+{j}*b)*dot(k(1),p(1))^{}*{}",
            j % 3,
            t(1 + j % 3)
        ));
        terms.push(format!("{j}*ep^{}*(c+a^2)*{}", j % 4, t(2)));
    }
    terms.push(format!("x*{}", t(4)));
    terms.push(format!("-x*{}", t(4)));
    let inputs = [
        parsed(&terms.join("+")),
        parsed(&t(5)),
        parsed(&format!("(a+b*dot(k(1),k(2))+dot(k(2),p(1))^2)*c*{}", t(6))),
        parsed(&format!("(x+y)*{}-x*{}-y*{}+z*{}", t(7), t(7), t(7), t(8))),
    ];
    for input in &inputs {
        let one_pass =
            VakintExpression::group_by_top_level_topology(input.as_view()).expect("record shape");
        assert_eq!(one_pass, grouped_by_pattern(input.as_view()), "{input}");
    }
    assert_eq!(
        VakintExpression::group_by_top_level_topology(inputs[0].as_view())
            .unwrap()
            .len(),
        3
    );
}

/// Every other shape is declined (the caller takes the pattern walk, which
/// also produces the errors): a power of a topology, two topologies in one
/// term, a topology inside a sum factor, a term without a topology, a
/// topology of two arguments, a topology inside a topology.
#[test]
fn top_level_topology_grouping_declines_other_shapes() {
    Vakint::initialize_vakint_symbols();
    let t = topology;
    for declined in [
        format!("a*{}^2", t(1)),
        format!("a*{}*{}", t(1), t(2)),
        format!("(a+{})*b", t(1)),
        format!("a+{}", t(1)),
        "a*topo(x,y)".to_owned(),
        "a*topo(b*topo(x))".to_owned(),
        "a*b".to_owned(),
    ] {
        let input = parsed(&declined);
        assert!(
            VakintExpression::group_by_top_level_topology(input.as_view()).is_none(),
            "{declined}"
        );
    }
}

/// `split_integrals` gives the same terms through either grouping.
#[test]
fn split_integrals_is_unchanged() {
    Vakint::initialize_vakint_symbols();
    let t = topology;
    let input = parsed(&format!(
        "(a+b*dot(k(1),k(2)))*k(1,mu)*p(1,mu)*{}+3*dot(k(1),p(1))^2*{}+c*{}",
        t(1),
        t(2),
        t(1)
    ));
    let terms = VakintExpression::split_integrals(input.as_view()).unwrap();
    let reference = grouped_by_pattern(input.as_view());
    assert_eq!(terms.len(), reference.len());
    for (term, (integral, numerator)) in terms.iter().zip(&reference) {
        assert_eq!(&term.integral, integral);
        assert_eq!(&term.numerator, numerator);
        let mut walk = term.vectors.clone();
        let mut pattern =
            VakintTerm::identify_vectors_in_numerator_by_pattern(numerator.as_view()).unwrap();
        walk.sort();
        pattern.sort();
        assert_eq!(walk, pattern);
    }
}

/// The vector walk finds exactly the vectors of the pattern match: indexed
/// loop and external momenta anywhere (powers, function arguments, nested
/// indices), not the bare ones, not other two-argument functions.
#[test]
fn vector_walk_equals_the_pattern_match() {
    Vakint::initialize_vakint_symbols();
    for text in [
        "dot(k(1),k(2))*k(3,mu)*p(1,nu)",
        "f(2,x)*k(4,g(a,b))^2+k(5)+p(2,mink(4,7))*dot(p(1),k(1))+g(1,2)",
        "(a+k(1,mu)*k(1,mu))^3*h(k(2,nu),p(3,nu))+k(7,k(8,rho))",
        "dot(k(1),k(2))^2+dot(k(1),p(1))*(c+d)",
        "k(1,2)+p(3,4)+k(x,mu)",
        "1",
    ] {
        let numerator = parsed(text);
        let mut walk = VakintTerm::identify_vectors_in_numerator(numerator.as_view()).unwrap();
        let mut pattern =
            VakintTerm::identify_vectors_in_numerator_by_pattern(numerator.as_view()).unwrap();
        walk.sort();
        pattern.sort();
        assert_eq!(walk, pattern, "{text}");
    }
}

/// `replace_multiple` of the rules as patterns (the former substitution).
fn replaced_by_patterns(numerator: &Atom, rules: &[(Atom, Atom)]) -> Atom {
    numerator.replace_multiple(
        rules
            .iter()
            .map(|(source, target)| {
                Replacement::new(source.clone().to_pattern(), target.as_view().to_pattern())
            })
            .collect::<Vec<_>>()
            .as_slice(),
    )
}

fn rule(source: &str, target: &str) -> (Atom, Atom) {
    (parsed(source), parsed(target))
}

/// A five-loop-like numerator: many terms whose factors repeat a few small
/// sums of dot products (the shape after the map to vakint's notation),
/// indexed momenta, powers and nested sums.
fn numerator() -> Atom {
    let sums = [
        "(dot(k(1),k(2))+2*dot(k(1),p(1))-dot(k(2),k(2)))",
        "(dot(k(3),k(3))-dot(k(1),k(3))+dot(p(1),p(1)))",
        "(dot(k(2),p(1))+3/2*dot(k(3),k(1)))",
        "dot(k(1),k(1))",
    ];
    let mut terms = Vec::new();
    for j in 0..60 {
        terms.push(format!(
            "({j}+d*{}-d^2)*{}^{}*{}*{}",
            j % 7,
            sums[j % 4],
            1 + j % 3,
            sums[(j + 1) % 4],
            sums[(j / 4) % 4]
        ));
    }
    terms.push("k(1,mu)*k(2,mu)*(a+dot(k(1),p(1)))".to_owned());
    terms.push("f(k(3),g(k(1,nu),p(1,nu)))^2".to_owned());
    terms.push("q(1,2,mu)*q(1,3)".to_owned());
    parsed(&format!("x*({})", terms.join("+")))
}

/// The matchers' rule shapes: the one-pass substitution gives the atom of
/// `replace_multiple` (relabelling, a partial set, identities, mixed,
/// literal arguments beyond the first, a numerator with no head at all).
#[test]
fn index_tail_substitution_equals_replace_multiple() {
    Vakint::initialize_vakint_symbols();
    let numerator = numerator();
    let rule_sets = vec![
        vec![
            rule("k(1,idx___)", "k(2,idx___)+p(1,idx___)"),
            rule("k(2,idx___)", "-k(1,idx___)+k(3,idx___)"),
            rule("k(3,idx___)", "k(1,idx___)-p(1,idx___)"),
        ],
        vec![rule("k(2,idx___)", "k(3,idx___)")],
        vec![
            rule("k(1,idx___)", "k(1,idx___)"),
            rule("k(2,idx___)", "k(2,idx___)"),
            rule("k(3,idx___)", "k(3,idx___)"),
        ],
        vec![
            rule("k(1,idx___)", "k(1,idx___)"),
            rule("k(3,idx___)", "-k(3,idx___)-2*p(1,idx___)"),
        ],
        vec![rule("q(1,2,idx___)", "q(5,idx___)*r(idx___)+s")],
        vec![rule("u(1,idx___)", "u(2,idx___)")],
        vec![],
    ];
    for rules in &rule_sets {
        let direct = replace_index_tail_heads(numerator.as_view(), rules).expect("rule shape");
        assert_eq!(direct, replaced_by_patterns(&numerator, rules), "{rules:?}");
    }
}

/// Every other rule shape is declined: two sources of one symbol whose
/// literal arguments overlap, a symmetric or linear head, a wildcard among
/// the literal arguments, no tail wildcard, the tail wildcard outside a
/// function argument in the target, another wildcard in the target.
#[test]
fn index_tail_substitution_declines_other_shapes() {
    Vakint::initialize_vakint_symbols();
    let numerator = numerator();
    for rules in [
        vec![
            rule("k(1,idx___)", "k(2,idx___)"),
            rule("k(1,2,idx___)", "k(3,idx___)"),
        ],
        vec![rule("dot(k(1),idx___)", "dot(k(2),idx___)")],
        vec![rule("k(n_,idx___)", "k(2,idx___)")],
        vec![rule("k(1)", "k(2)")],
        vec![rule("k(1,idx___)", "k(2)*idx___")],
        vec![rule("k(1,idx___)", "k(n_,idx___)")],
    ] {
        assert!(
            replace_index_tail_heads(numerator.as_view(), &rules).is_none(),
            "{rules:?}"
        );
    }
}

/// The former admission walk of `p_integral::admit_numerator` (every scalar
/// product inspected at every occurrence, after the same dot-notation
/// conversion of indexed vectors), as a summary: the error text, or `scalar`
/// / `tensor: <detail>`.
fn admitted_by_former_walk(numerator: &Atom, external: &Atom) -> String {
    let numerator = if Vakint::has_indexed_vectors(numerator.as_view()) {
        Vakint::convert_to_dot_notation(numerator.as_view())
    } else {
        numerator.clone()
    };
    let mut tensor = None;
    let mut malformed = None;
    let mut non_finite = None;
    numerator.visitor(&mut |view| {
        if malformed.is_some() {
            return false;
        }
        if p_integral::reciprocal::non_finite_number(view) {
            non_finite = Some(view.to_owned());
            return false;
        }
        let AtomView::Fun(function) = view else {
            return true;
        };
        if function.get_symbol() == S.dot {
            view.visitor(&mut |part| {
                if non_finite.is_none() && p_integral::reciprocal::non_finite_number(part) {
                    non_finite = Some(part.to_owned());
                }
                non_finite.is_none()
            });
            if non_finite.is_some() {
                return false;
            }
            if tensor.is_none() && view.contains_symbol(S.k) {
                let mut foreign = None;
                view.visitor(&mut |part| {
                    if let AtomView::Fun(vector) = part
                        && vector.get_symbol() == S.p
                        && part != external.as_view()
                    {
                        foreign = Some(part.to_owned());
                    }
                    foreign.is_none()
                });
                if let Some(foreign) = foreign {
                    tensor = Some(format!(
                        "a loop momentum is contracted with {foreign} in {view}"
                    ));
                }
            }
            return false;
        }
        if function.get_symbol() == S.k {
            if function.get_nargs() == 1 {
                malformed = Some(format!("loop momentum {view} outside a scalar product"));
            } else if tensor.is_none() {
                tensor = Some(format!("open loop index in {view}"));
            }
            return false;
        }
        true
    });
    if let Some(number) = non_finite {
        return p_integral::reciprocal::non_finite("a p-integral term", &number).to_string();
    }
    if let Some(detail) = malformed {
        return VakintError::InvalidNumerator(format!(
            "p-integral: tensor p-integrals are not supported yet: {detail}"
        ))
        .to_string();
    }
    match tensor {
        Some(detail) => format!("tensor: {detail}"),
        None => "scalar".to_owned(),
    }
}

/// The admission with each distinct scalar product inspected once gives the
/// former walk's outcome: scalar numerators with repeated products, loop
/// momenta contracted with other external momenta (the first one named),
/// open loop indices, a loop momentum outside a product.
#[test]
fn admission_with_inspected_products_equals_the_former_walk() {
    Vakint::initialize_vakint_symbols();
    let external = parsed("p(1)");
    for text in [
        "(dot(k(1),k(2))^2+3*dot(k(1),p(1)))*(a+dot(k(1),k(2)))+dot(k(1),k(2))*dot(p(1),p(1))",
        "dot(k(1),p(2))*dot(k(2),p(1))+dot(k(1),p(2))^2",
        "dot(k(1),p(2))+dot(k(3),p(3))*dot(k(1),p(2))",
        "dot(p(2),p(3))*dot(k(1),k(1))+dot(p(2),p(3))",
        "k(1,mu)*p(1,mu)+dot(k(1),p(2))",
        "x*k(1)+dot(k(1),k(1))",
        "dot(k(1),k(1)+p(2))*dot(k(1),k(1)+p(2))^3",
    ] {
        let numerator = parsed(text);
        let admitted = match p_integral::admit_numerator(numerator.as_view(), &external, false) {
            Ok(p_integral::Admitted::Scalar(_)) => "scalar".to_owned(),
            Ok(p_integral::Admitted::Tensor { detail, .. }) => format!("tensor: {detail}"),
            Err(error) => error.to_string(),
        };
        assert_eq!(
            admitted,
            admitted_by_former_walk(&numerator, &external),
            "{text}"
        );
    }
}

/// The former `indexed_vector_indices`: the head test first, then the number
/// arguments.
fn indexed_vector_indices_head_first(atom: AtomView<'_>) -> [Option<AtomView<'_>>; 2] {
    let AtomView::Fun(function) = atom else {
        return [None, None];
    };
    let symbol = function.get_symbol();
    if function.get_nargs() != 2 || !Vakint::is_dot_notation_vector_head(symbol) {
        return [None, None];
    }
    let mut arguments = function.iter();
    let (first, second) = (arguments.next().unwrap(), arguments.next().unwrap());
    let unordered =
        symbol.is_symmetric() || symbol.is_antisymmetric() || symbol.is_cyclesymmetric();
    let is_number = |argument: AtomView| matches!(argument, AtomView::Num(_));
    [
        is_number(first).then_some(second),
        (unordered && is_number(second)).then_some(first),
    ]
}

/// Testing the number arguments before the head gives the same indices on
/// every subexpression: vectors, scalar products, metrics, symmetric and
/// plain heads, a number in either place, builtin functions, other arities.
#[test]
fn indexed_vector_indices_equal_the_head_first_test() {
    Vakint::initialize_vakint_symbols();
    let expression = parsed(
        "k(1,mu)*p(2,nu)*dot(k(1),k(2))*g(mu,nu)*g(1,2)*g(mu,3)*f(1,x)*f(x,1)*h(1,2,3)\
         +exp(k(3,rho))*log(2)*k(x,1)*k(1)+dot(1,k(2))^2+sin(1)*cos(x)*uedge(1,2)",
    );
    let mut checked = 0;
    expression.as_view().visitor(&mut |view| {
        assert_eq!(
            Vakint::indexed_vector_indices(view),
            indexed_vector_indices_head_first(view),
            "{view}"
        );
        checked += 1;
        true
    });
    assert!(checked > 30);
}
