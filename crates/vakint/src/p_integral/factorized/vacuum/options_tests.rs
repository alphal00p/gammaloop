//! The options of the vacuum entry ([`VacuumOptions`]): the refusal of a loop
//! momentum in another Minkowski space (every policy), objects of other
//! spaces, open Dirac words, colour (policy `Opaque`), the caller notation
//! of external invariants, the numbering of lines, and the Taylor patterns
//! of one numerator ([`evaluate_factorized_vacuum_expanded`]). RustRed only,
//! FORM at a path that does not exist.

use std::collections::BTreeMap;

use super::super::{
    Expansion, ExpansionPattern, FactorLocation, FactorizedEdge, FactorizedVertex, LineKind,
    Prefactor,
};
use super::*;
use crate::utils::vakint_macros::vk_parse;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode,
};

pub(super) const MINK: &str = "spenso::{spenso::representation,spenso::self_dual}::mink";
pub(super) const BIS: &str = "spenso::{spenso::representation,spenso::self_dual}::bis";
pub(super) const COAD: &str = "spenso::{spenso::representation,spenso::self_dual}::coad";
pub(super) const METRIC: &str = "spenso::{symmetric,linear,real,spenso::tensor}::g";
pub(super) const GAMMA: &str = "spenso::{linear,spenso::tensor}::gamma";
pub(super) const F: &str = "spenso::{antisymmetric,real,spenso::tensor}::f";
pub(super) const MOMENTUM: &str = "gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:q}::Q";
pub(super) const DOT: &str = "spenso::dot";
pub(super) const HEDGE: &str = "gammalooprs::{spenso::index}::hedge";
pub(super) const EDGE: &str = "gammalooprs::{spenso::index,spenso::index-label:e}::edge";
pub(super) const DIM: &str = "gammalooprs::{}::dim";
pub(super) const DH: &str = "vacuum_options_test::dh";

pub(super) fn atom(text: &str) -> Atom {
    crate::Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap_or_else(|e| panic!("{e}: {text}"))
}

/// A slot `mink(dim, hedge(h, 1))` (a port) or `mink(dim, edge(e, k))` (a dummy).
pub(super) fn port(dim: &str, h: usize) -> String {
    format!("{MINK}({dim},{HEDGE}({h},1))")
}
pub(super) fn dummy(dim: &str, k: usize) -> String {
    format!("{MINK}({dim},{EDGE}(1,{k}))")
}
pub(super) fn spinor(h: usize) -> String {
    format!("{BIS}(4,{HEDGE}({h},1))")
}
pub(super) fn adjoint(index: &str) -> String {
    format!("{COAD}(8,{index})")
}
pub(super) fn q(e: usize, slot: &str) -> String {
    format!("{MOMENTUM}({e},{slot})")
}
pub(super) fn compact(e: usize, dim: &str) -> String {
    format!("{MOMENTUM}({e},{MINK}({dim}))")
}

pub(super) fn line(id: usize, s: usize, t: usize, momentum: &[i64], power: i64) -> FactorizedEdge {
    FactorizedEdge {
        id,
        source: Endpoint::Vertex(s),
        target: Endpoint::Vertex(t),
        source_hedge: Some(2 * id),
        target_hedge: Some(2 * id + 1),
        particle: "x".into(),
        line: LineKind::Scalar,
        power,
        mass_squared: atom("muvsq"),
        momentum: momentum.to_vec(),
        factor: Atom::num(1),
    }
}

/// A one-loop tadpole (line 1 of power `power`) with the numerator `factor`
/// on its vertex and the open slots `ports`.
pub(super) fn tadpole(
    label: &str,
    power: i64,
    factor: &str,
    ports: &[String],
) -> FactorizedNumerator {
    let mut ports = ports.iter().map(|p| atom(p)).collect::<Vec<_>>();
    ports.sort_by_key(|p| p.to_canonical_string());
    FactorizedNumerator {
        label: label.into(),
        kind: FactorizedKind::Direct,
        dimension: FactorizedNumerator::default_dimension(),
        loop_edges: vec![Some(1)],
        external_edges: Vec::new(),
        edges: vec![line(1, 0, 0, &[1], power)],
        vertices: vec![FactorizedVertex {
            id: 0,
            rule: "test".into(),
            factor: atom(factor),
        }],
        ports,
        projector: None,
        prefactor: Prefactor::default(),
        colour_branch: None,
        insertions: Vec::new(),
        record: None,
    }
}

pub(super) fn settings() -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        form_exe_path: "/nonexistent/vacuum-options/form".into(),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: 3,
        use_dot_product_notation: true,
        n_cores: 1,
        ..Default::default()
    }
}

pub(super) fn opaque() -> VacuumOptions {
    VacuumOptions {
        spectators: SpectatorPolicy::Opaque,
        ..VacuumOptions::default()
    }
}

pub(super) fn evaluate(
    value: &FactorizedNumerator,
    options: &VacuumOptions,
) -> Result<VacuumValue> {
    let vakint = Vakint::new().unwrap();
    evaluate_factorized_vacuum_with(&vakint, &settings(), value, &Atom::num(1), options)
}

/// vakint's own evaluation of `numerator` (vakint notation) on the tadpole of
/// power `power`.
pub(super) fn by_vakint(numerator: &str, power: i64) -> Atom {
    let vakint = Vakint::new().unwrap();
    let input = atom(&format!(
        "({numerator})*topo(prop(1,edge(0,0),k(1),muvsq,{power}))"
    ));
    vakint.evaluate(&settings(), input.as_view()).unwrap()
}

pub(super) fn assert_equal(label: &str, got: &Atom, expected: &Atom) {
    assert!(
        (got - expected).expand().is_zero(),
        "{label}:\ngot      {got}\nexpected {expected}"
    );
    assert!(!expected.is_zero(), "{label}: zero reference");
}

/// LIMIT 4d: a loop momentum in another Minkowski space is refused by name,
/// under every policy (it used to be integrated as the full momentum), in a
/// compact scalar product and with an open slot.
#[test]
fn a_loop_momentum_in_another_space_is_refused_under_every_policy() {
    let hat_square = format!("{}*{}", q(1, &dummy(DH, 1)), q(1, &dummy(DH, 1)));
    let hat_port = format!("{}*{}", q(1, &port(DH, 10)), q(1, &port(DIM, 11)));
    for options in [VacuumOptions::default(), opaque()] {
        for (label, factor, ports) in [
            ("k_dh.k_dh", hat_square.clone(), vec![]),
            (
                "k_dh^mu k^nu",
                hat_port.clone(),
                vec![port(DH, 10), port(DIM, 11)],
            ),
        ] {
            let error = evaluate(&tadpole(label, 3, &factor, &ports), &options)
                .err()
                .unwrap_or_else(|| panic!("{label} under {:?}: accepted", options.spectators))
                .to_string();
            assert!(
                error.contains("a loop momentum in a Minkowski space other than"),
                "{label} under {:?}: {error}",
                options.spectators
            );
        }
    }
}

/// Objects of other Minkowski spaces: open ports come back untouched under the
/// defaults (raw port indices restored from the port atoms); a scalar product
/// of external vectors in another space is refused under the defaults (it
/// used to become a full one) and rides along under `Opaque`.
#[test]
fn objects_of_other_spaces() {
    // open ports in dh and 4 (gamma5's cases (c), (d)) with k^a k^b
    let factor = format!(
        "{}*{}*{METRIC}({},{})*{}*{}",
        q(1, &port(DIM, 10)),
        q(1, &port(DIM, 11)),
        port(DH, 12),
        port(DH, 13),
        q(7, &port(DH, 14)),
        q(8, &port("4", 15))
    );
    let ports = [
        port(DIM, 10),
        port(DIM, 11),
        port(DH, 12),
        port(DH, 13),
        port(DH, 14),
        port("4", 15),
    ];
    let got = evaluate(
        &tadpole("open split ports", 3, &factor, &ports),
        &VacuumOptions::default(),
    )
    .unwrap();
    let spectators = atom(&format!(
        "{METRIC}({},{})*{}*{}",
        port(DH, 12),
        port(DH, 13),
        q(7, &port(DH, 14)),
        q(8, &port("4", 15))
    ));
    let d_only = evaluate(
        &tadpole(
            "k^a k^b",
            3,
            &format!("{}*{}", q(1, &port(DIM, 10)), q(1, &port(DIM, 11))),
            &[port(DIM, 10), port(DIM, 11)],
        ),
        &VacuumOptions::default(),
    )
    .unwrap();
    assert_equal(
        "open split ports",
        &got.value,
        &(spectators * &d_only.value),
    );

    // an external scalar product in dh times k.k
    let factor = format!(
        "{}*{}*{}*{}",
        q(7, &dummy(DH, 1)),
        q(8, &dummy(DH, 1)),
        q(1, &dummy(DIM, 2)),
        q(1, &dummy(DIM, 2))
    );
    let value = tadpole("p7.p8 (dh) k.k", 3, &factor, &[]);
    let refused = evaluate(&value, &VacuumOptions::default())
        .err()
        .unwrap()
        .to_string();
    assert!(refused.contains("outside the vacuum scope"), "{refused}");
    let got = evaluate(&value, &opaque()).unwrap();
    let hat_dot = atom(&format!("{DOT}({},{})", compact(7, DH), compact(8, DH)));
    let reference = hat_dot * by_vakint("dot(k(1),k(1))", 3);
    // the value is in the caller's notation; vakint's own has no external dot here
    assert_equal("p7.p8 (dh) k.k", &got.value, &reference);
}

/// Rule P2 and P5: an open Dirac word with two slashed loop momenta,
/// `gamma^u k_u gamma^a gamma^w k_w` between open spinor ports i, j and the open
/// Lorentz port a: `k^u k^w -> g^{uw} k^2 / D` gives `(2/D - 1) gamma^a k^2`,
/// i.e. vakint's value of `(2 - D)/D k^2` times the open word `gamma^a_{ij}`.
#[test]
fn an_open_dirac_word_with_slashed_loop_momenta() {
    let (u, w) = (dummy(DIM, 1), dummy(DIM, 2));
    let m = format!("{BIS}(4,{EDGE}(1,3))");
    let n = format!("{BIS}(4,{EDGE}(1,4))");
    let a = port(DIM, 10);
    let factor = format!(
        "{GAMMA}({},{m},{u})*{}*{GAMMA}({m},{n},{a})*{GAMMA}({n},{},{w})*{}",
        spinor(20),
        q(1, &u),
        spinor(21),
        q(1, &w)
    );
    let value = tadpole(
        "open word",
        3,
        &factor,
        &[spinor(20), spinor(21), a.clone()],
    );
    let refused = evaluate(&value, &VacuumOptions::default())
        .err()
        .unwrap()
        .to_string();
    assert!(refused.contains("only Lorentz ports"), "{refused}");
    let got = evaluate(&value, &opaque()).unwrap();
    let word = atom(&format!("{GAMMA}({},{},{a})", spinor(20), spinor(21)));
    let reference = word * by_vakint("(2-(4-2*ε))/(4-2*ε)*dot(k(1),k(1))", 3);
    // the open word comes back in Idenso's chain form
    let reduce = |x: &Atom| super::super::contract_with_idenso(x, false).unwrap();
    assert_equal("open word", &reduce(&got.value), &reduce(&reference));
}

/// Rule P5 with a slashed external momentum (a quark self-energy's word):
/// `gamma^u k_u pslash gamma^w k_w` between open spinor ports gives
/// `(2 - D)/D k^2 pslash`; the slash comes back in `mink(D)`.
#[test]
fn an_open_word_with_a_slashed_external_momentum() {
    let (u, w) = (dummy(DIM, 1), dummy(DIM, 2));
    let m = format!("{BIS}(4,{EDGE}(1,3))");
    let n = format!("{BIS}(4,{EDGE}(1,4))");
    let factor = format!(
        "{GAMMA}({},{m},{u})*{}*{GAMMA}({m},{n},{})*{GAMMA}({n},{},{w})*{}",
        spinor(20),
        q(1, &u),
        compact(30, DIM),
        spinor(21),
        q(1, &w)
    );
    let value = tadpole(
        "open word with pslash",
        3,
        &factor,
        &[spinor(20), spinor(21)],
    );
    let got = evaluate(&value, &opaque()).unwrap();
    let eps = crate::utils::vakint_macros::vk_symbol!(&settings().epsilon_symbol);
    let mut cast_left = false;
    got.value.as_view().visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && f.get_symbol().get_name() == super::super::names::MINK
        {
            cast_left |= part.to_owned().contains_symbol(eps);
        }
        !cast_left
    });
    assert!(
        !cast_left,
        "a representation in 4 - 2 eps is left: {}",
        got.value
    );
    let slash = atom(&format!(
        "{GAMMA}({},{},{})",
        spinor(20),
        spinor(21),
        compact(30, DIM)
    ));
    let reference = slash * by_vakint("(2-(4-2*ε))/(4-2*ε)*dot(k(1),k(1))", 3);
    let reduce = |x: &Atom| super::super::contract_with_idenso(x, false).unwrap();
    assert_equal(
        "open word with pslash",
        &reduce(&got.value),
        &reduce(&reference),
    );
}

/// Rule P4: colour rides along. `f(c20, x, y) f(c21, x, y) k^a k^b` with open
/// adjoint ports: after colour algebra, `N_A delta(c20, c21)` times the value of
/// `k^a k^b`.
#[test]
fn colour_rides_along() {
    let (x, y) = (format!("{EDGE}(1,5)"), format!("{EDGE}(1,6)"));
    let colour = format!(
        "{F}({},{},{})*{F}({},{},{})",
        adjoint(&format!("{HEDGE}(20,1)")),
        adjoint(&x),
        adjoint(&y),
        adjoint(&format!("{HEDGE}(21,1)")),
        adjoint(&x),
        adjoint(&y)
    );
    let lorentz = format!("{}*{}", q(1, &port(DIM, 10)), q(1, &port(DIM, 11)));
    let ports = [
        adjoint(&format!("{HEDGE}(20,1)")),
        adjoint(&format!("{HEDGE}(21,1)")),
        port(DIM, 10),
        port(DIM, 11),
    ];
    let value = tadpole("colour", 3, &format!("{colour}*{lorentz}"), &ports);
    assert!(evaluate(&value, &VacuumOptions::default()).is_err());
    let got = evaluate(&value, &opaque()).unwrap();
    let d_only = evaluate(
        &tadpole("k^a k^b", 3, &lorentz, &[port(DIM, 10), port(DIM, 11)]),
        &VacuumOptions::default(),
    )
    .unwrap();
    let reduce = |x: &Atom| super::super::contract_with_idenso(x, true).unwrap();
    assert_equal(
        "colour",
        &reduce(&got.value),
        &reduce(&(atom(&colour) * &d_only.value)),
    );
}

/// LIMIT 4c: external invariants come back in the caller's notation without
/// any Lorentz port, with dot-product notation and with vakint's index notation.
#[test]
fn external_invariants_without_a_port_in_both_notations() {
    let factor = format!(
        "{}*{}*{}*{}",
        q(1, &dummy(DIM, 1)),
        q(20, &dummy(DIM, 1)),
        q(1, &dummy(DIM, 2)),
        q(20, &dummy(DIM, 2))
    );
    let value = tadpole("(k.p)^2", 3, &factor, &[]);
    let vakint = Vakint::new().unwrap();
    let mut values = Vec::new();
    for dots in [true, false] {
        let mut s = settings();
        s.use_dot_product_notation = dots;
        let got = evaluate_factorized_vacuum(&vakint, &s, &value, &Atom::num(1)).unwrap();
        assert!(
            !got.value.contains_symbol(S.p),
            "dots={dots}: {}",
            got.value
        );
        assert!(
            got.value.to_canonical_string().contains("dot("),
            "dots={dots}: {}",
            got.value
        );
        values.push(got.value);
    }
    assert_equal("both notations", &values[0], &values[1]);
}

/// LIMIT 4a: the lines reach vakint numbered 1..n whatever the caller's ids;
/// the value does not depend on them.
#[test]
fn lines_are_numbered_one_to_n() {
    let sunrise = |ids: [usize; 3]| {
        let mut v = tadpole(
            "sunrise",
            1,
            &format!(
                "{}*{}",
                q(ids[0], &dummy(DIM, 1)),
                q(ids[1], &dummy(DIM, 1))
            ),
            &[],
        );
        v.loop_edges = vec![Some(ids[0]), Some(ids[1])];
        v.edges = vec![
            line(ids[0], 0, 1, &[1, 0], 1),
            line(ids[1], 0, 1, &[0, 1], 1),
            line(ids[2], 1, 0, &[1, 1], 1),
        ];
        v.edges.sort_by_key(|e| e.id);
        v.vertices.push(FactorizedVertex {
            id: 1,
            rule: "test".into(),
            factor: Atom::num(1),
        });
        v
    };
    let a = evaluate(&sunrise([1, 2, 3]), &VacuumOptions::default()).unwrap();
    let b = evaluate(&sunrise([5, 9, 12]), &VacuumOptions::default()).unwrap();
    assert_eq!(a.value, b.value);
    let mut ids = Vec::new();
    b.input.as_view().visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && f.get_symbol() == S.prop
        {
            ids.push(i64::try_from(f.iter().next().unwrap()).unwrap());
        }
        true
    });
    ids.sort();
    assert_eq!(ids, vec![1, 2, 3]);
}

/// Taylor patterns of one numerator: the expansion's value equals the sum of
/// its patterns evaluated one by one (each a value with raised powers and the
/// numerator `SUM c N_b`), under both policies.
#[test]
fn an_expansion_equals_its_patterns() {
    let (a, b) = (port(DIM, 10), port(DIM, 11));
    let n0 = format!("{}*{}", q(1, &a), q(1, &b));
    let n1 = format!(
        "{METRIC}({a},{b})*{}*{}",
        q(1, &dummy(DIM, 1)),
        q(1, &dummy(DIM, 1))
    );
    let k2 = format!("{DOT}({},{})", compact(1, DIM), compact(1, DIM));
    // an external vector that only a coefficient carries
    let p2 = format!("{DOT}({},{})", compact(20, DIM), compact(20, DIM));
    let value = tadpole("expansion", 1, "1", &[a.clone(), b.clone()]);
    let tags = [
        symbolica::symbol!("vacuum_options_test::tau1"),
        symbolica::symbol!("vacuum_options_test::tau2"),
    ];
    let expansion = Expansion {
        tags: tags.to_vec(),
        locations: vec![FactorLocation::Vertex(0)],
        numerator: atom(&format!(
            "vacuum_options_test::tau1*{n0}+vacuum_options_test::tau2*{n1}"
        )),
        blocks: vec![Atom::var(tags[0]), Atom::var(tags[1])],
        patterns: vec![
            ExpansionPattern {
                raise: BTreeMap::new(),
                terms: vec![(0, Atom::num(1)), (1, atom("muvsq"))],
            },
            ExpansionPattern {
                raise: BTreeMap::from([(1, 2)]),
                terms: vec![(0, atom(&p2)), (1, atom(&k2))],
            },
        ],
    };
    let vakint = Vakint::new().unwrap();
    for options in [VacuumOptions::default(), opaque()] {
        let got = evaluate_factorized_vacuum_expanded(
            &vakint,
            &settings(),
            &value,
            &expansion,
            &Atom::num(1),
            &options,
        )
        .unwrap();
        let first = tadpole(
            "pattern 0",
            1,
            &format!("{n0}+muvsq*{n1}"),
            &[a.clone(), b.clone()],
        );
        let second = tadpole(
            "pattern 1",
            3,
            &format!("{p2}*{n0}+{k2}*{n1}"),
            &[a.clone(), b.clone()],
        );
        let reference =
            evaluate(&first, &options).unwrap().value + evaluate(&second, &options).unwrap().value;
        assert_equal("expansion", &got.value, &reference);
    }
}

/// LIMIT 4b: a three-loop ring of two massive bubbles joined by two lines that
/// carry the same momentum (no vertex of their own between them, so no
/// series merging) is evaluated: the entry merges the two lines into one of
/// power 2, which vakint identifies; the value equals vakint's value of the
/// other merge (the other line contracted).
#[test]
fn a_ring_of_two_bubbles_is_identified() {
    let mut ring = tadpole("ring", 1, "1", &[]);
    ring.loop_edges = vec![Some(1), Some(2), Some(3)];
    ring.edges = vec![
        line(1, 5, 6, &[1, 0, 0], 1),
        line(2, 4, 3, &[0, 1, 0], 1),
        line(3, 6, 4, &[0, 0, 1], 1),
        line(4, 3, 4, &[0, 1, -1], 1),
        line(5, 3, 5, &[0, 0, 1], 1),
        line(6, 5, 6, &[-1, 0, 1], 1),
    ];
    ring.vertices = [3, 4, 5, 6]
        .into_iter()
        .map(|id| FactorizedVertex {
            id,
            rule: "test".into(),
            factor: Atom::num(1),
        })
        .collect();
    let got = evaluate(&ring, &VacuumOptions::default()).unwrap();
    // line 3 contracted instead of line 5: vertex 4 joins vertex 6
    let other = atom(
        "topo(prop(1,edge(5,6),k(1),muvsq,1)*prop(2,edge(6,3),k(2),muvsq,1)*prop(3,edge(3,6),k(2)-k(3),muvsq,1)*prop(4,edge(3,5),k(3),muvsq,2)*prop(5,edge(5,6),-k(1)+k(3),muvsq,1))",
    );
    let vakint = Vakint::new().unwrap();
    let reference = vakint.evaluate(&settings(), other.as_view()).unwrap();
    assert_equal("ring of two bubbles", &got.value, &reference);
}
