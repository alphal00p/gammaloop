//! The NDR-Larin closed-loop axial current through the production nested
//! forest: the one-loop `Z g g` triangle and the two-loop singlet `Z b b~`
//! vertex that encloses it, for a top or bottom triangle in both fermion-loop
//! orientations.
//!
//! The `Z` vertex is split into its vector and axial monomials. Under charge
//! conjugation (orientation reversal) the vector triangle changes sign (Furry)
//! and the axial triangle does not. Every counterterm of the forest is a
//! polynomial in the triangle mass of degree at most one, so it does not depend
//! on the mass at all: the top and bottom counterterms per unit axial coupling
//! coincide, and the anomaly-free doublet sum `a_t F(m_t) + a_b F(m_b)` with
//! `a_t = -a_b` cancels identically, for any masses. The unequal-mass
//! difference of the doublet lives in the finite subtracted integrand.
//!
//! The two-loop `Z g g` triangles corrected by one gluon on the closed loop
//! complete its one-loop QCD corrections: across the axial vertex, with
//! Larin's finite non-singlet renormalization, and as a quark self-energy or a
//! correction of a gluon vertex, whose subgraphs keep the conventional algebra.

use std::thread;

use idenso::color::CS;
use idenso::dirac::GammaSimplifySettings;
use idenso::epsilon::EPSILON_SYMBOL;
use idenso::tensor::AlgebraSettings;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
use symbolica::atom::Symbol;
use symbolica::symbol;
use vakint::vakint_parse;

use super::ndr_tests::{
    forest_node, laurent, nested_forest, root_counterterms, vanishes, vertex_named,
};
use super::tests::{evaluate_tadpole, tadpole_bridge};
use super::*;
use crate::graph::Graph;
use crate::initialisation::test_initialise;
use crate::numerator::AppliedFeynmanRule;
use crate::uv::lorentz::tests::{
    CORRECTED_TRIANGLE, CURRENT_VERTEX, GLUON_VERTEX, SELF_ENERGY, SINGLET_TRIANGLE,
    SINGLET_VERTEX, corrected_triangle_amplitude, gluon_vertex_triangle_amplitude,
    self_energy_triangle_amplitude, singlet_vertex,
};
use crate::uv::lorentz::{UvLorentzScheme, distribute_levi_civita_vectors};

/// The monomials of the `Z` vertex kept by a fixture.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    Vector,
    Axial,
}

/// The integrated counterterms of one singlet fixture.
struct SingletCts {
    /// The child triangle, the vertex given the triangle, and the vertex given
    /// the empty forest; each as its pole and finite counterterm.
    nodes: [[Atom; 2]; 3],
    /// The coupling of the kept `Z` monomials, without Dirac and color factors.
    coupling: Atom,
}

const NODES: [&str; 3] = ["triangle", "vertex given triangle", "vertex"];
const PARTS: [&str; 2] = ["pole", "finite"];

/// Rename the dummy indices of `expression` canonically, so that equal tensor
/// structures with different dummy labels merge.
fn canonical(expression: &Atom) -> Result<Atom> {
    Ok(SymbolicTensor::infer(expression.expand())?
        .canonize()?
        .into_expression())
}

/// Whether `expression` vanishes through `epsilon^1` after canonical dummy
/// renaming, up to Vakint's floating-point residues.
fn vanishes_through_epsilon(expression: &Atom) -> Result<bool> {
    for (power, coefficient) in series(expression, 1)?.terms() {
        if power <= 1 && !vanishes(&canonical(coefficient)?) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Keep the `part` monomials of the `Z` vertex `name` of `graph`, and return
/// their coupling without Dirac and color factors.
fn keep_monomials(graph: &mut Graph, name: &str, part: Part) -> Result<Atom> {
    let z = vertex_named(graph, name);
    let expanded = graph.underlying[z].num.value.expression().expand();
    let AtomView::Add(terms) = expanded.as_view() else {
        panic!("the Z vertex has vector and axial monomials: {expanded}");
    };
    let kept = Atom::add_many(
        terms
            .iter()
            .filter(|term| term.contains_symbol(AGS.gamma5) == (part == Part::Axial))
            .map(|term| term.to_owned())
            .collect::<Vec<_>>()
            .as_slice(),
    );
    let coupling = kept
        .replace(function!(AGS.gamma, W_.x___))
        .with(Atom::one())
        .replace(function!(AGS.gamma5, W_.x___))
        .with(Atom::one())
        .replace(function!(ETS.metric, W_.x___))
        .with(Atom::one());
    graph.underlying[z].num.value = AppliedFeynmanRule::new(kept)?.expr;
    Ok(coupling)
}

fn singlet(flavour: &str, reversed: bool, part: Part) -> Result<SingletCts> {
    let mut graph = singlet_vertex(flavour, reversed);
    let coupling = keep_monomials(&mut graph, "z", part)?;
    let integrated = nested_forest(
        &graph,
        UvLorentzScheme::NdrLarin,
        &SINGLET_TRIANGLE,
        &SINGLET_VERTEX,
    )?;
    let node = |cts: &IntegratedCts| -> Result<[Atom; 2]> {
        Ok([
            cts.physical_pole()?.expression().clone(),
            cts.physical_finite_counterterm()?.expression().clone(),
        ])
    };
    Ok(SingletCts {
        nodes: [
            node(&integrated[0])?,
            node(&integrated[1])?,
            node(&integrated[2])?,
        ],
        coupling,
    })
}

/// Reduce `expression` in four dimensions, where the Levi-Civita tensor that
/// the Larin trace leaves on the open line closes into `gamma^mu gamma5`, and
/// return its coefficient of `gamma^mu gamma5` on the open `b` line.
fn axial_line_coefficient(expression: &Atom) -> Result<Atom> {
    let minkowski =
        |dimension: Atom| LibraryRep::from(Minkowski {}).to_symbolic([dimension, Atom::var(W_.x_)]);
    let four = expression
        .replace(minkowski(Atom::var(GS.dim)))
        .with(minkowski(Atom::num(4)));
    let reduced = SymbolicTensor::infer(four.expand())?
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(GammaSimplifySettings {
                expand_three_gamma_epsilon: true,
                ..GammaSimplifySettings::canonical()
            }),
            epsilon: true,
            ..Default::default()
        })?
        .canonize()?
        .into_expression();
    let marker = Atom::var(symbol!("larin_test::axial_line"));
    let marked = reduced
        .replace(function!(AGS.gamma, W_.a_, W_.y_, W_.c_) * function!(AGS.gamma5, W_.y_, W_.b_))
        .with(marker.clone())
        .replace(function!(
            SPENSO_TAG.chain,
            W_.a_,
            W_.b_,
            function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, W_.c_),
            function!(AGS.gamma5, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out)
        ))
        .with(marker.clone())
        .expand();
    let coefficient = marked.coefficient(&marker);
    assert!(
        vanishes(&(&marked - &coefficient * &marker).expand()),
        "the four-dimensional open line is the axial current alone: {reduced}"
    );
    Ok(coefficient)
}

/// The vector triangle changes sign under orientation reversal (Furry) and
/// the axial one does not, at every node of the forest. The axial triangle has
/// no pole, but a finite integrated counterterm; the axial vertex given the
/// triangle vanishes through `epsilon^1`, so the overall singlet pole sits in
/// the vertex node alone.
#[test]
fn ndr_larin_triangle_obeys_furry_and_charge_conjugation() -> Result<()> {
    test_initialise()?;
    for part in [Part::Vector, Part::Axial] {
        let forward = singlet("t", false, part)?;
        let reversed = singlet("t", true, part)?;
        for (node, (forward, reversed)) in
            NODES.iter().zip(forward.nodes.iter().zip(&reversed.nodes))
        {
            for (label, (forward, reversed)) in PARTS.iter().zip(forward.iter().zip(reversed)) {
                let combined = match part {
                    Part::Vector => forward + reversed,
                    Part::Axial => forward - reversed,
                };
                assert!(
                    vanishes_through_epsilon(&combined)?,
                    "{part:?} {node} {label}: orientation reversal must give the {} counterterm: {forward} vs {reversed}",
                    if part == Part::Vector {
                        "opposite"
                    } else {
                        "same"
                    },
                );
            }
        }
        let [
            [triangle_pole, triangle_finite],
            [given_pole, given_finite],
            [vertex_pole, _],
        ] = &forward.nodes;
        assert!(
            !vanishes_through_epsilon(triangle_finite)?,
            "{part:?} triangle finite counterterm"
        );
        assert!(
            !vanishes_through_epsilon(vertex_pole)?,
            "{part:?} vertex pole"
        );
        if part == Part::Axial {
            assert!(
                vanishes_through_epsilon(triangle_pole)?,
                "the axial triangle has no pole"
            );
            assert!(
                vanishes_through_epsilon(given_pole)? && vanishes_through_epsilon(given_finite)?,
                "the axial vertex given its triangle vanishes"
            );
            for (_, coefficient) in series(triangle_finite, 0)?.terms() {
                assert!(
                    coefficient.contains_symbol(*EPSILON_SYMBOL),
                    "the axial triangle counterterm is a Levi-Civita tensor: {coefficient}"
                );
            }
        }
    }
    Ok(())
}

/// The doublet identity `R_t a_b - R_b a_t = 0` at every node, Laurent order
/// and part: top and bottom counterterms per unit coupling coincide although
/// the triangle masses differ, so `a_t F(m_t) + a_b F(m_b)` cancels for
/// `a_t = -a_b`. The overall singlet pole is a single pole independent of the
/// UV mass. Reduced in four dimensions and summed over both orientations, it
/// is `3/2 C_F T_R x^2 / epsilon` in magnitude times the triangle's axial
/// coupling and the open axial current, `x = alpha_s / (2 pi)`: the
/// mass-independent singlet pole `delta_J` of hep-ph/0504190.
#[test]
fn ndr_larin_singlet_pole_is_mass_independent_and_cancels_in_the_doublet() -> Result<()> {
    test_initialise()?;
    let top = singlet("t", false, Part::Axial)?;
    let bottom = singlet("b", false, Part::Axial)?;
    for (node, (top_node, bottom_node)) in NODES.iter().zip(top.nodes.iter().zip(&bottom.nodes)) {
        for (label, (t, b)) in PARTS.iter().zip(top_node.iter().zip(bottom_node)) {
            let doublet = t * &bottom.coupling - b * &top.coupling;
            assert!(
                vanishes_through_epsilon(&doublet)?,
                "{node} {label}: the doublet difference must vanish: {t} vs {b}"
            );
        }
    }

    let [_, _, [pole, _]] = &top.nodes;
    let laurent = series(pole, 1)?;
    for (power, coefficient) in laurent.terms() {
        assert!(
            power == -1 || power > 0 || vanishes(&canonical(coefficient)?),
            "the singlet vertex has a single pole, got epsilon^{power}: {coefficient}"
        );
        assert!(
            power != -1 || !canonical(coefficient)?.contains_symbol(GS.m_uv_vacuum),
            "the singlet pole is independent of mUV: {coefficient}"
        );
    }
    let residue = laurent
        .terms()
        .filter(|(power, _)| *power == -1)
        .fold(Atom::Zero, |sum, (_, coefficient)| sum + coefficient);
    let per_orientation = axial_line_coefficient(&canonical(&residue)?)?;
    // Per orientation and unit axial coupling the open-line coefficient is
    // -3/256 GC_11^4 C_F T_R / pi^4 times the color projector. Both
    // orientations contribute equally, and GC_11 = i g_s gives
    // GC_11^4 / pi^4 = 64 x^2: the singlet residue is -3/2 C_F T_R x^2.
    let per_coupling = (&per_orientation / &top.coupling).cancel();
    for coupling in ["UFO::GC_51", "UFO::GC_58"] {
        assert!(
            !per_coupling.contains_symbol(symbol!(coupling)),
            "the residue is proportional to the axial coupling: {per_coupling}"
        );
    }
    let number = per_coupling
        .replace(Atom::var(symbol!("UFO::GC_11")))
        .with(Atom::one())
        .replace(Atom::var(Symbol::PI))
        .with(Atom::one())
        .replace(function!(W_.f_, W_.x___))
        .with(Atom::one());
    assert_eq!(
        number,
        Atom::num(-3) / Atom::num(256),
        "the singlet residue per orientation and unit coupling: {per_coupling}"
    );
    Ok(())
}

/// The Laurent coefficients of `expression` from `epsilon^-2` to `epsilon^0`,
/// with canonical dummy indices and the fundamental Casimir and index of
/// `SU(3)`, `C_F = 4/3` and `T_R = 1/2`.
fn physical_laurent(expression: &Atom) -> Result<Vec<Atom>> {
    laurent(expression, -2)?
        .iter()
        .map(|coefficient| {
            Ok(canonical(coefficient)?
                .replace(function!(CS.cas, 2, W_.x_))
                .with(Atom::num(4) / Atom::num(3))
                .replace(function!(CS.idx, 2, W_.x_))
                .with(Atom::num(1) / Atom::num(2))
                .expand())
        })
        .collect()
}

/// The coefficient of the open axial current in a vertex counterterm, its
/// color identity included: of `gamma^mu gamma5` under NDR, and under
/// NDR-Larin of `J^mu = epsilon(mu, a, b, c) gamma^a gamma^b gamma^c / 6`,
/// which equals `-epsilon(a, b, c, mu) gamma^a gamma^b gamma^c / 6`.
fn axial_current_coefficient(expression: &Atom) -> Atom {
    let marker = Atom::var(symbol!("larin_test::axial_current"));
    let gamma = |row, column, index| function!(AGS.gamma, row, column, index);
    let marked = expression
        .replace(
            gamma(W_.a_, W_.x_, W_.c_)
                * gamma(W_.x_, W_.y_, W_.d_)
                * gamma(W_.y_, W_.b_, W_.e_)
                * function!(*EPSILON_SYMBOL, W_.c_, W_.d_, W_.e_, W_.z_),
        )
        .with(Atom::num(-6) * &marker)
        .replace(gamma(W_.a_, W_.x_, W_.c_) * function!(AGS.gamma5, W_.x_, W_.b_))
        .with(marker.clone())
        .expand();
    let coefficient = marked.coefficient(&marker);
    assert!(
        (&marked - &coefficient * &marker).expand().is_zero(),
        "the axial current is the only spinor structure: {expression}"
    );
    coefficient
}

/// The one-loop gluon correction of the closed axial current, reduced with
/// Larin's current, has the pole of the anticommuting vertex. Its restoration
/// is exactly `-4 C_F a_s` times Larin's tree current, `a_s = alpha_s / (4 pi)`,
/// and cancels the evanescent finite difference: the restored counterterm
/// agrees with the NDR one through `epsilon^0`. The vector monomials of the
/// vertex carry no Levi-Civita tensor and are not renormalized.
#[test]
fn larin_current_vertex_restores_the_anticommuting_vertex() -> Result<()> {
    test_initialise()?;
    let mut graph = corrected_triangle_amplitude("t");
    let coupling = keep_monomials(&mut graph, "tz", Part::Axial)?;
    let (_, larin) = root_counterterms(&graph, UvLorentzScheme::NdrLarin, &CURRENT_VERTEX)?;
    let (_, ndr) = root_counterterms(&graph, UvLorentzScheme::Ndr, &CURRENT_VERTEX)?;
    let coefficients = |expression: &Atom| -> Result<Vec<Atom>> {
        Ok(physical_laurent(expression)?
            .iter()
            .map(axial_current_coefficient)
            .collect())
    };
    let pole = larin.physical_pole()?;
    let larin_pole = coefficients(pole.expression())?;
    let ndr_pole = coefficients(ndr.physical_pole()?.expression())?;
    assert!(larin_pole[0].is_zero() && !larin_pole[1].is_zero());
    assert!(vanishes(&(&larin_pole[1] - &ndr_pole[1])));

    // The residue is `-C_F a_s` per unit tree current, with `GC_11 = i g_s`:
    // `C_F GC_11^2 / (16 pi^2) = GC_11^2 / (12 pi^2)`.
    let color = function!(ETS.metric, W_.x_, W_.y_);
    let per_tree = |coefficient: &Atom| {
        (coefficient.replace(color.clone()).with(Atom::one()) / &coupling).cancel()
    };
    let strong = Atom::var(symbol!("UFO::GC_11")).pow(2) / Atom::var(Symbol::PI).pow(2);
    assert_eq!(per_tree(&larin_pole[1]), &strong / Atom::num(12));

    // A finite counterterm is minus the finite part, restoration included.
    let residue = (pole.expression() * Atom::var(GS.dim_epsilon)).expand();
    let restoration = LorentzCtx::LarinCurrentVertex.restore_axial_ward_identity(&residue);
    let restored = -&coefficients(&restoration)?[2];
    // -4 C_F a_s = 4 C_F GC_11^2 / (16 pi^2).
    assert_eq!(per_tree(&restored), &strong / Atom::num(3));

    let larin_finite = &coefficients(larin.physical_finite_counterterm()?.expression())?[2];
    let ndr_finite = &coefficients(ndr.physical_finite_counterterm()?.expression())?[2];
    assert!(
        vanishes(&(larin_finite - ndr_finite)),
        "the restored Larin vertex is the anticommuting one: {larin_finite} vs {ndr_finite}"
    );
    let unrestored = (larin_finite - &restored).expand();
    assert!(
        !vanishes(&(&unrestored - ndr_finite)),
        "the unrestored Larin vertex differs from the anticommuting one: {unrestored} vs {ndr_finite}"
    );
    assert!(
        vanishes(&(&unrestored - ndr_finite + &restored)),
        "the evanescent difference is the restoration: {unrestored} vs {ndr_finite}"
    );

    let mut graph = corrected_triangle_amplitude("t");
    let _ = keep_monomials(&mut graph, "tz", Part::Vector)?;
    let (_, larin) = root_counterterms(&graph, UvLorentzScheme::NdrLarin, &CURRENT_VERTEX)?;
    let (_, ndr) = root_counterterms(&graph, UvLorentzScheme::Ndr, &CURRENT_VERTEX)?;
    for (larin, ndr) in [
        (larin.physical_pole()?, ndr.physical_pole()?),
        (
            larin.physical_finite_counterterm()?,
            ndr.physical_finite_counterterm()?,
        ),
    ] {
        assert!(!larin.expression().contains_symbol(*EPSILON_SYMBOL));
        assert!(vanishes_through_epsilon(
            &(larin.expression() - ndr.expression())
        )?);
    }
    Ok(())
}

/// The integrated counterterms of the forest of [`corrected_triangle_amplitude`]
/// with the `part` monomials of its `Z` vertex, and their coupling.
fn corrected_triangle_forest(flavour: &str, part: Part) -> Result<([IntegratedCts; 3], Atom)> {
    let mut graph = corrected_triangle_amplitude(flavour);
    let coupling = keep_monomials(&mut graph, "tz", part)?;
    let forest = nested_forest(
        &graph,
        UvLorentzScheme::NdrLarin,
        &CURRENT_VERTEX,
        &CORRECTED_TRIANGLE,
    )?;
    Ok((forest, coupling))
}

/// The poles of the two-loop `Z g g` triangle with a gluon across its axial
/// vertex: the overall node and the node given the current vertex have
/// opposite simple poles and no double one, so no nonlocal remainder is left
/// and the corrected axial triangle needs no overall pole. Every counterterm
/// per unit coupling is the same for the top and the bottom loop.
#[test]
fn corrected_axial_triangle_poles_cancel_and_counterterms_are_mass_independent() -> Result<()> {
    test_initialise()?;
    // Each forest takes about two minutes.
    let [top, bottom] = thread::scope(|scope| {
        ["t", "b"]
            .map(|flavour| scope.spawn(move || corrected_triangle_forest(flavour, Part::Axial)))
            .map(|forest| forest.join().expect("the forest thread completes"))
    });
    let ((top, top_coupling), (bottom, bottom_coupling)) = (top?, bottom?);
    for (top, bottom) in top.iter().zip(&bottom) {
        for (top, bottom) in [
            (top.physical_pole()?, bottom.physical_pole()?),
            (
                top.physical_finite_counterterm()?,
                bottom.physical_finite_counterterm()?,
            ),
        ] {
            let doublet = top.expression() * &bottom_coupling - bottom.expression() * &top_coupling;
            assert!(
                physical_laurent(&doublet)?.iter().all(vanishes),
                "the counterterm depends on the loop mass: {doublet}"
            );
        }
    }
    let [_, given_vertex, overall] = &top;
    let given_vertex = physical_laurent(given_vertex.physical_pole()?.expression())?;
    let overall = physical_laurent(overall.physical_pole()?.expression())?;
    for pole in [&given_vertex, &overall] {
        assert!(vanishes(&pole[0]), "no double pole: {}", pole[0]);
        assert!(!vanishes(&pole[1]), "a simple pole");
    }
    assert!(
        vanishes(&canonical(&(&given_vertex[1] + &overall[1]))?),
        "the poles must cancel: {} vs {}",
        given_vertex[1],
        overall[1]
    );
    Ok(())
}

/// The vector monomials of the same forest, reduced beside the axial ones with
/// Larin's algebra: the double poles of the nodes add up to a local one, and
/// the logarithm of the UV mass in each simple pole cancels.
#[test]
fn corrected_vector_triangle_has_local_poles() -> Result<()> {
    test_initialise()?;
    let ([_, given_vertex, overall], _) = corrected_triangle_forest("t", Part::Vector)?;
    let given_vertex = physical_laurent(given_vertex.physical_pole()?.expression())?;
    let overall = physical_laurent(overall.physical_pole()?.expression())?;
    let poles = [0, 1].map(|order| &given_vertex[order] + &overall[order]);
    assert!(
        !vanishes(&poles[0]),
        "the vector triangle has a double pole"
    );
    for node in [&given_vertex, &overall] {
        assert!(
            node[1].contains_symbol(GS.m_uv_vacuum),
            "each node has a nonlocal simple pole: {}",
            node[1]
        );
    }
    for pole in &poles {
        assert!(
            vanishes(&canonical(&pole.derivative(GS.m_uv_vacuum))?),
            "the summed pole is local: {pole}"
        );
    }
    Ok(())
}

/// The integrated counterterms of the forests of the axial monomials of
/// `fixture` for the top and the bottom loop, with the one-loop correction
/// `child` of the closed loop and the two-loop triangle, and their couplings.
fn conventional_child_forests(
    fixture: fn(&str) -> Graph,
    child: &[usize],
) -> Result<[([IntegratedCts; 3], Atom); 2]> {
    // Each forest takes a few minutes.
    let [top, bottom] = thread::scope(|scope| {
        ["t", "b"]
            .map(|flavour| {
                scope.spawn(move || -> Result<_> {
                    let mut graph = fixture(flavour);
                    let coupling = keep_monomials(&mut graph, "tz", Part::Axial)?;
                    let forest = nested_forest(
                        &graph,
                        UvLorentzScheme::NdrLarin,
                        child,
                        &CORRECTED_TRIANGLE,
                    )?;
                    Ok((forest, coupling))
                })
            })
            .map(|forest| forest.join().expect("the forest thread completes"))
    });
    Ok([top?, bottom?])
}

/// The Laurent coefficients of the pole of the two nodes of the two-loop
/// triangle that close the loop, the node given the child and the overall
/// node, and of their sum.
fn closed_poles(forest: &[IntegratedCts; 3]) -> Result<[Vec<Atom>; 3]> {
    let [_, given_child, overall] = forest;
    let given_child = physical_laurent(given_child.physical_pole()?.expression())?;
    let overall = physical_laurent(overall.physical_pole()?.expression())?;
    let sum = given_child
        .iter()
        .zip(&overall)
        .map(|(given, overall)| canonical(&(given + overall)))
        .collect::<Result<Vec<_>>>()?;
    Ok([given_child, overall, sum])
}

/// The poles of the two nodes that close the loop of the forest of a two-loop
/// `Z g g` triangle with a conventional one-loop child: neither has a double
/// pole, as the axial triangle has no pole, and each simple pole, as their sum,
/// is local, without the logarithm of the UV mass. Both nodes, pole and finite
/// counterterm, are the same per unit coupling for the top and the bottom loop.
fn assert_closed_nodes_are_local_and_mass_independent(
    label: &str,
    [(top, top_coupling), (bottom, bottom_coupling)]: &[([IntegratedCts; 3], Atom); 2],
) -> Result<()> {
    for (top, bottom) in top.iter().zip(bottom).skip(1) {
        for (top, bottom) in [
            (top.physical_pole()?, bottom.physical_pole()?),
            (
                top.physical_finite_counterterm()?,
                bottom.physical_finite_counterterm()?,
            ),
        ] {
            let doublet = top.expression() * bottom_coupling - bottom.expression() * top_coupling;
            assert!(
                physical_laurent(&doublet)?.iter().all(vanishes),
                "{label}: the counterterm depends on the loop mass: {doublet}"
            );
        }
    }
    for forest in [top, bottom] {
        let [given_child, overall, sum] = closed_poles(forest)?;
        for (node, pole) in [
            ("given the child", &given_child),
            ("overall", &overall),
            ("sum", &sum),
        ] {
            assert!(
                vanishes(&pole[0]),
                "{label} {node}: no double pole: {}",
                pole[0]
            );
            assert!(!vanishes(&pole[1]), "{label} {node}: a simple pole");
            assert!(
                vanishes(&canonical(&pole[1].derivative(GS.m_uv_vacuum))?),
                "{label} {node}: the simple pole is local: {}",
                pole[1]
            );
        }
    }
    Ok(())
}

/// A quark self-energy on a propagator of the closed axial triangle: the
/// self-energy keeps the conventional algebra, and its MUV counterterm carries
/// the loop mass through its mass term, while the nodes that close the loop in
/// Larin's form have local poles and do not depend on the loop mass.
#[test]
fn self_energy_corrected_axial_triangle_poles_are_local_and_mass_independent() -> Result<()> {
    test_initialise()?;
    let forests = conventional_child_forests(self_energy_triangle_amplitude, &SELF_ENERGY)?;
    for ((forest, _), mass) in forests.iter().zip(["UFO::MT", "UFO::MB"]) {
        let [self_energy, ..] = forest;
        let pole = self_energy.physical_pole()?;
        assert!(!pole.expression().contains_symbol(*EPSILON_SYMBOL));
        assert!(
            pole.expression().contains_symbol(symbol!(mass)),
            "the self-energy counterterm has a mass term: {}",
            pole.expression()
        );
    }
    assert_closed_nodes_are_local_and_mass_independent("self-energy", &forests)
}

/// A gluon across a gluon vertex of the closed axial triangle: the vertex
/// subgraph keeps the conventional algebra, and every counterterm of the
/// forest, the vertex included, is independent of the loop mass, while the
/// nodes that close the loop in Larin's form have local poles.
#[test]
fn gluon_vertex_corrected_axial_triangle_poles_are_local_and_mass_independent() -> Result<()> {
    test_initialise()?;
    let forests = conventional_child_forests(gluon_vertex_triangle_amplitude, &GLUON_VERTEX)?;
    let [(top, _), (bottom, _)] = &forests;
    for (top, bottom) in [
        (top[0].physical_pole()?, bottom[0].physical_pole()?),
        (
            top[0].physical_finite_counterterm()?,
            bottom[0].physical_finite_counterterm()?,
        ),
    ] {
        assert!(!top.expression().contains_symbol(*EPSILON_SYMBOL));
        let difference = top.expression() - bottom.expression();
        assert!(
            physical_laurent(&difference)?.iter().all(vanishes),
            "the vertex counterterm depends on the loop mass: {difference}"
        );
    }
    assert!(!vanishes(
        &physical_laurent(top[0].physical_pole()?.expression())?[1]
    ));
    assert_closed_nodes_are_local_and_mass_independent("gluon vertex", &forests)
}

/// The finite restoration of the current vertex, reinserted into the loop,
/// multiplies the lower-order axial triangle, which depends on the loop mass:
/// `Z_5^{ns,(1)} (F(m_t) - F(m_b))` does not vanish.
///
/// The triangle is expanded in its gluon momenta `p_1`, `p_2` for a loop mass
/// `m` heavy compared to them. The term linear in the momenta, of the degree of
/// divergence of the triangle, vanishes for every mass as the vector Ward
/// identities require, so the leading term is cubic in them and proportional to
/// `1 / m^2`. Its divergence, the axial current contracted with `p_1 + p_2`,
/// has a single tensor structure. With the one-loop factor
/// `-4 C_F a_s = GC_11^2 / (3 pi^2)` it is, per color trace and unit coupling,
/// the heavy-quark expansion of the anomaly equation,
/// `GC_11^2 / (24 pi^2 m^2) (p_1^2 + p_2^2 + p_1 p_2) epsilon(p_1, p_2, 1, 2)`.
#[test]
fn restored_current_vertex_leaves_a_mass_dependent_doublet() -> Result<()> {
    test_initialise()?;
    let mut graph = corrected_triangle_amplitude("t");
    let coupling = keep_monomials(&mut graph, "tz", Part::Axial)?;
    let (_, vertex) = root_counterterms(&graph, UvLorentzScheme::NdrLarin, &CURRENT_VERTEX)?;
    let pole = vertex.physical_pole()?;
    let residue = (pole.expression() * Atom::var(GS.dim_epsilon)).expand();
    let restoration = pole.with_checked_expression(
        -LorentzCtx::LarinCurrentVertex.restore_axial_ward_identity(&residue),
    )?;
    let child = forest_node(&graph, &CURRENT_VERTEX, 1)?;
    let parent = forest_node(&graph, &CORRECTED_TRIANGLE, 2)?;
    let reduced = parent.reduced_subgraph(&child);
    let cograph = graph
        .numerator(&reduced, child.subgraph())?
        .to_d_dim(GS.dim)?
        .color_simplify()?
        .state
        .expr;

    let scale = symbol!("larin_test::lambda");
    let lambda = Atom::var(scale);
    let mass = Atom::var(symbol!("larin_test::mass"));
    let loop_momentum = function!(GS.loop_mom, 1, W_.x___);
    let external = |edge: usize| function!(GS.emr_mom, edge, W_.x___);
    let inserted = restoration.multiply(cograph)?;
    let mut routed = inserted.expression().clone();
    for (edge, shift) in [(3, Atom::Zero), (4, -external(2)), (7, external(1))] {
        routed = routed
            .replace(external(edge))
            .with(&loop_momentum + &lambda * shift);
    }
    let routed = routed
        .replace(Atom::var(symbol!("UFO::MT")))
        .with(mass.clone())
        .expand();
    let trace = simplify(
        &AppliedFeynmanRule::new(routed)?.expr,
        &LorentzCtx::ClosedLarin,
    )?
    .expression()
    .expand();

    // `1 / ((k + lambda p)^2 - m^2)` in powers of `1 / (k^2 - m^2)`, beside
    // the two propagators that carry `k`.
    let compact = |vector: Symbol, id: usize| {
        function!(
            vector,
            id,
            LibraryRep::from(Minkowski {}).to_symbolic([Atom::var(GS.dim)])
        )
    };
    let k = compact(GS.loop_mom, 1);
    let shift = |edge: usize, sign: i64| {
        let p = compact(GS.emr_mom, edge);
        Atom::num(2 * sign) * &lambda * ETS.metric_literal(&k, &p)
            + lambda.pow(2) * ETS.metric_literal(&p, &p)
    };
    let shifts = [shift(2, -1), shift(1, 1)];
    let settings = VakintSettings::default().true_settings();
    let mass_squared = vakint_parse!("mUVsq").expect("the vacuum mass parses");
    let mut orders = vec![Atom::Zero; 4];
    for denominators in 0..=3 {
        let power = 3 + i64::from(denominators);
        let expansion = (0..=denominators).fold(Atom::Zero, |sum, first| {
            sum + (-&shifts[0]).pow(first) * (-&shifts[1]).pow(denominators - first)
        });
        let numerator = (&trace * expansion).expand();
        for (order, total) in orders.iter_mut().enumerate() {
            let coefficient = if order == 0 {
                numerator.replace(lambda.clone()).with(Atom::Zero)
            } else {
                numerator.coefficient(lambda.pow(order))
            };
            if coefficient.is_zero() {
                continue;
            }
            let resolved = tadpole_bridge(&coefficient, LorentzCtx::ClosedLarin, &settings, power)?;
            *total += evaluate_tadpole(resolved, &settings, power)?
                .replace(mass.clone())
                .with(mass_squared.sqrt());
        }
    }
    let finite = orders
        .iter()
        .map(|order| {
            let restored = Integrated::restore_numerator(order.clone())?;
            Ok(physical_laurent(&restored)?.remove(2))
        })
        .collect::<Result<Vec<_>>>()?;
    let [constant, linear, quadratic, cubic] = &finite[..] else {
        panic!("four orders of the gluon momenta");
    };
    for lower in [constant, linear, quadratic] {
        assert!(vanishes(lower), "gauge invariance forbids {lower}");
    }

    // Contract the port of the axial current with the incoming momentum.
    let port = |hedge: u16| {
        Minkowski {}
            .new_rep(GS.dim)
            .to_symbolic([Aind::Hedge(hedge, 1).to_atom()])
    };
    let contracted = distribute_levi_civita_vectors(
        &cubic
            .replace(port(0))
            .with(compact(GS.emr_mom, 1) + compact(GS.emr_mom, 2)),
    );
    let color = function!(CS.t, W_.x___);
    let divergence = simplify(
        &SymbolicTensor::infer_indexed(contracted.replace(color).with(Atom::one()).expand())?,
        &LorentzCtx::ClosedLarin,
    )?
    .expression()
    .expand();
    let (first, second) = (compact(GS.emr_mom, 1), compact(GS.emr_mom, 2));
    let dot = |left: &Atom, right: &Atom| function!(SPENSO_TAG.dot, left, right);
    let structure = (dot(&first, &first) + dot(&second, &second) + dot(&first, &second))
        * function!(*EPSILON_SYMBOL, &first, &second, port(1), port(2));
    let restoration =
        Atom::var(symbol!("UFO::GC_11")).pow(2) / (Atom::num(3) * Atom::var(Symbol::PI).pow(2));
    let triangle = Atom::var(symbol!("UFO::GC_11")).pow(2)
        / (Atom::num(24) * Atom::var(Symbol::PI).pow(2) * &mass_squared);
    let expected = restoration * triangle * &coupling * structure;
    assert!(
        (&divergence - &expected).expand().is_zero(),
        "the restored vertex multiplies the triangle: {divergence} vs {expected}"
    );

    // Per unit axial coupling, `a_t = -a_b`.
    let [top, bottom] = ["UFO::MT", "UFO::MB"].map(|mass| {
        divergence
            .replace(mass_squared.clone())
            .with(Atom::var(symbol!(mass)).pow(2))
    });
    assert!(
        !(top - bottom).expand().is_zero(),
        "the restoration survives the anomaly-free doublet"
    );
    Ok(())
}
