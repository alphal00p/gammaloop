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

use idenso::dirac::GammaSimplifySettings;
use idenso::epsilon::EPSILON_SYMBOL;
use idenso::tensor::AlgebraSettings;
use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
use symbolica::atom::Symbol;
use symbolica::symbol;

use super::ndr_tests::{nested_forest, vanishes, vertex_named};
use super::*;
use crate::initialisation::test_initialise;
use crate::numerator::AppliedFeynmanRule;
use crate::uv::lorentz::UvLorentzScheme;
use crate::uv::lorentz::tests::{SINGLET_TRIANGLE, SINGLET_VERTEX, singlet_vertex};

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

fn singlet(flavour: &str, reversed: bool, part: Part) -> Result<SingletCts> {
    let mut graph = singlet_vertex(flavour, reversed);
    let z = vertex_named(&graph, "z");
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
