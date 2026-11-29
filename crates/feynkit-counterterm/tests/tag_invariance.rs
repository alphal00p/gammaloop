//! The evanescent tag is a property of the integrand, not of the way it is
//! written (report 02_method sec:m-K, "the tag at any loop order": the tensor
//! reduction comes first, in `d` dimensions, on the integrand as generated).
//!
//! Each family below writes one integrand in several equivalent forms: the loop
//! momentum as a slash pair `kslash ... kslash`, through explicit full
//! components `gamma^a k_a ... gamma^b k_b`, in the reduced form
//! `k^2/d gamma^a ... gamma_a`, with the trace rotated, with renamed dummies,
//! and (where the projectors allow it) with barred loop momenta. Every form
//! must give the same coefficient of every `eta^r eps^k`, not only the same
//! value at `eta = eps`.
//!
//! The integrands are attached to the `phi^4` bubble with the first line
//! squared (`edge_powers`), so that a numerator of rank two in the loop
//! momentum makes the graph logarithmically divergent and its pole
//! independent of the external momenta.

use std::collections::BTreeMap;

use feynkit_counterterm::{
    CountertermExtractor, CountertermLaurent, CountertermRequest, LaurentKey,
};
use feynkit_generator::{GenerationOptions, Process};
use feynkit_graph::{EdgeId, FeynmanDiagram, symbols};
use feynkit_model::Model;
use idenso::{
    dirac::{AGS, BmhvSpaces, GammaScheme, GammaSimplifySettings},
    representations::Bispinor,
    tensor::{AlgebraSettings, SymbolicTensor},
};
use spenso::{
    network::library::symbolic::ETS,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, FunctionBuilder},
    symbol,
};

fn spaces() -> BmhvSpaces {
    BmhvSpaces::new(symbol!("tag_test::d"), symbol!("tag_test::dh")).unwrap()
}

fn extractor() -> CountertermExtractor {
    CountertermExtractor::new(spaces(), symbol!("tag_test::eps"), symbol!("tag_test::eta"))
}

fn bubble() -> FeynmanDiagram {
    let options = GenerationOptions::default()
        .threads(1)
        .with_loop_count(1, 1)
        .unwrap();
    Process::new(["phi", "phi"], ["phi", "phi"])
        .generate_diagrams(Model::phi4(), &options)
        .unwrap()
        .diagrams
        .remove(0)
}

/// The loop momentum: the first line of the bubble (edge 4).
const LOOP_EDGE: usize = 4;

#[derive(Clone, Copy, PartialEq)]
enum Space {
    Bar,
    Hat,
    Full,
}

fn dimension(space: Space) -> Atom {
    match space {
        Space::Bar => Atom::num(4),
        Space::Hat => Atom::var(spaces().hat()),
        Space::Full => Atom::var(spaces().full()),
    }
}

/// The symbolic representation `mink(D)` of a space, with optional index.
fn mink(space: Space, indices: Vec<Atom>) -> Atom {
    match space {
        Space::Bar => Minkowski {}.new_rep(4).to_symbolic(indices),
        Space::Hat => Minkowski {}.new_rep(spaces().hat()).to_symbolic(indices),
        Space::Full => Minkowski {}.new_rep(spaces().full()).to_symbolic(indices),
    }
}

fn index(name: &str) -> Atom {
    Atom::var(symbol!(&format!("tag_test::{name}")))
}

fn slot(space: Space, name: &str) -> Atom {
    mink(space, vec![index(name)])
}

/// The loop momentum, compact (`None`) or with a component index.
fn k(space: Space, component: Option<&str>) -> Atom {
    let representation = match component {
        None => mink(space, vec![]),
        Some(name) => slot(space, name),
    };
    symbols::momentum().call((LOOP_EDGE, representation))
}

fn k_squared() -> Atom {
    ETS.metric_literal(k(Space::Full, None), k(Space::Full, None))
}

/// One matrix of a trace.
#[derive(Clone)]
enum Letter {
    /// `gamma^name` in a space.
    Index(Space, &'static str),
    /// The slashed loop momentum in a space.
    Slash(Space),
    Gamma5,
    Projector(bool),
}

/// `tr(letters)` with spinor indices `s0, s1, ...`.
fn trace(letters: &[Letter]) -> Atom {
    let bis = |n: usize| {
        Bispinor {}
            .new_rep(4)
            .to_symbolic([index(&format!("s{}", n % letters.len()))])
    };
    let mut product = Atom::one();
    for (n, letter) in letters.iter().enumerate() {
        let (head, argument) = match letter {
            Letter::Index(space, name) => (AGS.gamma, Some(slot(*space, name))),
            Letter::Slash(space) => (AGS.gamma, Some(k(*space, None))),
            Letter::Gamma5 => (AGS.gamma5, None),
            Letter::Projector(plus) => (if *plus { AGS.projp } else { AGS.projm }, None),
        };
        let mut builder = FunctionBuilder::new(head)
            .add_arg(bis(n))
            .add_arg(bis(n + 1));
        if let Some(argument) = argument {
            builder = builder.add_arg(argument);
        }
        product *= builder.finish();
    }
    product
}

/// The slashes of `letters` written as `gamma^a k_a` with fresh full indices.
fn with_components(letters: &[Letter]) -> Atom {
    let names = ["c0", "c1", "c2", "c3"];
    let mut used = 0;
    let mut components = Atom::one();
    let rewritten = letters
        .iter()
        .map(|letter| match letter {
            Letter::Slash(Space::Full) => {
                let name = names[used];
                used += 1;
                components *= k(Space::Full, Some(name));
                Letter::Index(Space::Full, name)
            }
            other => other.clone(),
        })
        .collect::<Vec<_>>();
    trace(&rewritten) * components
}

/// The pair of full slashes of `letters` replaced by `k^2/d gamma^r ... gamma_r`.
fn reduced(letters: &[Letter]) -> Atom {
    let rewritten = letters
        .iter()
        .map(|letter| match letter {
            Letter::Slash(Space::Full) => Letter::Index(Space::Full, "r"),
            other => other.clone(),
        })
        .collect::<Vec<_>>();
    trace(&rewritten) * k_squared() / dimension(Space::Full)
}

fn rotated(letters: &[Letter], by: usize) -> Vec<Letter> {
    let mut letters = letters.to_vec();
    letters.rotate_left(by);
    letters
}

fn extract(numerator: Atom) -> CountertermLaurent {
    extractor()
        .extract(
            &bubble(),
            &CountertermRequest::one_loop()
                .with_numerator(numerator)
                .with_edge_powers(BTreeMap::from([(EdgeId(LOOP_EDGE), 2)])),
        )
        .unwrap()
}

/// Whether two tensor expressions agree after the scheme's canonicalisation.
fn same(actual: &Atom, expected: &Atom) -> bool {
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces()))),
        epsilon: true,
        ..Default::default()
    };
    SymbolicTensor::infer(actual - expected)
        .unwrap()
        .simplify_algebra(&settings)
        .unwrap()
        .to_dots()
        .unwrap()
        .expression()
        .expand()
        == Atom::Zero
}

fn pole(laurent: &CountertermLaurent, tag: u32) -> Atom {
    laurent
        .coefficient(LaurentKey { tag, eps: -1 })
        .map(|coefficient| coefficient.expression().clone())
        .unwrap_or(Atom::Zero)
}

/// Every form gives the same `N0` and `N1`; returns them.
#[track_caller]
fn assert_invariant(forms: &[(&str, Atom)]) -> (Atom, Atom) {
    let results = forms
        .iter()
        .map(|(label, form)| {
            let laurent = extract(form.clone());
            assert!(
                laurent.poles_independent_of(extractor().uv_mass().as_view()),
                "{label}: M_UV in a pole"
            );
            (label, pole(&laurent, 0), pole(&laurent, 1))
        })
        .collect::<Vec<_>>();
    let (reference, n0, n1) = &results[0];
    for (label, other_n0, other_n1) in &results[1..] {
        assert!(
            same(other_n0, n0),
            "N0 of {label}: {other_n0}\nN0 of {reference}: {n0}"
        );
        assert!(
            same(other_n1, n1),
            "N1 of {label}: {other_n1}\nN1 of {reference}: {n1}"
        );
    }
    (n0.clone(), n1.clone())
}

fn forms(letters: &[Letter], rotation: usize) -> Vec<(&'static str, Atom)> {
    vec![
        ("slash pair", trace(letters)),
        ("components", with_components(letters)),
        ("reduced", reduced(letters)),
        ("rotated slash pair", trace(&rotated(letters, rotation))),
        ("rotated reduced", reduced(&rotated(letters, rotation))),
    ]
}

/// Report review (C): `tr(kslash gbar^s kslash gbar_s)` gave different tags with
/// the algebra before the reduction and in reduced form. Now every form splits
/// the full pair of this mixed word (`g = gbar + ghat`), and its hatted cycle is
/// tagged in all of them.
#[test]
fn slash_pairs_and_reduced_forms_give_the_same_tag() {
    use Letter::{Index, Slash};
    let letters = [
        Slash(Space::Full),
        Index(Space::Bar, "s"),
        Slash(Space::Full),
        Index(Space::Bar, "s"),
    ];
    let (n0, n1) = assert_invariant(&forms(&letters, 1));
    assert!(!n0.is_zero());
    assert!(!n1.is_zero());
}

/// A chiral loop (projectors on both arcs of the pair): the hatted part of the
/// loop momentum is annihilated, so the barred form is an equivalent writing
/// and `N1 = 0`, as for every ghost-number-0 graph of the report.
#[test]
fn chiral_loops_have_no_tag_in_any_form() {
    use Letter::{Index, Projector, Slash};
    // Yukawa-like: tr(PR kslash PL kslash).
    let yukawa = |space| {
        vec![
            Projector(true),
            Slash(space),
            Projector(false),
            Slash(space),
        ]
    };
    let mut family = forms(&yukawa(Space::Full), 2);
    family.push(("barred loop momentum", trace(&yukawa(Space::Bar))));
    let (n0, n1) = assert_invariant(&family);
    assert!(!n0.is_zero());
    assert!(n1.is_zero(), "N1 = {n1}");
    // Vacuum-polarisation-like: tr(gbar^m PL kslash gbar_m PL kslash).
    let polarisation = |space| {
        vec![
            Index(Space::Bar, "m"),
            Projector(false),
            Slash(space),
            Index(Space::Bar, "m"),
            Projector(false),
            Slash(space),
        ]
    };
    let mut family = forms(&polarisation(Space::Full), 3);
    family.push(("barred loop momentum", trace(&polarisation(Space::Bar))));
    family.push((
        "PL PL in place of PL",
        trace(&[
            Index(Space::Bar, "m"),
            Projector(false),
            Projector(false),
            Slash(Space::Full),
            Index(Space::Bar, "m"),
            Projector(false),
            Slash(Space::Full),
        ]),
    ));
    let (n0, n1) = assert_invariant(&family);
    assert!(!n0.is_zero());
    assert!(n1.is_zero(), "N1 = {n1}");
}

/// A pair separated by `gamma5` on both arcs is split, and its hatted cycle is
/// a genuine tag: `N1 != 0`, the same in every form. Rewriting `gamma5` past
/// barred matrices does not change it.
#[test]
fn split_pairs_carry_the_same_tag_in_every_form() {
    use Letter::{Gamma5, Index, Slash};
    let letters = [
        Slash(Space::Full),
        Gamma5,
        Index(Space::Bar, "m"),
        Slash(Space::Full),
        Index(Space::Bar, "n"),
        Gamma5,
    ];
    let mut family = forms(&letters, 4);
    // gamma5 gbar^m = -gbar^m gamma5.
    family.push((
        "gamma5 moved past gbar (sign)",
        -trace(&[
            Slash(Space::Full),
            Index(Space::Bar, "m"),
            Gamma5,
            Slash(Space::Full),
            Index(Space::Bar, "n"),
            Gamma5,
        ]),
    ));
    let (_, n1) = assert_invariant(&family);
    assert!(!n1.is_zero(), "the split pair must be tagged");
}

/// Free names do not matter: the same integrand with other dummy and spinor
/// labels.
#[test]
fn dummy_names_do_not_change_the_result() {
    use Letter::{Gamma5, Index, Slash};
    let first = [
        Slash(Space::Full),
        Index(Space::Bar, "m"),
        Gamma5,
        Index(Space::Bar, "m"),
        Slash(Space::Full),
        Index(Space::Hat, "n"),
        Index(Space::Hat, "n"),
        Gamma5,
    ];
    let second = [
        Slash(Space::Full),
        Index(Space::Bar, "z"),
        Gamma5,
        Index(Space::Bar, "z"),
        Slash(Space::Full),
        Index(Space::Hat, "a"),
        Index(Space::Hat, "a"),
        Gamma5,
    ];
    let mut family = forms(&first, 5);
    family.push(("renamed", trace(&second)));
    family.push(("renamed, rotated", trace(&rotated(&second, 3))));
    let _ = assert_invariant(&family);
}

/// Split vertex rules write a hatted structure as full minus barred (the
/// breaking vertex of the one-family model, `gamma.P - gammabar.Pbar`). With
/// the reduction first, that writing must keep the tag of the hatted loop
/// momentum (`khat^2 -> dh k^2/d`, report sec:m-K), not become the untagged
/// `k^2 - kbar^2` the report forbids.
#[test]
fn a_hatted_loop_momentum_written_as_full_minus_barred_keeps_its_tag() {
    use Letter::{Index, Projector, Slash};
    let word = |middle: Space| {
        // The vertex slash next to a propagator slash, as in the breaking
        // vertex `(gamma.P) P_R` of the one-family model.
        vec![
            Index(Space::Bar, "m"),
            Projector(false),
            Slash(Space::Full),
            Slash(middle),
            Index(Space::Bar, "m"),
            Projector(true),
        ]
    };
    let family = [
        ("hatted slash", trace(&word(Space::Hat))),
        (
            "full minus barred slash",
            trace(&word(Space::Full)) - trace(&word(Space::Bar)),
        ),
        (
            "rotated hatted slash",
            trace(&rotated(&word(Space::Hat), 2)),
        ),
    ];
    let (_, n1) = assert_invariant(&family);
    assert!(!n1.is_zero(), "the hatted loop momentum must be tagged");
}
