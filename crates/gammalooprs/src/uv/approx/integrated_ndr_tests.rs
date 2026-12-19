//! NDR reduction of open fermion lines through the analytic UV bridge, and its
//! nesting into enclosing vertex corrections.
//!
//! Each reference anticommutes `gamma5` to the right end of the open line by
//! hand, flipping the sign of every slash and gamma it passes while mass terms
//! keep theirs, and is then reduced with the conventional algebra, which never
//! moves `gamma5`. Nested levels compose like an integrated child counterterm
//! reinserted into its parent: the child's Laurent coefficient multiplies the
//! tree structure that the enclosing level integrates.

use std::cell::Cell;

use idenso::representations::Bispinor;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::subgraph::InternalSubGraph;
use spenso::structure::slot::DummyAind;
use symbolica::coefficient::CoefficientView;
use symbolica::domains::float::RealLike;
use symbolica::symbol;
use vakint::TensorReductionMethod;
use vakint::VakintSettings as BackendSettings;
use vakint::symbols::S as VK;

use super::tests::{evaluate_tadpole, tadpole_bridge};
use super::*;
use crate::graph::Graph;
use crate::initialisation::test_initialise;
use crate::numerator::AppliedFeynmanRule;
use crate::utils;
use crate::uv::approx::local_4d::{Full4dCts, uv_limit};
use crate::uv::hedge_poset::OwnedForestNode;
use crate::uv::lorentz::UvLorentzScheme;
use crate::uv::{Spinney, UVgenerationSettings};

fn named(name: &str) -> Atom {
    Atom::var(symbol!(&format!("ndr_nested_test::{name}")))
}

fn lorentz(index: &Atom) -> Atom {
    Minkowski {}.new_rep(GS.dim).to_symbolic([index.clone()])
}

fn spinor(index: Atom) -> Atom {
    Bispinor {}.new_rep(4).to_symbolic([index])
}

fn dummy() -> Atom {
    Aind::new_dummy().to_atom()
}

/// One Dirac factor of an open line.
#[derive(Clone)]
enum Factor {
    /// `sign * gamma^index`.
    Gamma { index: Atom, sign: i64 },
    /// `sign * kslash + mass` of the loop momentum.
    Slash { mass: Atom, sign: i64 },
    /// `gamma5`.
    Gamma5,
}

impl Factor {
    fn gamma(index: &Atom) -> Self {
        Self::Gamma {
            index: index.clone(),
            sign: 1,
        }
    }

    fn slash(mass: &Atom) -> Self {
        Self::Slash {
            mass: mass.clone(),
            sign: 1,
        }
    }

    fn between(&self, left: &Atom, right: &Atom) -> Atom {
        match self {
            Self::Gamma { index, sign } => {
                Atom::num(*sign) * function!(AGS.gamma, left, right, lorentz(index))
            }
            Self::Slash { mass, sign } => {
                let index = dummy();
                Atom::num(*sign)
                    * function!(AGS.gamma, left, right, lorentz(&index))
                    * function!(GS.loop_mom, 1, lorentz(&index))
                    + mass * function!(ETS.metric, left, right)
            }
            Self::Gamma5 => function!(AGS.gamma5, left, right),
        }
    }

    /// This factor after `gamma5` has passed it from the left.
    fn anticommuted(&self) -> Self {
        match self {
            Self::Gamma { index, sign } => Self::Gamma {
                index: index.clone(),
                sign: -sign,
            },
            Self::Slash { mass, sign } => Self::Slash {
                mass: mass.clone(),
                sign: -sign,
            },
            Self::Gamma5 => Self::Gamma5,
        }
    }
}

/// The product of `factors` between the spinor ports `a` and `b`, or the
/// closed trace of `factors` when `a` is `b`.
fn word(factors: &[Factor], a: &Atom, b: &Atom) -> Atom {
    let mut slots = vec![a.clone()];
    slots.extend((1..factors.len()).map(|_| spinor(dummy())));
    slots.push(b.clone());
    factors
        .iter()
        .zip(slots.windows(2))
        .map(|(factor, ends)| factor.between(&ends[0], &ends[1]))
        .fold(Atom::one(), |product, factor| product * factor)
}

/// `factors` with its one `gamma5` anticommuted to the right end by hand.
fn anticommuted_to_right_end(factors: &[Factor]) -> Vec<Factor> {
    let position = factors
        .iter()
        .position(|factor| matches!(factor, Factor::Gamma5))
        .expect("the open line carries one gamma5");
    factors[..position]
        .iter()
        .cloned()
        .chain(factors[position + 1..].iter().map(Factor::anticommuted))
        .chain([Factor::Gamma5])
        .collect()
}

/// The open axial line `a -> b` with current port `mu`.
struct AxialLine {
    a: Atom,
    b: Atom,
    mu: Atom,
    tree: Atom,
}

impl AxialLine {
    fn new() -> Self {
        Self {
            a: spinor(named("a")),
            b: spinor(named("b")),
            mu: named("mu"),
            tree: named("axial_tree"),
        }
    }

    /// `gamma^alpha (kslash + mass) [inner] (kslash + mass) gamma_alpha`, the
    /// Feynman-gauge vertex correction around `inner`.
    fn vertex(&self, mass: &Atom, inner: &[Factor]) -> Vec<Factor> {
        let alpha = dummy();
        [Factor::gamma(&alpha), Factor::slash(mass)]
            .into_iter()
            .chain(inner.iter().cloned())
            .chain([Factor::slash(mass), Factor::gamma(&alpha)])
            .collect()
    }

    /// The axial tree `gamma^mu gamma5`.
    fn axial(&self) -> [Factor; 2] {
        [Factor::gamma(&self.mu), Factor::Gamma5]
    }

    /// The coefficient of the axial tree in an integrated open line; the line
    /// must carry no other spinor structure and no loop momentum.
    fn tree_coefficient(&self, integrated: &Atom) -> Atom {
        let marked = integrated
            .replace(
                function!(AGS.gamma, &self.a, W_.x_, lorentz(&self.mu))
                    * function!(AGS.gamma5, W_.x_, &self.b),
            )
            .with(self.tree.clone())
            .expand();
        let coefficient = marked.coefficient(&self.tree);
        assert!(
            (&marked - &coefficient * &self.tree).expand().is_zero(),
            "the open line integrates to its axial tree alone: {integrated}"
        );
        for symbol in [AGS.gamma, AGS.gamma5, GS.loop_mom, VK.k, VK.dot] {
            assert!(
                !coefficient.contains_symbol(symbol),
                "no Dirac structure or active loop momentum survives: {coefficient}"
            );
        }
        coefficient
    }

    /// The axial-tree Laurent coefficient of one integrated level, under NDR
    /// and through the anticommuted conventional reference. `scalar` is an
    /// additional closed factor of the integrand.
    fn level(&self, factors: &[Factor], scalar: &Atom, power: i64) -> Result<[Atom; 2]> {
        let settings = VakintSettings::default().true_settings();
        let integrate = |factors: &[Factor], lorentz: LorentzCtx| -> Result<Atom> {
            let numerator = word(factors, &self.a, &self.b) * scalar;
            let resolved = tadpole_bridge(&numerator, lorentz, &settings, power)?;
            Ok(self.tree_coefficient(&evaluate_tadpole(resolved, &settings, power)?))
        };
        Ok([
            integrate(factors, LorentzCtx::Ndr)?,
            integrate(
                &anticommuted_to_right_end(factors),
                LorentzCtx::Conventional,
            )?,
        ])
    }
}

/// The Laurent coefficients of `expression` from `epsilon^lowest` through
/// `epsilon^0`.
pub(in crate::uv) fn laurent(expression: &Atom, lowest: i64) -> Result<Vec<Atom>> {
    let expanded = series(expression, 1)?;
    Ok((lowest..=0)
        .map(|power| {
            expanded
                .terms()
                .filter(|(order, _)| *order == power)
                .fold(Atom::Zero, |sum, (_, coefficient)| sum + coefficient)
        })
        .collect())
}

/// Whether `difference` vanishes up to floating-point residues below `1e-60`:
/// Vakint substitutes its transcendental constants with about a hundred digits,
/// and the products of nested levels associate them differently.
pub(in crate::uv) fn vanishes(difference: &Atom) -> bool {
    let negligible = |term: AtomView<'_>| {
        let number = match term {
            AtomView::Num(number) => Some(number),
            AtomView::Mul(product) => product.iter().find_map(|factor| match factor {
                AtomView::Num(number) => Some(number),
                _ => None,
            }),
            _ => None,
        };
        number.is_some_and(|number| {
            matches!(
                number.get_coeff_view(),
                CoefficientView::Float(real, imaginary)
                    if real.to_float().to_f64().abs() < 1e-60
                        && imaginary.to_float().to_f64().abs() < 1e-60
            )
        })
    };
    let difference = difference.expand();
    match difference.as_view() {
        AtomView::Add(sum) => sum.iter().all(negligible),
        AtomView::Num(_) if difference.is_zero() => true,
        term => negligible(term),
    }
}

fn assert_laurent_agree(label: &str, ndr: &Atom, reference: &Atom, lowest: i64) -> Result<()> {
    let ndr = laurent(ndr, lowest)?;
    let reference = laurent(reference, lowest)?;
    for (power, (ndr, reference)) in (lowest..).zip(ndr.iter().zip(&reference)) {
        let difference = ndr - reference;
        assert!(
            vanishes(&difference),
            "{label}: NDR differs from the anticommuted reference at epsilon^{power}: difference {difference}"
        );
    }
    assert!(
        !vanishes(&ndr[0]),
        "{label}: the leading epsilon^{lowest} axial coefficient must be nonzero"
    );
    Ok(())
}

/// `gamma5 (kslash + m)` between distinct ports anticommutes to
/// `(-kslash + m) gamma5` in both Vakint tensor reductions: contracted with
/// `k.p + m`, the slash term integrates to `-k^2/d pslash gamma5` and the mass
/// term to `+m^2 gamma5`, with both external spinor ports intact.
#[test]
fn ndr_open_line_anticommutes_gamma5_in_both_reduction_backends() -> Result<()> {
    test_initialise()?;
    let line = AxialLine::new();
    let mass = named("m");
    let sigma = dummy();
    let momentum = |index: &Atom| function!(GS.emr_mom, 7, lorentz(index));
    let numerator = word(&[Factor::Gamma5, Factor::slash(&mass)], &line.a, &line.b)
        * (function!(GS.loop_mom, 1, lorentz(&sigma)) * momentum(&sigma) + &mass);
    let source = AppliedFeynmanRule::new(numerator.clone())?.expr;
    let ndr = simplify(&source, &LorentzCtx::Ndr)?;
    assert!(ndr.expression().contains(&line.a) && ndr.expression().contains(&line.b));
    let k_squared = VK.dot(function!(VK.k, 1), function!(VK.k, 1));
    let d = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
    let slashed = named("pslash_gamma5");
    let scalar = named("gamma5");
    for tensor_reduction_method in [
        TensorReductionMethod::FeynKit,
        TensorReductionMethod::AlphaLoop,
    ] {
        for project_onto_tensor_integrals in [true, false] {
            let settings = BackendSettings {
                tensor_reduction_method,
                project_onto_tensor_integrals,
                ..VakintSettings::default().true_settings()
            };
            let resolved = tadpole_bridge(&numerator, LorentzCtx::Ndr, &settings, 3)?;
            let marked = resolved
                .replace(
                    function!(AGS.gamma, &line.a, W_.x_, W_.y_)
                        * function!(AGS.gamma5, W_.x_, &line.b)
                        * function!(VK.p, 7, W_.y_),
                )
                .with(slashed.clone())
                .replace(function!(AGS.gamma5, &line.a, &line.b))
                .with(scalar.clone());
            let expected = -(&k_squared / &d) * &slashed + mass.pow(2) * &scalar;
            assert!(
                (&marked - &expected).expand().together().is_zero(),
                "{tensor_reduction_method:?}, projected={project_onto_tensor_integrals}: {resolved}"
            );
        }
    }
    Ok(())
}

/// Two-loop nested open vertices in both child orientations.
///
/// (a) The integrated vector self-energy child `S kslash` inside a massive
/// axial parent vertex. (b) The integrated one-loop axial vertex child,
/// reinserted into an enclosing massive vertex correction.
#[test]
fn ndr_two_loop_nested_open_vertices_match_the_anticommuted_reference() -> Result<()> {
    test_initialise()?;
    let line = AxialLine::new();
    let mass = named("m");
    let massless = Atom::Zero;
    let one = Atom::one();

    // (a) The child self-energy, expanded to first order in its external
    // momentum p: gamma^a pslash gamma_a / D^2 - gamma^a kslash gamma_a 2 k.p / D^3.
    // Its vector line keeps one algebra in both schemes.
    let settings = VakintSettings::default().true_settings();
    let (c, e) = (spinor(named("c")), spinor(named("e")));
    let (alpha, rho, sigma) = (dummy(), dummy(), dummy());
    let p = |index: &Atom| function!(GS.emr_mom, 7, lorentz(index));
    let k = |index: &Atom| function!(GS.loop_mom, 1, lorentz(index));
    let gamma =
        |left: &Atom, right: &Atom, index: &Atom| function!(AGS.gamma, left, right, lorentz(index));
    let (f, g) = (spinor(dummy()), spinor(dummy()));
    let external = gamma(&c, &f, &alpha) * gamma(&f, &g, &rho) * p(&rho) * gamma(&g, &e, &alpha);
    let internal = Atom::num(-2)
        * gamma(&c, &f, &alpha)
        * gamma(&f, &g, &rho)
        * k(&rho)
        * gamma(&g, &e, &alpha)
        * k(&sigma)
        * p(&sigma);
    let self_energy = |lorentz: LorentzCtx| -> Result<Atom> {
        let integrated = evaluate_tadpole(
            tadpole_bridge(&external, lorentz, &settings, 2)?,
            &settings,
            2,
        )? + evaluate_tadpole(
            tadpole_bridge(&internal, lorentz, &settings, 3)?,
            &settings,
            3,
        )?;
        let slashed = named("child_pslash");
        let marked = integrated
            .replace(function!(AGS.gamma, &c, &e, W_.y_) * function!(VK.p, 7, W_.y_))
            .with(slashed.clone())
            .expand();
        let coefficient = marked.coefficient(&slashed);
        assert!((&marked - &coefficient * &slashed).expand().is_zero());
        Ok(coefficient)
    };
    let [child, child_reference] = [
        self_energy(LorentzCtx::Ndr)?,
        self_energy(LorentzCtx::Conventional)?,
    ];
    assert_laurent_agree("vector self-energy child", &child, &child_reference, -1)?;
    // gamma^b (lslash + m) [S lslash] (lslash + m) gamma^mu gamma5 (lslash + m) gamma_b.
    let beta = dummy();
    let parent = [
        Factor::gamma(&beta),
        Factor::slash(&mass),
        Factor::slash(&massless),
        Factor::slash(&mass),
        Factor::gamma(&line.mu),
        Factor::Gamma5,
        Factor::slash(&mass),
        Factor::gamma(&beta),
    ];
    let [ndr, reference] = line.level(&parent, &one, 4)?;
    assert_laurent_agree(
        "(a) vector child in an axial parent",
        &(&child * &ndr),
        &(&child_reference * &reference),
        -2,
    )?;

    // (b) The axial child, then the enclosing massive vertex around its tree.
    let [axial_child, axial_child_reference] =
        line.level(&line.vertex(&massless, &line.axial()), &one, 3)?;
    let [enclosing, enclosing_reference] =
        line.level(&line.vertex(&mass, &line.axial()), &one, 3)?;
    assert_laurent_agree(
        "(b) axial child in an enclosing vertex",
        &(&axial_child * &enclosing),
        &(&axial_child_reference * &enclosing_reference),
        -2,
    )?;
    Ok(())
}

/// Three-deep nested open vertex: the one-loop axial child reinserted through
/// two enclosing vertex corrections. The outermost integrand also carries a
/// vector-only closed fermion trace beside the open axial line. The enclosing
/// double pole multiplies the child's nonzero `epsilon^2` coefficient, which
/// therefore reaches `epsilon^0`.
#[test]
fn ndr_three_loop_nested_open_vertex_keeps_the_child_epsilon_squared() -> Result<()> {
    test_initialise()?;
    let line = AxialLine::new();
    let mass = named("m");
    let top = named("mt");
    let one = Atom::one();
    let [child, child_reference] = line.level(&line.vertex(&Atom::Zero, &line.axial()), &one, 3)?;
    let [middle, middle_reference] = line.level(&line.vertex(&mass, &line.axial()), &one, 3)?;
    // The outer gluon couples through a closed top trace,
    // Tr[gamma_beta (kslash + mt) gamma_gamma (kslash + mt)], in place of its
    // metric, with one more propagator.
    let (beta, gamma) = (dummy(), dummy());
    let outer = [Factor::gamma(&beta), Factor::slash(&mass)]
        .into_iter()
        .chain(line.axial())
        .chain([Factor::slash(&mass), Factor::gamma(&gamma)])
        .collect::<Vec<_>>();
    let closed = spinor(dummy());
    let trace = word(
        &[
            Factor::gamma(&beta),
            Factor::slash(&top),
            Factor::gamma(&gamma),
            Factor::slash(&top),
        ],
        &closed,
        &closed,
    );
    let [outer, outer_reference] = line.level(&outer, &trace, 4)?;
    let enclosing = &middle * &outer;
    let laurent_child = laurent(&child, -1)?;
    let child_epsilon_squared = series(&child, 3)?
        .terms()
        .filter(|(power, _)| *power == 2)
        .fold(Atom::Zero, |sum, (_, coefficient)| sum + coefficient);
    assert!(!laurent_child[0].expand().is_zero());
    assert!(!child_epsilon_squared.expand().is_zero());
    assert!(!laurent(&enclosing, -2)?[0].expand().is_zero());
    assert_laurent_agree(
        "three-loop nested vertex",
        &(&child * &enclosing),
        &(&child_reference * &middle_reference * &outer_reference),
        -3,
    )?;
    // Truncating the child before epsilon^2 loses a finite contribution.
    let truncated = truncate(&series(&child, 1)?, false) + truncate(&series(&child, 1)?, true);
    let full = laurent(&(&child * &enclosing), -3)?;
    let short = laurent(&(truncated * &enclosing), -3)?;
    assert!(
        !vanishes(&(&full[3] - &short[3])),
        "the child's epsilon^2 coefficient must reach epsilon^0 through the enclosing double pole"
    );
    Ok(())
}

/// The production nested forest of a two-loop open axial vertex: the one-loop
/// QCD correction of the `Z t t~` coupling inside an enclosing gluon exchange.
/// The `Z` vertex keeps only its axial `gamma^mu gamma5` monomials.
///
/// Edges: `3` (`a1 -> a2`), `4` (`a2 -> z`), `5` (`z -> b2`), `6` (`b2 -> b1`),
/// `7` (outer gluon), `8` (inner gluon). Along the spinor chain, `gamma5` at
/// `z` meets edge `4`, the gamma of `a2`, edge `3` and the gamma of `a1`
/// before the incoming port.
fn nested_axial_vertex() -> Result<Graph> {
    let mut graphs = Graph::from_dot(
        r#"digraph ndr_nested_axial_vertex {
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(1))),spenso::cof(3,gammalooprs::hedge(2)))"
            ext [style=invis]
            ext -> z:0 [id=0 particle=Z]
            ext -> a1:1 [id=1 particle=t]
            b1:2 -> ext [id=2 particle=t]
            a1:3 -> a2:4 [id=3 particle=t lmb_id=0]
            a2:5 -> z:6 [id=4 particle=t lmb_id=1]
            z:7 -> b2:8 [id=5 particle=t]
            b2:9 -> b1:10 [id=6 particle=t]
            a1:11 -> b1:12 [id=7 particle=g]
            a2:13 -> b2:14 [id=8 particle=g]
        }"#,
        &utils::load_generic_model("sm"),
    )?;
    let mut graph = graphs.remove(0);
    let z = vertex_named(&graph, "z");
    let expanded = graph.underlying[z].num.value.expression().expand();
    let AtomView::Add(terms) = expanded.as_view() else {
        panic!("the Z vertex has vector and axial monomials: {expanded}");
    };
    let axial = Atom::add_many(
        terms
            .iter()
            .filter(|term| term.contains_symbol(AGS.gamma5))
            .map(|term| term.to_owned())
            .collect::<Vec<_>>()
            .as_slice(),
    );
    graph.underlying[z].num.value = AppliedFeynmanRule::new(axial)?.expr;
    Ok(graph)
}

pub(super) fn vertex_named(graph: &Graph, name: &str) -> NodeIndex {
    graph
        .underlying
        .iter_nodes()
        .find(|(_, _, data)| data.name.value == name)
        .map(|(vertex, _, _)| vertex)
        .unwrap_or_else(|| panic!("fixture vertex {name}"))
}

/// The conventional reference of [`nested_axial_vertex`]: `gamma5` leaves the
/// `Z` vertex and is anticommuted by hand to the incoming port. The slash of
/// every propagator it passes flips sign while its mass term does not, and
/// every vertex gamma it passes flips sign.
fn anticommuted_reference(axial: &Graph) -> Result<Graph> {
    let mut graph = axial.clone();
    let z = vertex_named(&graph, "z");
    let vector = graph.underlying[z]
        .num
        .value
        .expression()
        .replace(function!(AGS.gamma5, W_.x_, W_.y_))
        .with(function!(ETS.metric, W_.x_, W_.y_));
    graph.underlying[z].num.value = AppliedFeynmanRule::new(vector)?.expr;
    for edge in [3, 4] {
        let flipped = graph.underlying[EdgeIndex(edge)]
            .num
            .value
            .expression()
            .replace(function!(AGS.gamma, W_.x___))
            .with(-function!(AGS.gamma, W_.x___));
        graph.underlying[EdgeIndex(edge)].num.value = AppliedFeynmanRule::new(flipped)?.expr;
    }
    for name in ["a1", "a2"] {
        let vertex = vertex_named(&graph, name);
        let flipped = -graph.underlying[vertex].num.value.expression();
        graph.underlying[vertex].num.value = AppliedFeynmanRule::new(flipped)?.expr;
    }
    Ok(graph)
}

pub(super) fn forest_node(
    graph: &Graph,
    edges: &[usize],
    topo_order: usize,
) -> Result<OwnedForestNode> {
    let mut selected = graph.empty_subgraph::<SuBitGraph>();
    for edge in edges {
        selected.add(graph[&EdgeIndex(*edge)].1);
    }
    Ok(OwnedForestNode {
        spinney: Spinney::with_scheme(
            InternalSubGraph::cleaned_filter_optimist(selected, graph.as_ref()),
            graph,
            &graph.loop_momentum_basis,
            ApproximationType::MUV,
            0,
        )?
        .expect("the vertex correction is UV divergent"),
        topo_order,
    })
}

const CHILD: [usize; 3] = [4, 5, 8];
const PARENT: [usize; 6] = [3, 4, 5, 6, 7, 8];

/// The settings of a one- or two-node forest under `scheme`, with Vakint's
/// expansion depth of a two-loop forest.
fn forest_settings(scheme: UvLorentzScheme) -> (UVgenerationSettings, BackendSettings) {
    let settings = UVgenerationSettings {
        generate_integrated: true,
        add_marker: false,
        lorentz_scheme: scheme,
        ..Default::default()
    };
    let vakint_settings = BackendSettings {
        number_of_terms_in_epsilon_expansion: 4,
        ..settings.vakint.true_settings()
    };
    (settings, vakint_settings)
}

/// The local and integrated counterterms of `edges` given the empty forest.
pub(super) fn root_counterterms(
    graph: &Graph,
    scheme: UvLorentzScheme,
    edges: &[usize],
) -> Result<(Local4dCts, IntegratedCts)> {
    let node = forest_node(graph, edges, 1)?;
    let root = OwnedForestNode {
        spinney: Spinney::empty(graph),
        topo_order: 0,
    };
    let (settings, vakint_settings) = forest_settings(scheme);
    let ctx = UVCtx::new(graph, &graph.model, &settings);
    let integrator = Integrated::new(utils::vakint()?, &vakint_settings);
    let seed = Full4dCts::from_factorized_local(&Local4dCts::root());
    let local = uv_limit(&seed, &ctx, &node, &root, &node, &root)?;
    let integrated = integrator.run(&local, &ctx, &node, &root, &node, &root)?;
    Ok((local, integrated))
}

/// The integrated counterterms of the forest nodes of a child and its parent
/// in `graph`, through `uv_limit`, `Integrated::run` and the recursion
/// boundary: the child, the parent given the child, and the parent given the
/// empty forest, whose sum is the overall counterterm of the parent.
pub(super) fn nested_forest(
    graph: &Graph,
    scheme: UvLorentzScheme,
    child_edges: &[usize],
    parent_edges: &[usize],
) -> Result<[IntegratedCts; 3]> {
    let (child_local, child_integrated) = root_counterterms(graph, scheme, child_edges)?;
    let given_child = parent_given_child(
        graph,
        scheme,
        child_edges,
        parent_edges,
        &child_local,
        &child_integrated,
    )?;
    let (_, overall_integrated) = root_counterterms(graph, scheme, parent_edges)?;
    Ok([child_integrated, given_child, overall_integrated])
}

/// The integrated counterterm of a parent given its child, whose local and
/// integrated counterterms cross the recursion boundary.
fn parent_given_child(
    graph: &Graph,
    scheme: UvLorentzScheme,
    child_edges: &[usize],
    parent_edges: &[usize],
    child_local: &Local4dCts,
    child_integrated: &IntegratedCts,
) -> Result<IntegratedCts> {
    let child = forest_node(graph, child_edges, 1)?;
    let parent = forest_node(graph, parent_edges, 2)?;
    let (settings, vakint_settings) = forest_settings(scheme);
    let ctx = UVCtx::new(graph, &graph.model, &settings);
    let integrator = Integrated::new(utils::vakint()?, &vakint_settings);
    let completed = Full4dCts::recursion_input(
        child_local,
        child_integrated,
        ApproximationType::MUV,
        false,
        child.lmb(),
    )?;
    let parent_local = uv_limit(&completed, &ctx, &parent, &child, &parent, &child)?;
    integrator.run(&parent_local, &ctx, &parent, &child, &parent, &child)
}

/// Replace the open current `gamma^mu`, with `gamma5` at the incoming end when
/// `axial`, by `marker`; nothing else of the spinor line may remain.
fn mark_current(expression: &Atom, axial: bool, marker: &Atom) -> Atom {
    let current = if axial {
        function!(
            SPENSO_TAG.chain,
            W_.a_,
            W_.b_,
            function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, W_.c_),
            function!(AGS.gamma5, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out)
        )
    } else {
        function!(AGS.gamma, W_.a_, W_.b_, W_.c_)
    };
    let marked = expression
        .replace(current)
        .with(marker.clone())
        .replace(function!(AGS.gamma, W_.a_, W_.x_, W_.c_) * function!(AGS.gamma5, W_.x_, W_.b_))
        .with(if axial { marker.clone() } else { Atom::Zero })
        .expand();
    for symbol in [AGS.gamma, AGS.gamma5, SPENSO_TAG.chain] {
        assert!(
            !marked.contains_symbol(symbol),
            "only the open current remains on the line: {marked}"
        );
    }
    marked
}

/// Local and integrated counterterms of the nested open axial vertex under
/// NDR, through the production forest: the child's integrated counterterm is
/// reinserted once and the enclosing integration closes every loop of the
/// parent. Both agree with the hand-anticommuted conventional reference at
/// every Laurent order, keep `gamma5` on the open spinor interface, and the
/// parent has a double pole.
#[test]
fn ndr_nested_forest_matches_the_anticommuted_reference() -> Result<()> {
    test_initialise()?;
    let graph = nested_axial_vertex()?;
    let parent = forest_node(&graph, &PARENT, 2)?;
    for (scheme, refused) in [
        (UvLorentzScheme::Conventional, true),
        (UvLorentzScheme::Bmhv, true),
        (UvLorentzScheme::Ndr, false),
        (UvLorentzScheme::NdrLarin, false),
    ] {
        assert_eq!(
            LorentzCtx::resolve(scheme, &graph, parent.subgraph(), &[]).is_err(),
            refused,
            "{scheme}"
        );
    }
    let ndr = nested_forest(&graph, UvLorentzScheme::Ndr, &CHILD, &PARENT)?;
    let reference = anticommuted_reference(&graph)?;
    assert!(
        LorentzCtx::resolve(
            UvLorentzScheme::Conventional,
            &reference,
            parent.subgraph(),
            &[]
        )
        .is_ok()
    );
    let reference = nested_forest(&reference, UvLorentzScheme::Conventional, &CHILD, &PARENT)?;
    let marker = named("open_current");
    let internal_momentum = |expression: &Atom, edges: &[usize]| {
        edges.iter().any(|&edge| {
            expression
                .pattern_match(
                    &function!(GS.emr_mom, edge, W_.x___).to_pattern(),
                    None,
                    None,
                )
                .next()
                .is_some()
        }) || expression.contains_symbol(GS.loop_mom)
    };
    for ((label, edges), (ndr, reference)) in [("child", &CHILD[..]), ("parent", &PARENT[..])]
        .into_iter()
        .zip(ndr.iter().zip(&reference))
    {
        let pole = ndr.physical_pole()?;
        assert!(
            pole.structure().logical_slots().len() > 2,
            "{label}: the open spinor and current ports survive"
        );
        assert!(
            !vanishes(&mark_current(pole.expression(), true, &marker)),
            "{label}: the axial pole is nonzero"
        );
        for (part, ndr, reference) in [
            ("pole", pole, reference.physical_pole()?),
            (
                "finite",
                ndr.physical_finite_counterterm()?,
                reference.physical_finite_counterterm()?,
            ),
        ] {
            assert!(
                ndr.expression().contains_symbol(AGS.gamma5),
                "{label} {part}: gamma5 stays on the open line: {}",
                ndr.expression()
            );
            assert!(
                !internal_momentum(ndr.expression(), edges),
                "{label} {part}: no active loop momentum survives: {}",
                ndr.expression()
            );
            let difference = mark_current(ndr.expression(), true, &marker)
                - mark_current(reference.expression(), false, &marker);
            for (power, coefficient) in series(&difference, 1)?.terms() {
                assert!(
                    power > 0 || vanishes(coefficient),
                    "{label} {part}: NDR differs from the anticommuted reference at epsilon^{power}: {coefficient}"
                );
            }
        }
    }
    let double_pole = laurent(ndr[1].physical_pole()?.expression(), -2)?;
    assert!(
        !vanishes(&double_pole[0]),
        "the nested parent has a double pole"
    );
    Ok(())
}

/// `depth` nested top-quark vertex corrections around the complete (vector
/// and axial) `Z` vertex: the fermion line `a1 -> .. -> a_depth -> z ->
/// b_depth -> .. -> b1` with a gluon from every `a_i` to `b_i`. Edge `0` is the
/// `Z`, edges `1` and `2` the external quarks; at `depth == 2` the edges agree
/// with [`nested_axial_vertex`].
fn nested_vertex_ladder(depth: usize) -> Result<Graph> {
    let mut ports = 0..;
    let mut edge = |from: &str, to: &str, id: usize, particle: &str, lmb: Option<usize>| {
        // Port labels are the hedge ids; the invisible external node has none.
        let mut port = |node: &str| {
            if node == "ext" {
                node.to_owned()
            } else {
                format!("{node}:{}", ports.next().unwrap_or_default())
            }
        };
        let (from, to) = (port(from), port(to));
        let lmb = lmb.map(|lmb| format!(" lmb_id={lmb}")).unwrap_or_default();
        format!("{from} -> {to} [id={id} particle={particle}{lmb}]\n")
    };
    let mut edges = String::new();
    edges += &edge("ext", "z", 0, "Z", None);
    edges += &edge("ext", "a1", 1, "t", None);
    edges += &edge("b1", "ext", 2, "t", None);
    for i in 1..depth {
        edges += &edge(
            &format!("a{i}"),
            &format!("a{}", i + 1),
            2 + i,
            "t",
            Some(i - 1),
        );
    }
    edges += &edge(&format!("a{depth}"), "z", depth + 2, "t", Some(depth - 1));
    edges += &edge("z", &format!("b{depth}"), depth + 3, "t", None);
    for i in (1..depth).rev() {
        edges += &edge(
            &format!("b{}", i + 1),
            &format!("b{i}"),
            depth + 4 + (depth - 1 - i),
            "t",
            None,
        );
    }
    for i in 1..=depth {
        edges += &edge(
            &format!("a{i}"),
            &format!("b{i}"),
            2 * depth + 2 + i,
            "g",
            None,
        );
    }
    let dot = format!(
        r#"digraph ndr_vertex_ladder_{depth} {{
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(1))),spenso::cof(3,gammalooprs::hedge(2)))"
            ext [style=invis]
            {edges}
        }}"#
    );
    let mut graphs = Graph::from_dot(&dot, &utils::load_generic_model("sm"))?;
    Ok(graphs.remove(0))
}

/// The edges of the innermost `level` rungs of [`nested_vertex_ladder`].
fn ladder_level(depth: usize, level: usize) -> Vec<usize> {
    let rungs = depth + 1 - level..=depth;
    let mut edges = vec![depth + 2, depth + 3];
    for i in rungs.clone().filter(|&i| i < depth) {
        edges.extend([2 + i, depth + 4 + (depth - 1 - i)]);
    }
    edges.extend(rungs.map(|i| 2 * depth + 2 + i));
    edges
}

/// The integrated counterterms of every level of the nested ladder forest,
/// each given the previous one, through `uv_limit`, `Integrated::run` and the
/// recursion boundary.
fn ladder_forest(graph: &Graph, depth: usize, split: bool) -> Result<Vec<IntegratedCts>> {
    let settings = UVgenerationSettings {
        generate_integrated: true,
        add_marker: false,
        lorentz_scheme: UvLorentzScheme::Ndr,
        ..Default::default()
    };
    let ctx = UVCtx::new(graph, &graph.model, &settings);
    let vakint_settings = BackendSettings {
        number_of_terms_in_epsilon_expansion: depth as i64 + 2,
        ..settings.vakint.true_settings()
    };
    let integrator = Integrated::new(utils::vakint()?, &vakint_settings);
    let integrator = if split {
        integrator
    } else {
        integrator.without_axial_line_split()
    };
    let mut given = OwnedForestNode {
        spinney: Spinney::empty(graph),
        topo_order: 0,
    };
    let mut completed = Full4dCts::from_factorized_local(&Local4dCts::root());
    let mut levels = Vec::with_capacity(depth);
    for level in 1..=depth {
        let current = forest_node(graph, &ladder_level(depth, level), level)?;
        let local = uv_limit(&completed, &ctx, &current, &given, &current, &given)?;
        let integrated = integrator.run(&local, &ctx, &current, &given, &current, &given)?;
        completed = Full4dCts::recursion_input(
            &local,
            &integrated,
            ApproximationType::MUV,
            false,
            current.lmb(),
        )?;
        levels.push(integrated);
        given = current;
    }
    Ok(levels)
}

/// Splitting the trailing `gamma5` of the single open NDR line off its
/// integration, as production does, reproduces the unsplit integration of the
/// complete vector and axial `Z` vertex in every Laurent order of the pole and
/// finite counterterms of every level of a `depth`-loop nested ladder.
fn assert_axial_line_split_matches_unsplit(depth: usize) -> Result<()> {
    let graph = nested_vertex_ladder(depth)?;
    let splits = AXIAL_SPLITS.with(Cell::get);
    let split = ladder_forest(&graph, depth, true)?;
    assert!(
        AXIAL_SPLITS.with(Cell::get) >= splits + depth,
        "depth {depth}: every level integrates its axial line split"
    );
    let unsplit = ladder_forest(&graph, depth, false)?;
    for (level, (split, unsplit)) in (1..).zip(split.iter().zip(&unsplit)) {
        for (part, split, unsplit) in [
            ("pole", split.physical_pole()?, unsplit.physical_pole()?),
            (
                "finite",
                split.physical_finite_counterterm()?,
                unsplit.physical_finite_counterterm()?,
            ),
        ] {
            assert!(
                split.expression().contains_symbol(AGS.gamma5),
                "depth {depth} level {level} {part}: gamma5 stays on the open line"
            );
            let difference = split.expression() - unsplit.expression();
            assert!(
                vanishes(&difference),
                "depth {depth} level {level} {part}: the split differs: {}",
                difference.expand()
            );
        }
    }
    Ok(())
}

/// [`assert_axial_line_split_matches_unsplit`] at one and two nested loops.
#[test]
fn ndr_axial_line_split_matches_the_unsplit_integration() -> Result<()> {
    test_initialise()?;
    for depth in 1..=2 {
        assert_axial_line_split_matches_unsplit(depth)?;
    }
    Ok(())
}

/// [`assert_axial_line_split_matches_unsplit`] at three nested loops.
#[test]
#[ignore = "expensive three-loop nested NDR vertex integration"]
fn ndr_axial_line_split_matches_the_unsplit_three_loop_integration() -> Result<()> {
    test_initialise()?;
    assert_axial_line_split_matches_unsplit(3)
}
