//! Integrated parent soft jet of the two-loop gluon self-energies with one
//! closed top loop.
//!
//! The IR operator of a degree-two gluon self-energy is `U + S - US`. Its soft
//! jet `S` keeps the top mass, so for each diagram `int S = A_i g^{mu nu}` is a
//! nonzero vacuum integral. The Slavnov-Taylor identity makes the complete
//! self-energy transverse at `q = 0`: the `C_A T_F` set (gluon loop with a top
//! bubble, top triangles, the `C_A` part of the crossed exchange and the
//! four-gluon snail with a top bubble) and the `C_F T_F` set (top self-energy
//! insertion and the `C_F` part of the crossed exchange) each sum to zero. The
//! forest's subtracted children add nothing: each of their soft jets is
//! scaleless or a mass and field insertion on a transverse bubble. The snail
//! does not depend on `q`, so `S` reproduces it and `U - US` vanishes: its
//! whole contribution is its integrated soft jet.

use super::*;
use crate::graph::Graph;
use crate::initialisation::test_initialise;
use crate::model::{Model, Particle};
use crate::numerator::AppliedFeynmanRule;
use crate::uv::approx::integrated::Integrated;
use crate::uv::approx::integrated::native_mass_tests::QcdMassReference;
use crate::uv::approx::integrated::ndr_tests::{laurent, vanishes};
use crate::uv::hedge_poset::OwnedForestNode;
use crate::uv::settings::RenormalizationPrescriptionSettings;
use crate::uv::{Spinney, UVgenerationSettings};
use color_eyre::eyre::ensure;
use feynkit_generator::{
    Bridges, Loops, Naming, NumeratorOptions, Orders, Process, Request, Run, TopologyRules,
};
use feynkit_graph::FeynmanDiagram;
use feynkit_graph::expressions::evaluate_overall_factor;
use idenso::color::ColorSimplifySettings;
use idenso::dirac::GammaSimplifySettings;
use idenso::tensor::AlgebraSettings;
use spenso::network::library::symbolic::ETS;
use spenso::structure::TensorStructure;
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::sync::Arc;

/// The member of the two-loop top-loop gluon self-energy gauge set.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum GaugeSetMember {
    /// The four-gluon snail whose gluon loop carries a top bubble.
    Snail,
    /// A gluon loop between two three-gluon vertices with a top bubble.
    GluonLoopWithTopBubble,
    /// A top triangle closed by a three-gluon vertex.
    TopTriangle,
    /// A gluon exchanged across the top loop.
    Crossed,
    /// A top bubble with a one-loop top self-energy insertion.
    TopSelfEnergyInsertion,
}

impl GaugeSetMember {
    fn classify(graph: &Graph, has_on_shell_child: bool) -> Self {
        let model = &graph.model;
        let pure_gauge_vertices = graph
            .iter_nodes()
            .map(|(_, hedges, _)| {
                hedges
                    .map(|hedge| {
                        model
                            .particle_by_id(graph[graph[&hedge]].particle.particle())
                            .is_ok_and(|particle| particle.pdg_code == 21)
                    })
                    .collect::<Vec<_>>()
            })
            .filter(|gluons| gluons.iter().all(|gluon| *gluon))
            .map(|gluons| gluons.len())
            .collect::<Vec<_>>();
        match pure_gauge_vertices.as_slice() {
            [4] => Self::Snail,
            [3, 3] => Self::GluonLoopWithTopBubble,
            [3] => Self::TopTriangle,
            [] if has_on_shell_child => Self::TopSelfEnergyInsertion,
            _ => Self::Crossed,
        }
    }
}

/// Every one-particle-irreducible `boson -> boson` diagram with `loops` loops
/// at the exact coupling orders, snails included.
fn two_point_diagrams(
    reference: &QcdMassReference,
    boson: &str,
    loops: usize,
    qcd: usize,
    qed: usize,
) -> Result<Vec<FeynmanDiagram>> {
    let request = Request::amplitude(Process::new([boson], [boson]), Loops::total(loops..=loops))
        .with_topology(
            TopologyRules::new()
                .with_bridges(Bridges::OnePIInLoops)
                .with_self_loops(true),
        )
        .with_orders(Orders::new().exact("QCD", qcd).exact("QED", qed));
    let run = Run::default().threads(1);
    let result = request
        .generate(Arc::new(reference.model().clone()), &run)?
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("G")),
            &run,
        )?;
    ensure!(result.report().completed);
    result
        .diagrams()
        .iter()
        .map(|diagram| {
            diagram.validate()?;
            Ok(diagram.clone())
        })
        .collect()
}

/// The internal particles of `diagram`.
fn internal_particles<'a>(model: &'a Model, diagram: &FeynmanDiagram) -> Result<Vec<&'a Particle>> {
    let mut particles = Vec::new();
    for (_, _, edge) in diagram.edges() {
        if edge.external.is_none() && !edge.is_dummy {
            particles.push(model.particle_by_id(edge.particle)?);
        }
    }
    Ok(particles)
}

/// Every one-particle-irreducible two-loop `g -> g` diagram with a top line,
/// snails included.
fn top_loop_gluon_self_energies(reference: &QcdMassReference) -> Result<Vec<FeynmanDiagram>> {
    let mut diagrams = Vec::new();
    for diagram in two_point_diagrams(reference, "g", 2, 4, 0)? {
        if internal_particles(reference.model(), &diagram)?
            .iter()
            .any(|particle| particle.pdg_code.abs() == 6)
        {
            diagrams.push(diagram);
        }
    }
    Ok(diagrams)
}

/// The single-component spinney spanning all `loops` loops of `graph`.
fn full_component(
    graph: &Graph,
    settings: &UVgenerationSettings,
    loops: usize,
) -> Result<OwnedForestNode> {
    let uncut = graph.full_filter().subtract(&graph.initial_state_cut.left);
    let classified =
        graph.classified_spinneys(&uncut, &graph.model, settings, &graph.loop_momentum_basis)?;
    Ok(OwnedForestNode {
        spinney: classified
            .iter()
            .find(|spinney| spinney.n_components() == 1 && graph.n_loops(spinney.filter()) == loops)
            .ok_or_else(|| eyre!("{}: no {loops}-loop component", graph.name))?
            .clone(),
        topo_order: loops,
    })
}

/// The `MUV`/`OS`/`IR` prescription of the N3LO runs, with integrated
/// counterterms.
fn integrated_settings() -> UVgenerationSettings {
    UVgenerationSettings {
        generate_integrated: true,
        add_marker: false,
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::MUV,
            massive_power_divergent: ApproximationType::OS,
            massless_power_divergent: ApproximationType::IR,
            ..Default::default()
        },
        ..Default::default()
    }
}

/// Close the two open gluon ports of a self-energy tensor with
/// `g_{mu nu} delta_{a b}`. At `q = 0` the integrated soft jet is
/// `A g^{mu nu} delta^{a b}`, so the trace loses nothing.
fn trace_open_ports(tensor: &SymbolicTensor<IndexedStructure>) -> Result<Atom> {
    let mut slots = tensor
        .structure()
        .canonical()
        .external_structure_iter()
        .collect::<Vec<_>>();
    ensure!(
        slots.len() == 4,
        "a gluon two-point tensor has two Lorentz and two color ports, got {}",
        slots.len()
    );
    let mut projector = Atom::one();
    while let Some(first) = slots.pop() {
        let partner = slots
            .iter()
            .position(|slot| slot.rep() == first.rep())
            .ok_or_else(|| eyre!("unpaired open port {}", first.to_atom()))?;
        let second = slots.remove(partner);
        projector *= function!(ETS.metric, first.to_atom(), second.to_atom());
    }
    let closed = tensor
        .clone()
        .multiply(AppliedFeynmanRule::new(projector)?.expr)?
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(GammaSimplifySettings::canonical()),
            color: Some(ColorSimplifySettings::default()),
            ..Default::default()
        })?
        .contract(ContractSettings::default())?;
    ensure!(closed.structure().canonical().is_scalar());
    Ok(closed.to_dots()?.expression().clone())
}

/// The traced integrated soft jet of one forest term through `epsilon^0`,
/// with the couplings expanded and the color Casimirs kept symbolic.
struct SoftJet {
    diagram: String,
    member: GaugeSetMember,
    /// `bare` or the subtracted child.
    forest: String,
    laurent: Vec<Atom>,
}

impl SoftJet {
    fn vanishes(&self) -> bool {
        self.laurent.iter().all(vanishes)
    }
}

impl Display for SoftJet {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(f, "{} ({:?}, {}):", self.diagram, self.member, self.forest)?;
        for (power, coefficient) in (-2..).zip(&self.laurent) {
            write!(f, " [epsilon^{power}] {coefficient}")?;
        }
        Ok(())
    }
}

fn sum_laurent<'a>(jets: impl IntoIterator<Item = &'a SoftJet>) -> Vec<Atom> {
    jets.into_iter()
        .fold(vec![Atom::Zero; 3], |sum, jet| {
            sum.iter()
                .zip(&jet.laurent)
                .map(|(sum, term)| sum + term)
                .collect()
        })
        .into_iter()
        .map(|sum| sum.expand())
        .collect()
}

/// Integrate the parent soft jet `S` of every completed sector of one forest
/// term with the production local and integrated operators.
///
/// The certified parent keeps `U + S - US` local and integrates `U - US`:
/// for every sector without an on-shell remainder, the local counterterm
/// minus the production integrand must be exactly the local soft jet, so the
/// integrated counterterm carries no `q^0` jet.
fn integrated_parent_soft_jet(
    graph: &Graph,
    ctx: &UVCtx<'_>,
    integrator: &Integrated<'_>,
    input: &Full4dCts,
    parent: &OwnedForestNode,
    given: &OwnedForestNode,
    factor: &Atom,
) -> Result<Vec<Atom>> {
    let parent_local = uv_limit(input, ctx, parent, given, parent, given)?;
    let cograph = grow_factor(ctx, parent, given)?;
    let sources = input
        .sectors()
        .filter(|sector| !sector.atom.is_zero())
        .collect::<Vec<_>>();
    ensure!(sources.len() == parent_local.active_sectors().len());
    let integrate = |sector: FourDSector| -> Result<SymbolicTensor<IndexedStructure>> {
        let integrated = integrator.run(
            &Local4dCts(FourDSectors::new(vec![sector], Vec::new())?),
            ctx,
            parent,
            given,
            parent,
            given,
        )?;
        Ok(integrated
            .physical_pole()?
            .try_sub(&integrated.physical_finite_counterterm()?)?)
    };
    let to_laurent = |traced: Atom| {
        let traced = graph
            .model
            .expand_couplings(&(traced * factor))
            .replace(GS.dim)
            .with(Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon));
        laurent(&traced, -2)
    };
    let mut traced = Atom::Zero;
    for (source, projected) in sources.into_iter().zip(parent_local.active_sectors()) {
        // The on-shell remainder W of a completed OS child has the certified
        // vanishing soft jet of the quark insertion; its fixed points are not
        // a vacuum integral. The remaining vacuum child X - W is.
        let atom = match &source.on_shell_remainder {
            Some(remainder) => {
                ensure!(graph.has_qcd_self_energy_insertion_ward_identity(
                    &graph.model,
                    parent.subgraph(),
                    given.subgraph()
                ));
                source.atom.try_sub(remainder)?
            }
            None => source.atom.clone(),
        };
        let grown = finalize(atom.multiply(cograph.clone())?)?;
        let single = Full4dCts(FourDSectors::new(vec![source.clone()], Vec::new())?);
        let lmb = compatible_lmb(ctx, parent, given, &single)?;
        let soft = tilde_t_raw(&grown, ctx, parent, given, &lmb)?;
        let mut soft_sector = projected.clone();
        soft_sector.atom = -finalize(soft)?;
        soft_sector.scheme_integrand = None;
        soft_sector.on_shell_remainder = None;
        ensure!(
            projected.scheme_integrand.is_some(),
            "{}: the certified parent must integrate U - US only",
            graph.name
        );
        if source.on_shell_remainder.is_none() {
            let erased = |tensor: &SymbolicTensor<IndexedStructure>| {
                GS.erase_uv_momentum_provenance(tensor.expression())
            };
            let dropped = (erased(&projected.atom)
                - erased(projected.integration_atom())
                - erased(&soft_sector.atom))
            .expand();
            ensure!(
                dropped.is_zero(),
                "{}: the integrand drops more than the local soft jet: {dropped}",
                graph.name
            );
        }
        let integral = integrate(soft_sector)?;
        traced += trace_open_ports(&integral)?;
    }
    to_laurent(traced)
}

/// The snail is independent of `q`: `S` reproduces it, so `U - US` vanishes
/// and its local IR counterterm cancels it exactly.
fn assert_snail_is_its_own_soft_jet(
    graph: &Graph,
    ctx: &UVCtx<'_>,
    parent: &OwnedForestNode,
    root: &OwnedForestNode,
) -> Result<()> {
    // Compare operator results after erasing the UV momentum provenance that
    // the rescalings attach to the momenta they visit.
    let difference = |left: &SymbolicTensor<IndexedStructure>,
                      right: &SymbolicTensor<IndexedStructure>| {
        (GS.erase_uv_momentum_provenance(left.expression())
            - GS.erase_uv_momentum_provenance(right.expression()))
        .expand()
    };
    let seed = Full4dCts::from_factorized_local(&Local4dCts::root());
    let grown = grow(&seed, ctx, parent, root)?;
    let lmb = compatible_lmb(ctx, parent, root, &seed)?;
    // S rescales only the external momenta of the component, and no line of
    // the snail carries one: S G_snail = G_snail.
    for edge in graph.paired_edges(parent.subgraph()) {
        ensure!(
            lmb.edge_signatures[edge]
                .external
                .iter()
                .all(|sign| sign.is_zero()),
            "snail edge {edge:?} carries an external momentum"
        );
    }
    let soft = tilde_t_raw(&grown, ctx, parent, root, &lmb)?;
    let ordinary = t_raw(&grown, ctx, parent, root, &lmb)?;
    let overlap = t_raw(&soft, ctx, parent, root, &lmb)?;
    ensure!(!ordinary.is_zero());
    let residual = difference(&ordinary, &overlap);
    ensure!(
        residual.is_zero(),
        "(U - US) G_snail must vanish identically: {residual}"
    );
    let local = uv_limit(&seed, ctx, parent, root, parent, root)?;
    let residual = difference(local.atom(), &-finalize(soft)?);
    ensure!(
        residual.is_zero(),
        "the local IR counterterm of the snail must be -S G_snail = -G_snail: {residual}"
    );
    Ok(())
}

#[test]
fn two_loop_top_gluon_self_energy_soft_jets_cancel_over_the_gauge_set() -> Result<()> {
    test_initialise()?;
    let reference = QcdMassReference::new()?;
    let settings = integrated_settings();
    let vakint_settings = settings.vakint.true_settings();
    let integrator = Integrated::new(crate::utils::vakint()?, &vakint_settings);
    let mut jets = Vec::new();
    for diagram in &top_loop_gluon_self_energies(&reference)? {
        let graph = Graph::from_feynkit(diagram, None, true)?;
        let model = &graph.model;
        let factor = evaluate_overall_factor(graph.overall_factor.as_view());
        let uncut = graph.full_filter().subtract(&graph.initial_state_cut.left);
        let classified =
            graph.classified_spinneys(&uncut, model, &settings, &graph.loop_momentum_basis)?;
        let root = || OwnedForestNode {
            spinney: Spinney::empty(&graph),
            topo_order: 0,
        };
        let parent = full_component(&graph, &settings, 2)?;
        ensure!(parent.dod() == 2 && parent.renormalization_scheme() == ApproximationType::IR);
        ensure!(
            graph.has_unbroken_gauge_boson_two_point_ward_identity(model, parent.subgraph()),
            "{}: the gauge-set member must carry the gauge-boson two-point certificate",
            graph.name
        );
        let children = classified
            .iter()
            .filter(|spinney| {
                spinney.n_components() == 1
                    && graph.n_loops(spinney.filter()) == 1
                    && parent.subgraph().includes(spinney.filter())
            })
            .map(|spinney| OwnedForestNode {
                spinney: spinney.clone(),
                topo_order: 1,
            })
            .collect::<Vec<_>>();
        let member = GaugeSetMember::classify(
            &graph,
            children
                .iter()
                .any(|child| child.renormalization_scheme() == ApproximationType::OS),
        );
        let ctx = UVCtx::new(&graph, model, &settings);
        if member == GaugeSetMember::Snail {
            assert_snail_is_its_own_soft_jet(&graph, &ctx, &parent, &root())?;
        }
        let seed = Full4dCts::from_factorized_local(&Local4dCts::root());
        jets.push(SoftJet {
            diagram: graph.name.clone(),
            member,
            forest: "bare".to_owned(),
            laurent: integrated_parent_soft_jet(
                &graph,
                &ctx,
                &integrator,
                &seed,
                &parent,
                &root(),
                &factor,
            )?,
        });
        for child in children {
            let child_local = uv_limit(&seed, &ctx, &child, &root(), &child, &root())?;
            let child_integrated =
                integrator.run(&child_local, &ctx, &child, &root(), &child, &root())?;
            let completed = Full4dCts::recursion_input(
                &child_local,
                &child_integrated,
                child.renormalization_scheme(),
                false,
                child.lmb(),
            )?;
            jets.push(SoftJet {
                diagram: graph.name.clone(),
                member,
                forest: format!(
                    "{:?} child {}",
                    child.renormalization_scheme(),
                    child.subgraph().string_label()
                ),
                laurent: integrated_parent_soft_jet(
                    &graph,
                    &ctx,
                    &integrator,
                    &completed,
                    &parent,
                    &child,
                    &factor,
                )?,
            });
        }
    }
    let mut members = jets
        .iter()
        .filter(|jet| jet.forest == "bare")
        .map(|jet| jet.member)
        .collect::<Vec<_>>();
    members.sort();
    assert_eq!(
        members,
        [
            GaugeSetMember::Snail,
            GaugeSetMember::GluonLoopWithTopBubble,
            GaugeSetMember::TopTriangle,
            GaugeSetMember::TopTriangle,
            GaugeSetMember::Crossed,
            GaugeSetMember::TopSelfEnergyInsertion,
            GaugeSetMember::TopSelfEnergyInsertion,
        ],
        "the complete C_A T_F and C_F T_F gauge sets, snail included"
    );
    for jet in &jets {
        let mass_scale_free = jet.laurent.iter().all(|coefficient| {
            !coefficient.contains_symbol(GS.m_uv_vacuum)
                && !coefficient.contains_symbol(GS.m_uv_expansion)
        });
        if jet.forest == "bare" {
            // Per diagram, int S = A_i g^{mu nu} with A_i != 0 at the top mass.
            assert!(!jet.vanishes(), "{jet}: the bare soft jet must not vanish");
            assert!(mass_scale_free, "{jet}: S keeps physical masses only");
        } else {
            // A subtracted child's soft jet is scaleless or a mass and field
            // insertion on a transverse bubble, for every m_uv.
            assert!(jet.vanishes(), "{jet}: a subtracted child adds a soft jet");
        }
    }
    // Slavnov-Taylor: the Casimirs stay symbolic, so the C_A T_F and C_F T_F
    // sets cancel separately, poles and finite parts alike. In particular the
    // snail is minus the integrated soft jets of its partners.
    for (power, total) in (-2..).zip(sum_laurent(&jets)) {
        assert!(
            vanishes(&total),
            "the gauge set leaves an integrated soft jet {total} at epsilon^{power}"
        );
    }
    Ok(())
}

/// Whether `particle` is a field of the unbroken `SU(3)_c x U(1)_em` gauge
/// theory: a massless gluon or photon, a gluon ghost or a fermion.
fn is_unbroken_gauge_field(model: &Model, particle: &Particle) -> bool {
    if particle.is_ghost() {
        particle.color == 8
    } else if particle.is_vector() {
        particle.is_massless(model) && matches!(particle.pdg_code, 21 | 22)
    } else {
        particle.is_spinor()
    }
}

/// The certificate admits exactly the two-point functions of massless gluons
/// and photons whose internal fields belong to the unbroken gauge theory:
/// the full two-loop QCD gluon self-energy with ghosts and light quarks, and
/// the QCD-corrected photon self-energy. Massive `Z` and Higgs two-point
/// functions are refused, and so is every gluon or photon self-energy with an
/// internal `Z`, `W`, Higgs, Goldstone or electroweak ghost.
#[test]
fn gauge_boson_two_point_certificate_admits_only_unbroken_gauge_theories() -> Result<()> {
    test_initialise()?;
    let reference = QcdMassReference::new()?;
    let settings = integrated_settings();
    let model = reference.model();
    for (boson, loops, qcd, qed, admitted) in [
        ("g", 2, 4, 0, Some(true)),
        ("a", 2, 2, 2, Some(true)),
        ("Z", 2, 2, 2, Some(false)),
        ("H", 2, 2, 2, Some(false)),
        ("g", 2, 2, 2, None),
        ("a", 1, 0, 2, None),
    ] {
        let mut outcomes = Vec::new();
        for diagram in two_point_diagrams(&reference, boson, loops, qcd, qed)? {
            let expected = internal_particles(model, &diagram)?
                .into_iter()
                .all(|particle| is_unbroken_gauge_field(model, particle))
                && admitted != Some(false);
            let graph = Graph::from_feynkit(&diagram, None, true)?;
            let component = full_component(&graph, &settings, loops)?;
            let certified = graph.has_unbroken_gauge_boson_two_point_ward_identity(
                &graph.model,
                component.subgraph(),
            );
            assert_eq!(
                certified, expected,
                "{boson} -> {boson} at {loops} loops (QCD {qcd}, QED {qed}), {}",
                graph.name
            );
            outcomes.push(certified);
        }
        match admitted {
            Some(admitted) => assert!(
                !outcomes.is_empty() && outcomes.iter().all(|certified| *certified == admitted),
                "{boson} -> {boson} at {loops} loops: {outcomes:?}"
            ),
            // Mixed sets: photon exchange is certified, electroweak exchange not.
            None => assert!(
                outcomes.contains(&true) && outcomes.contains(&false),
                "{boson} -> {boson} at {loops} loops mixes both: {outcomes:?}"
            ),
        }
    }
    Ok(())
}

/// Mutated tensors, non-unit propagator powers, per-edge fermion mass
/// overrides, mixed gluon/photon crowns and 1PR subgraphs with a bridge must
/// all be refused by `has_unbroken_gauge_boson_two_point_ward_identity`.
#[test]
fn gauge_boson_two_point_certificate_refuses_tampered_or_reducible_components() -> Result<()> {
    test_initialise()?;
    let reference = QcdMassReference::new()?;
    let settings = integrated_settings();
    let model = reference.model();

    // Baseline: a 1-loop top-quark gluon self-energy is certified.
    let diagrams = two_point_diagrams(&reference, "g", 1, 2, 0)?;
    let top_bubble = diagrams
        .into_iter()
        .find(|diagram| {
            internal_particles(model, diagram)
                .map(|particles| particles.iter().any(|p| p.pdg_code.abs() == 6))
                .unwrap_or(false)
        })
        .expect("one-loop top-quark gluon bubble");
    let baseline = Graph::from_feynkit(&top_bubble, None, true)?;
    let component = full_component(&baseline, &settings, 1)?.subgraph().clone();
    assert!(baseline.has_unbroken_gauge_boson_two_point_ward_identity(&baseline.model, &component));

    // 1. Mutated vertex tensor.
    let mut bad_vertex = baseline.clone();
    let first_node = bad_vertex
        .iter_nodes_of(&component)
        .map(|(node, _, _)| node)
        .next()
        .expect("internal vertex");
    let negated_vertex = -bad_vertex.underlying[first_node].num.value.expression();
    bad_vertex.underlying[first_node].num.value = bad_vertex.underlying[first_node]
        .num
        .value
        .with_checked_expression(negated_vertex)?;
    assert!(
        !bad_vertex.has_unbroken_gauge_boson_two_point_ward_identity(&bad_vertex.model, &component)
    );

    // 2. Mutated propagator tensor.
    let mut bad_prop = baseline.clone();
    let first_edge = bad_prop
        .iter_edges_of(&component)
        .map(|(_, edge_id, _)| edge_id)
        .next()
        .expect("internal edge");
    let negated_prop = -bad_prop.underlying[first_edge].num.value.expression();
    bad_prop.underlying[first_edge].num.value = bad_prop.underlying[first_edge]
        .num
        .value
        .with_checked_expression(negated_prop)?;
    assert!(
        !bad_prop.has_unbroken_gauge_boson_two_point_ward_identity(&bad_prop.model, &component)
    );

    // 3. Non-unit vakint_edge_power.
    let mut bad_power = baseline.clone();
    bad_power.underlying[first_edge]
        .extra_data
        .vakint_edge_power = Some(2);
    assert!(
        !bad_power.has_unbroken_gauge_boson_two_point_ward_identity(&bad_power.model, &component)
    );

    // 4. Per-edge fermion mass override disagreeing with the model mass.
    let mut bad_mass = baseline.clone();
    let particle_id = bad_mass.underlying[first_edge].particle.particle();
    bad_mass.underlying[first_edge].particle =
        crate::graph::edge::PossibleParticle::MassOverriddenParticle {
            particle: particle_id,
            mass: Atom::num(2) * bad_mass.underlying[first_edge].mass_atom(&bad_mass.model),
        };
    assert!(
        !bad_mass.has_unbroken_gauge_boson_two_point_ward_identity(&bad_mass.model, &component)
    );

    // 5. Mixed [gluon, photon] crown must be refused.
    let mut mixed_crown = baseline.clone();
    let photon_id = mixed_crown.model.particle_id("a")?;
    let first_crown_edge = mixed_crown
        .dummy_less_full_crown(&component)
        .included_iter()
        .map(|hedge| mixed_crown[&hedge])
        .next()
        .expect("crown edge");
    mixed_crown.underlying[first_crown_edge].particle =
        crate::graph::edge::PossibleParticle::Particle(photon_id);
    assert!(
        !mixed_crown
            .has_unbroken_gauge_boson_two_point_ward_identity(&mixed_crown.model, &component)
    );

    // 6. A 1PR subgraph containing a bridge (two 1-loop bubbles joined by a gluon
    // bridge) must be refused even though all fields and rules are pure QCD.
    let one_pr_req = Request::amplitude(Process::new(["g"], ["g"]), Loops::total(2..=2))
        .with_topology(TopologyRules::new().with_bridges(Bridges::Any))
        .with_orders(Orders::new().exact("QCD", 4).exact("QED", 0));
    let run = Run::default().threads(1);
    let one_pr_result = one_pr_req
        .generate(Arc::new(reference.model().clone()), &run)?
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("R")),
            &run,
        )?;
    let one_pr_diagram = one_pr_result
        .diagrams()
        .iter()
        .find(|diagram| {
            Graph::from_feynkit(diagram, None, true)
                .ok()
                .is_some_and(|graph| {
                    let external: SuBitGraph = graph.external_filter();
                    let internal = graph.full_filter().subtract(&external);
                    let loops = graph.n_loops(&internal);
                    loops == 2
                        && graph.iter_edges_of(&internal).any(|(_, edge_id, _)| {
                            graph.n_loops(&internal.subtract(&graph.get_edge_subgraph(edge_id)))
                                == loops
                        })
                })
        })
        .expect("1PR two-loop gluon self-energy with a gluon bridge");
    let one_pr_graph = Graph::from_feynkit(one_pr_diagram, None, true)?;
    let external: SuBitGraph = one_pr_graph.external_filter();
    let one_pr_internal = one_pr_graph.full_filter().subtract(&external);
    assert!(
        !one_pr_graph.has_unbroken_gauge_boson_two_point_ward_identity(
            &one_pr_graph.model,
            &one_pr_internal
        ),
        "1PR bridge component must be refused"
    );
    Ok(())
}
