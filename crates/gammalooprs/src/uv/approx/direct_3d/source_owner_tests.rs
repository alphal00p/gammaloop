//! Source owners stay distinct: original numerator occurrences under raised-pole
//! sampling, and the private contractions of disjoint on-shell components.

use super::*;
use crate::graph::FeynmanGraph;
use crate::graph::parse::NumeratorInterface;
use crate::initialisation::test_initialise;
use crate::settings::global::OrientationPattern;
use crate::uv::approx::local_4d::on_shell_forest_tests::{
    disjoint_quark_fixture, nested_quark_fixture, three_loop_quark_fixture_with, three_loop_whole,
};
use crate::uv::approx::local_4d::{Full4dCts, Local4dCts, uv_limit};
use crate::uv::approx::{OrientationProjection, Rooted};
use idenso::tensor::AlgebraSettings;
use spenso::structure::abstract_index::{AbstractIndex, DUMMY_INDEX_TAG};

#[test]
fn complete_os_parent_keeps_raised_quark_numerator_occurrences() -> Result<()> {
    test_initialise()?;
    let (mut graph, parent, child, root) = nested_quark_fixture(false)?;
    assert_eq!(
        graph.loop_momentum_basis.edge_signatures[EdgeIndex(2)],
        graph.loop_momentum_basis.edge_signatures[EdgeIndex(5)],
    );
    assert_eq!(
        graph[EdgeIndex(2)].mass_atom(&graph.model),
        graph[EdgeIndex(5)].mass_atom(&graph.model)
    );
    let prepared = DirectOnShellPreparation::new(
        &graph,
        &parent,
        &child,
        parent.lmb(),
        UVgenerationSettings::default().on_shell_velocity()?,
    )?;
    let owners = |atom: &Atom, tagged: bool| {
        let mut owners = BTreeSet::new();
        let _ = atom.replace_map(|view, _, _| {
            let AtomView::Fun(momentum) = view else {
                return;
            };
            if momentum.get_symbol() != GS.emr_mom || momentum.get_nargs() == 0 {
                return;
            }
            if tagged {
                if let Some((
                    owner,
                    crate::utils::symbols::UvMomentumProvenanceRole::PhysicalSourceFixed,
                    _,
                )) = GS.uv_momentum_provenance_data(momentum.get(0))
                {
                    owners.insert(owner);
                }
            } else if let Ok(owner) = usize::try_from(momentum.get(0)) {
                owners.insert(EdgeIndex(owner));
            }
        });
        owners
    };
    let expected = BTreeSet::from([EdgeIndex(2), EdgeIndex(5)]);
    for branch in &prepared.branches {
        assert!(owners(branch.expression(), true).is_superset(&expected));
        let original = prepared.original_source_numerator(branch)?;
        assert!(owners(original.expression(), false).is_superset(&expected));
        let erased = prepared.scope_masses(&GS.erase_uv_momentum_provenance(branch.expression()));
        assert!(
            !owners(&erased, false).contains(&EdgeIndex(5)),
            "the negative control must expose the collapsed raised occurrence"
        );
        assert_eq!(
            original
                .expression()
                .replace_multiple(graph.uv_wrapped_replacement(
                    parent.subgraph(),
                    parent.lmb(),
                    &[W_.x___],
                )),
            erased,
            "restoring source owners preserves the physical diagonal and projector order",
        );
    }

    let numerator = graph
        .numerator(&graph.full_filter(), root.subgraph())?
        .state
        .expr;
    let options = graph.denominator_only_cff_3d_expression_options();
    let surfaces = graph.get_esurface_canonization(&graph.loop_momentum_basis);
    let production = graph.generate_3d_expression_for_integrand(
        &[],
        &surfaces,
        &options,
        Some(numerator.expression()),
    )?;
    let pattern = OrientationPattern::default();
    let cut = CutSet::empty(graph.n_hedges());
    let orientation =
        OrientationProjection::exact_expression(&production, &options, &pattern, true);
    let source = Direct3dCts::root(&graph, Localizer::new(&cut, orientation))?.branches()?;
    let witness = GS.emr_mom(EdgeIndex(5), GS.cind(0)) - GS.emr_mom(EdgeIndex(2), GS.cind(0));
    let (body, parameters, rows) = source.prepare_numerator(
        orientation,
        &graph,
        &SymbolicTensor::infer_indexed(witness.clone())?,
        DirectResidueBranches::numerator_scope().0,
    )?;
    let mut distinct_contact = false;
    for ((key, _), (row_key, arguments)) in source.iter_keys().zip(rows) {
        assert_eq!(key, &row_key);
        let mapped = body.expression().replace_multiple(
            parameters
                .iter()
                .zip(arguments)
                .map(|(parameter, argument)| Replacement::new(parameter.to_pattern(), argument)),
        );
        let expected = key.map_numerator(orientation, &graph, &witness)?;
        assert!(
            (mapped - &expected).expand().is_zero(),
            "the shared numerator template must retain the complete source row"
        );
        let diagonal = expected
            .replace(GS.ose(EdgeIndex(5)))
            .with(GS.ose(EdgeIndex(2)));
        distinct_contact |= !diagonal.expand().is_zero();
    }
    assert!(
        distinct_contact,
        "the actual raised channel must sample e2/e5 independently even at equal physical energies"
    );
    Ok(())
}

/// The dummies of `tensor` that no producer scope owns, GammaLoop's and
/// Spenso's alike. A scoped index owns everything it wraps.
fn unowned_dummies(tensor: &SymbolicTensor<IndexedStructure>) -> BTreeSet<Atom> {
    let mut unowned = BTreeSet::new();
    NumeratorInterface::export(tensor).0.visitor(&mut |view| {
        let dummy = match view {
            AtomView::Fun(function) if function.get_symbol() == AbstractIndex::scope_symbol() => {
                return false;
            }
            AtomView::Fun(function) => function.get_symbol() == GS.dummyaind,
            AtomView::Var(variable) => variable.get_symbol().has_tag(DUMMY_INDEX_TAG),
            _ => false,
        };
        if dummy {
            unowned.insert(view.to_owned());
        }
        !dummy
    });
    unowned
}

/// Disjoint O factors multiply in both lanes: `disjoint_on_shell_source`
/// takes the product of their direct coefficients, and
/// `Local4dCts::from_full_product` composes their local-4D operations. Each
/// component's projector closes a spinor and, off rest, a Lorentz dummy.
#[test]
fn disjoint_os_components_own_their_private_contractions() -> Result<()> {
    test_initialise()?;
    let (graph, left, right, root) = disjoint_quark_fixture()?;
    let settings = UVgenerationSettings {
        generate_integrated: false,
        on_shell_subtraction_velocity: ["5/4", "1/4", "1/2", "1/2"].map(str::to_owned),
        ..Default::default()
    };
    let velocity = settings.on_shell_velocity()?;
    let components = [&left, &right];
    // Each branch is a sum that closes its own terms, so a product keeps
    // shared private names apart only until it is distributed. Its admitted
    // expansion rejects a name that two factors close.
    let distributed = |left: &SymbolicTensor<IndexedStructure>,
                       right: &SymbolicTensor<IndexedStructure>|
     -> Result<SymbolicTensor<IndexedStructure>> {
        let product = left.try_mul(right)?;
        let expanded = NumeratorInterface::export(&product).0.expand();
        Ok(NumeratorInterface::admit(expanded, None)?.try_into_indexed()?)
    };

    // Separate reductions can allocate the same private names. Give the
    // right component's unowned projector the left one's dummies: their
    // product is then ambiguous until each component owns its contractions.
    let [left_raw, right_raw] = components.map(|component| -> Result<_> {
        let numerator = graph
            .numerator(&component.reduced_subgraph(&root), root.subgraph())?
            .state
            .expr
            .simplify_algebra(&AlgebraSettings {
                color: Some(ColorSimplifySettings::default()),
                ..Default::default()
            })?;
        let [positive, _] = graph.on_shell_branches(
            &graph.model,
            &numerator,
            component.subgraph(),
            component.lmb(),
            &velocity,
        )?;
        Ok(positive)
    });
    let (left_raw, right_raw) = (left_raw?, right_raw?);
    let left_dummies = unowned_dummies(&left_raw);
    let right_dummies = unowned_dummies(&right_raw);
    assert_eq!(left_dummies.len(), 2);
    assert_eq!(right_dummies.len(), 2);
    let renaming = right_dummies
        .iter()
        .zip(&left_dummies)
        .map(|(right, left)| Replacement::new(right.to_pattern(), left.to_pattern()))
        .collect::<Vec<_>>();
    let shared = NumeratorInterface::export(&right_raw)
        .0
        .replace_multiple(&renaming);
    let right_raw = NumeratorInterface::admit(shared, None)?.try_into_indexed()?;
    assert!(distributed(&left_raw, &right_raw).is_err());
    let [left_owned, right_owned] =
        [(&left, &left_raw), (&right, &right_raw)].map(|(component, branch)| {
            PrivateIndexOwner::Numerator {
                reduced: &component.reduced_subgraph(&root),
                without: root.subgraph(),
            }
            .own(branch)
        });
    let owned = distributed(&left_owned?, &right_owned?)?;
    assert!(unowned_dummies(&owned).is_empty());
    assert_eq!(owned.rank(), left_raw.rank() + right_raw.rank());

    // The direct preparation claims every dummy of its O branches: already-distinct
    // projector dummies stay unscoped, while colliding private dummies scope apart.
    let [left_direct, right_direct] = components.map(|component| {
        DirectOnShellPreparation::new(&graph, component, &root, component.lmb(), velocity.clone())
    });
    let (left_direct, right_direct) = (left_direct?, right_direct?);
    for left_branch in &left_direct.branches {
        for right_branch in &right_direct.branches {
            let left_unowned = unowned_dummies(left_branch);
            let right_unowned = unowned_dummies(right_branch);
            assert!(!left_unowned.is_empty());
            assert_eq!(left_unowned.len(), right_unowned.len());
            assert!(left_unowned.is_disjoint(&right_unowned));
            let product = distributed(left_branch, right_branch)?;
            assert_eq!(
                unowned_dummies(&product),
                left_unowned
                    .union(&right_unowned)
                    .cloned()
                    .collect::<BTreeSet<_>>()
            );
            assert_eq!(product.rank(), left_raw.rank() + right_raw.rank());

            let collide_map = right_unowned
                .iter()
                .zip(&left_unowned)
                .map(|(from, to)| Replacement::new(from.to_pattern(), to.to_pattern()))
                .collect::<Vec<_>>();
            let right_colliding = PrivateIndexOwner::Numerator {
                reduced: &right.reduced_subgraph(&root),
                without: root.subgraph(),
            }
            .own(
                &NumeratorInterface::admit(
                    NumeratorInterface::export(right_branch)
                        .0
                        .replace_multiple(&collide_map),
                    None,
                )?
                .try_into_indexed()?,
            )?;
            let collided = distributed(left_branch, &right_colliding)?;
            assert!(unowned_dummies(&collided).is_empty());
            assert_eq!(collided.rank(), left_raw.rank() + right_raw.rank());
        }
    }
    // The local-4D operation keeps its incoming names in both branches; only
    // the projector's process-wide dummies stay unowned, and no two
    // insertions share them.
    let ctx = UVCtx::new(&graph, &graph.model, &settings);
    let seed = Full4dCts::from_factorized_local(&Local4dCts::root());
    let [left_local, right_local] =
        components.map(|component| uv_limit(&seed, &ctx, component, &root, component, &root));
    let (left_local, right_local) = (left_local?, right_local?);
    let projector_dummies = unowned_dummies(left_local.atom());
    assert!(!projector_dummies.is_empty());
    assert!(projector_dummies.is_disjoint(&unowned_dummies(right_local.atom())));
    Local4dCts::from_full_product([
        Full4dCts::from_factorized_local(&left_local),
        Full4dCts::from_factorized_local(&right_local),
    ])?;
    Ok(())
}

/// The result of `operation` on the integrand of `graph` after its energy integrations.
fn in_direct_3d(
    graph: &mut Graph,
    operation: impl FnOnce(
        &mut Direct3dApproximation<'_>,
        &Direct3dCts,
    ) -> Result<DirectResidueBranches>,
) -> Result<Integrands> {
    let settings = UVgenerationSettings {
        generate_integrated: false,
        add_marker: false,
        ..Default::default()
    };
    let numerator = graph
        .numerator(&graph.full_filter(), &graph.empty_subgraph())?
        .state
        .expr;
    let options = graph.denominator_only_cff_3d_expression_options();
    let surfaces = graph.get_esurface_canonization(&graph.loop_momentum_basis);
    let production = graph.generate_3d_expression_for_integrand(
        &[],
        &surfaces,
        &options,
        Some(numerator.expression()),
    )?;
    let pattern = OrientationPattern::default();
    let cut = CutSet::empty(graph.n_hedges());
    let orientation =
        OrientationProjection::exact_expression(&production, &options, &pattern, true);
    let localizer = Localizer::new(&cut, orientation);
    let source = Direct3dCts::root(graph, localizer)?;
    let mut direct = Direct3dApproximation::new(localizer, graph, &settings);
    operation(&mut direct, &source)?
        .materialize(false)?
        .resolved()
}

/// The numerator of a vertex without any line is a factor of the graph, not of an on-shell component.
#[test]
fn on_shell_components_leave_out_a_vertex_without_lines() -> Result<()> {
    test_initialise()?;
    let loose = symbolica::symbol!("loose");
    let (mut graph, parent, child, root) = three_loop_quark_fixture_with("e [num=\"loose\"];")?;
    let numerator = graph.numerator(&graph.full_filter(), root.subgraph())?;
    assert!(numerator.state.expr.expression().contains_symbol(loose));
    let velocity = UVgenerationSettings::default().on_shell_velocity()?;
    let prepared = DirectOnShellPreparation::new(&graph, &child, &root, child.lmb(), velocity)?;
    for branch in &prepared.branches {
        assert!(!branch.expression().contains_symbol(loose));
    }
    // A component of two loops inside the third one.
    let counterterm = in_direct_3d(&mut graph, |direct, source| {
        (direct.run_local(source, &parent, &root, &parent, &root)?).branches()
    })?;
    for (cut, counterterm) in counterterm.iter() {
        assert!(!counterterm.is_zero());
        assert!(!counterterm.contains_symbol(loose), "{cut:?}");
    }
    Ok(())
}

/// `atom` with its summed indices numbered in the order of their names.
fn with_numbered_dummies(atom: &Atom) -> Atom {
    let mut names = BTreeSet::new();
    atom.visitor(&mut |view| {
        let dummy = matches!(view, AtomView::Fun(f) if f.get_symbol() == GS.dummyaind);
        if dummy {
            names.insert(view.to_owned());
        }
        !dummy
    });
    let number = |(number, name): (usize, &Atom)| {
        Replacement::new(name.to_pattern(), function!(GS.dummyaind, number))
    };
    atom.replace_multiple(names.iter().enumerate().map(number))
}

/// Beside a dummy line, the two-loop component uses its own contour. The three-loop component with a
/// two-loop prefix must still be recognized as the full domain by `on_shell_source`.
#[test]
fn a_dummy_line_is_no_part_of_the_graph_outside_an_on_shell_component() -> Result<()> {
    test_initialise()?;
    let counterterm = |extra: &str, all_loops: bool| {
        let (mut graph, parent, _, root) = three_loop_quark_fixture_with(extra)?;
        let whole = three_loop_whole(&graph)?;
        in_direct_3d(&mut graph, |direct, source| {
            if all_loops {
                let source = source.branches()?;
                direct.on_shell_source(&whole, &parent, whole.lmb(), &source, whole.subgraph())
            } else {
                (direct.run_local(source, &parent, &root, &parent, &root)?).branches()
            }
        })
    };
    for all_loops in [false, true] {
        let without = counterterm("", all_loops)?;
        let with = counterterm("v_mu -> v_nu [id=10 particle=H is_dummy=true];", all_loops)?;
        assert!(without.iter().count() > 0);
        assert_eq!(without.iter().count(), with.iter().count());
        for ((cut, without), (other_cut, with)) in without.iter().zip(with.iter()) {
            assert!(!without.is_zero());
            assert_eq!(cut, other_cut);
            let equal = with_numbered_dummies(without) == with_numbered_dummies(with);
            assert!(equal, "all loops: {all_loops}");
        }
    }
    Ok(())
}
