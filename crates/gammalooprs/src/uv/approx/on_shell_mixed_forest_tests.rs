//! Mixed OS/MUV and OS/IR forests against independent component jets.
//!
//! The production local-4D operations are compared with the independent
//! bounded jets of the parent module, family by family, before the complete
//! forest is checked in its hard (and, for IR, soft) limits.
use super::*;

const BOTTOM_SELF_ENERGY: Component = Component {
    edges: &[3, 4],
    degree: 1,
    scheme: ApproximationType::OS,
    on_shell: Some((0, 7)),
};
const PHOTON_VERTEX: Component = Component {
    edges: &[6, 7, 8],
    degree: 0,
    scheme: ApproximationType::MUV,
    on_shell: None,
};
const EXCHANGE_SELF_ENERGY: Component = Component {
    edges: &[2, 3],
    degree: 1,
    scheme: ApproximationType::OS,
    on_shell: Some((0, 6)),
};
const IR_GLUON_SELF_ENERGY: Component = Component {
    edges: &[7, 8],
    degree: 2,
    scheme: ApproximationType::IR,
    on_shell: None,
};
const MUV_GLUON_BUBBLE: Component = Component {
    edges: &[3, 4],
    degree: 2,
    scheme: ApproximationType::MUV,
    on_shell: None,
};
const CROSSED_VERTEX: Component = Component {
    edges: &[2, 3, 5],
    degree: 0,
    scheme: ApproximationType::MUV,
    on_shell: None,
};
const VERTEX_SELF_ENERGY_CHILD: Component = Component {
    edges: &[4, 5],
    degree: 1,
    scheme: ApproximationType::OS,
    on_shell: Some((3, 9)),
};
const VERTEX_PARENT: Component = Component {
    edges: &[3, 4, 5, 6, 7, 8],
    degree: 0,
    scheme: ApproximationType::MUV,
    on_shell: None,
};

const GLUON_BUBBLE_SOURCE: &str = include_str!(
    "../../../../../tests/resources/graphs/local_os_bottom_self_energy_with_gluon_bubble.dot"
);

/// One disjoint pair, its live bridges and the carriers of both components.
struct DisjointPair {
    left: Component,
    right: Component,
    union: &'static [usize],
    full: &'static [usize],
    bridges: &'static [usize],
    carriers: [usize; 2],
}

impl ForestOracle {
    /// Certify both complete signed components, their product in both
    /// enumeration orders, the live bridges and every hard stratum.
    fn disjoint_pair_families(&self, pair: &DisjointPair) -> Result<()> {
        let left = pair.left.node(&self.graph)?;
        let right = pair.right.node(&self.graph)?;
        let root = self.root();
        let union = Component {
            edges: pair.union,
            degree: pair.left.degree + pair.right.degree,
            scheme: ApproximationType::MUV,
            on_shell: None,
        }
        .node(&self.graph)?;
        let full = Component {
            edges: pair.full,
            degree: 0,
            scheme: ApproximationType::MUV,
            on_shell: None,
        }
        .node(&self.graph)?;
        let settings = UVgenerationSettings {
            generate_integrated: false,
            ..Default::default()
        };
        let ctx = UVCtx::new(&self.graph, &self.graph.model, &settings);
        let seed = Full4dCts::root();
        let mut locals = Vec::new();
        for (label, node, spec) in [("left", &left, pair.left), ("right", &right, pair.right)] {
            let local = uv_limit(&seed, &ctx, node, &root, node, &root)?;
            let certified =
                self.assert_operator_branches(label, node, spec, &ctx, (&root, &seed))?;
            assert_rational_zero(
                &format!("{label} disjoint component is minus its certified branch sum"),
                &self.graph,
                node,
                &(NumeratorInterface::export(local.atom()).0 + certified),
                SpinReduction::SymbolicFirst,
            )?;
            let reference = -self.operation(&self.source(node, &root), node, spec)?;
            assert_rational_zero(
                &format!("{label} disjoint component matches its independent operation"),
                &self.graph,
                node,
                &(NumeratorInterface::export(local.atom()).0 - reference),
                SpinReduction::SymbolicFirst,
            )?;
            locals.push(local);
        }
        let [left_local, right_local] = [&locals[0], &locals[1]];
        let forward = Local4dCts::from_full_product([
            Full4dCts::from_factorized_local(left_local),
            Full4dCts::from_factorized_local(right_local),
        ])?;
        let reverse = Local4dCts::from_full_product([
            Full4dCts::from_factorized_local(right_local),
            Full4dCts::from_factorized_local(left_local),
        ])?;
        assert_eq!(
            forward.atom(),
            &left_local
                .atom()
                .clone()
                .multiply(right_local.atom().clone())?,
            "the disjoint forest is the product of both complete signed components",
        );
        assert_rational_zero(
            "both enumeration orders give one disjoint product",
            &self.graph,
            &full,
            &(NumeratorInterface::export(forward.atom()).0
                - NumeratorInterface::export(reverse.atom()).0),
            SpinReduction::SymbolicFirst,
        )?;
        assert_eq!(
            forward.active_sectors().len(),
            reverse.active_sectors().len()
        );
        let bridge = self.source(&full, &union);
        assert_rational_zero(
            "disjoint forest live bridge",
            &self.graph,
            &full,
            &(NumeratorInterface::export(&grow_factor(&ctx, &full, &union)?).0 - &bridge),
            SpinReduction::SymbolicFirst,
        )?;
        let bridge_terms = FourDTerm::from_view(bridge.as_view())?;
        assert_eq!(bridge_terms.len(), 1);
        let mut sources = bridge_terms[0]
            .denominators
            .iter()
            .map(|denominator| {
                assert!(!denominator.full_expr.contains_symbol(GS.os_mom));
                assert!(denominator.full_expr.contains_symbol(GS.emr_mom));
                denominator.source_edge.0
            })
            .collect::<Vec<_>>();
        sources.sort();
        assert_eq!(sources, pair.bridges, "the bridges keep their live momenta");

        let left_source = self.source(&left, &root);
        let right_source = self.source(&right, &root);
        let bare = &left_source * &bridge * &right_source;
        let complete = (left_source + NumeratorInterface::export(left_local.atom()).0)
            * &bridge
            * (&right_source + NumeratorInterface::export(right_local.atom()).0);
        let parameter = Atom::var(symbol!("os_forest_reference::hard"));
        let [left_carrier, right_carrier] = pair.carriers;
        let left_momentum = function!(GS.emr_mom, left_carrier);
        let right_momentum = function!(GS.emr_mom, right_carrier);
        for (label, momenta, loops, divergent) in [
            (
                "disjoint left hard",
                vec![(left_carrier, &left_momentum / &parameter)],
                1,
                true,
            ),
            (
                "disjoint right hard",
                vec![(right_carrier, &right_momentum / &parameter)],
                1,
                true,
            ),
            (
                "disjoint simultaneous hard",
                vec![
                    (left_carrier, &left_momentum / &parameter),
                    (right_carrier, &right_momentum / &parameter),
                ],
                2,
                true,
            ),
            (
                "disjoint correlated hard",
                vec![
                    (left_carrier, &left_momentum / &parameter),
                    (right_carrier, &left_momentum / &parameter + &right_momentum),
                ],
                1,
                false,
            ),
        ] {
            self.assert_hard_limit(
                label,
                (&complete, divergent.then_some(&bare)),
                &full,
                &momenta,
                loops,
            )?;
        }
        for (spec, node, local, source) in [
            (pair.left, &left, left_local, self.source(&left, &root)),
            (pair.right, &right, right_local, right_source),
        ] {
            if spec.scheme == ApproximationType::IR {
                assert_rational_zero(
                    "the disjoint IR partner has no constant or linear soft jet",
                    &self.graph,
                    node,
                    &self.jet(
                        &Self::physical_limit(
                            &(source + NumeratorInterface::export(local.atom()).0),
                        ),
                        node,
                        false,
                    )?,
                    SpinReduction::SymbolicFirst,
                )?;
            }
        }
        // Only the OS factor owns a fixed point; its owner is the incoming
        // boundary edge, never the live bridge or a sibling edge.
        let mut point_owners = BTreeSet::new();
        let _ = forward.atom().expression().replace_map(|view, _, _| {
            if let AtomView::Fun(point) = view
                && point.get_symbol() == GS.os_mom
                && let Ok(edge) = usize::try_from(point.get(0))
            {
                point_owners.insert(edge);
            }
        });
        let expected = [pair.left, pair.right]
            .into_iter()
            .filter_map(|spec| spec.on_shell.map(|(incoming, _)| incoming))
            .collect::<BTreeSet<_>>();
        assert_eq!(point_owners, expected);
        Ok(())
    }
}

#[test]
fn disjoint_os_self_energy_and_muv_vertex_keep_the_live_bridge() -> Result<()> {
    test_initialise()?;
    ForestOracle::new(include_str!(
        "../../../../../tests/resources/graphs/local_disjoint_os_bottom_se_muv_vertex.dot"
    ))?
    .disjoint_pair_families(&DisjointPair {
        left: BOTTOM_SELF_ENERGY,
        right: PHOTON_VERTEX,
        union: &[3, 4, 6, 7, 8],
        full: &[3, 4, 5, 6, 7, 8],
        bridges: &[5],
        carriers: [3, 8],
    })
}

#[test]
fn disjoint_os_self_energy_and_ir_gluon_self_energy_keep_the_live_bridges() -> Result<()> {
    test_initialise()?;
    ForestOracle::new(include_str!(
        "../../../../../tests/resources/graphs/local_disjoint_os_bottom_se_ir_gluon_se_exchange.dot"
    ))?
    .disjoint_pair_families(&DisjointPair {
        left: EXCHANGE_SELF_ENERGY,
        right: IR_GLUON_SELF_ENERGY,
        union: &[2, 3, 7, 8],
        full: &[2, 3, 4, 5, 6, 7, 8, 9],
        bridges: &[4, 5, 6, 9],
        carriers: [2, 7],
    })
}

#[test]
fn muv_light_quark_bubble_in_os_bottom_forest_matches_independent_component_jets() -> Result<()> {
    test_initialise()?;
    ForestOracle::new(GLUON_BUBBLE_SOURCE)?
        .nested_families(MUV_GLUON_BUBBLE, QUARK_PARENT, [2, 3], &[])
        .map(|_| ())
}

#[test]
fn muv_heavy_bottom_bubble_in_os_bottom_forest_matches_independent_component_jets() -> Result<()> {
    test_initialise()?;
    ForestOracle::new(&GLUON_BUBBLE_SOURCE.replace("particle=d", "particle=b"))?
        .nested_families(MUV_GLUON_BUBBLE, QUARK_PARENT, [2, 3], &[])
        .map(|_| ())
}

#[test]
fn muv_vertex_in_crossed_os_bottom_forest_matches_independent_component_jets() -> Result<()> {
    test_initialise()?;
    // The sibling vertex {e3,e4,e6} owns the parent-loop-only divergence.
    ForestOracle::new(include_str!(
        "../../../../../tests/resources/graphs/local_os_bottom_crossed_self_energy.dot"
    ))?
    .nested_families(CROSSED_VERTEX, QUARK_PARENT, [6, 5], &["hard parent loop"])
    .map(|_| ())
}

#[test]
fn os_self_energy_in_logarithmic_muv_vertex_forest_matches_independent_component_jets() -> Result<()>
{
    test_initialise()?;
    ForestOracle::new(include_str!(
        "../../../../../tests/resources/graphs/local_muv_vertex_with_os_bottom_self_energy.dot"
    ))?
    .nested_families(VERTEX_SELF_ENERGY_CHILD, VERTEX_PARENT, [8, 4], &[])
    .map(|_| ())
}

#[test]
fn local_limit_rejects_uncertified_muv_and_pole_part_over_completed_os() -> Result<()> {
    test_initialise()?;
    let settings = UVgenerationSettings {
        generate_integrated: false,
        ..Default::default()
    };
    // A photon in the child removes the QCD insertion Ward certificate that
    // admits the degree-two MUV gluon parent.
    let photon_exchange = include_str!(
        "../../../../../tests/resources/graphs/paper_appendix_b1_nested_gluon_self_energy.dot"
    )
    .replace("id=4 particle=g", "id=4 particle=a");
    for (source, child_spec, parent_spec) in [
        (
            photon_exchange.as_str(),
            QUARK_CHILD,
            Component {
                scheme: ApproximationType::MUV,
                ..GLUON_PARENT
            },
        ),
        (
            include_str!(
                "../../../../../tests/resources/graphs/local_muv_vertex_with_os_bottom_self_energy.dot"
            ),
            VERTEX_SELF_ENERGY_CHILD,
            Component {
                scheme: ApproximationType::PolePart,
                ..VERTEX_PARENT
            },
        ),
    ] {
        let oracle = ForestOracle::new(source)?;
        let ctx = UVCtx::new(&oracle.graph, &oracle.graph.model, &settings);
        let root = oracle.root();
        let child = child_spec.node(&oracle.graph)?;
        let parent = parent_spec.node(&oracle.graph)?;
        let child_local = uv_limit(&Full4dCts::root(), &ctx, &child, &root, &child, &root)?;
        let error = uv_limit(
            &Full4dCts::from_factorized_local(&child_local),
            &ctx,
            &parent,
            &child,
            &parent,
            &child,
        )
        .expect_err("the completed OS child has no qualified parent policy")
        .to_string();
        assert!(
            error.contains(&format!(
                "cannot apply {} to a completed OS refinement",
                parent_spec.scheme
            )),
            "{error}"
        );
    }
    Ok(())
}

const BOTTOM_GLUON_BUBBLE_OVER_OS_SOURCE: &str = include_str!(
    "../../../../../tests/resources/graphs/local_muv_gluon_self_energy_with_os_bottom_self_energy.dot"
);
const MUV_GLUON_PARENT: Component = Component {
    scheme: ApproximationType::MUV,
    ..GLUON_PARENT
};

#[test]
fn degree_two_muv_gluon_parent_over_os_bottom_matches_independent_component_jets() -> Result<()> {
    test_initialise()?;
    // Every owned hard stratum vanishes, and U alone leaves the hard parent
    // loop divergent. The overlapping bottom box {e2,e3,e5,e6} owns the
    // correlated stratum, in which the child gluon stays soft.
    ForestOracle::new(BOTTOM_GLUON_BUBBLE_OVER_OS_SOURCE)?
        .nested_families(
            QUARK_CHILD,
            MUV_GLUON_PARENT,
            [2, 3],
            &["correlated hard k=p+r"],
        )
        .map(|_| ())
}

#[test]
fn ir_and_muv_gluon_parents_over_os_differ_by_a_soft_vacuum_rearrangement() -> Result<()> {
    test_initialise()?;
    let oracle = ForestOracle::new(BOTTOM_GLUON_BUBBLE_OVER_OS_SOURCE)?;
    let settings = UVgenerationSettings {
        generate_integrated: false,
        ..Default::default()
    };
    let ctx = UVCtx::new(&oracle.graph, &oracle.graph.model, &settings);
    let root = oracle.root();
    let seed = Full4dCts::root();
    let child = QUARK_CHILD.node(&oracle.graph)?;
    let completed =
        Full4dCts::from_factorized_local(&uv_limit(&seed, &ctx, &child, &root, &child, &root)?);
    // Production parent families of the Ward-certified IR partner minus
    // those of the degree-two MUV parent.
    let mut difference = Atom::Zero;
    for (spec, sign) in [(GLUON_PARENT, 1), (MUV_GLUON_PARENT, -1)] {
        let parent = spec.node(&oracle.graph)?;
        let bare = uv_limit(&seed, &ctx, &parent, &root, &parent, &root)?;
        let nested = uv_limit(&completed, &ctx, &parent, &child, &parent, &child)?;
        difference += Atom::num(sign)
            * (NumeratorInterface::export(bare.atom()).0
                + NumeratorInterface::export(nested.atom()).0);
    }
    // The schemes differ only by S - US on the bare parent and on the signed
    // vacuum child X - W = -U_1; the OS remainder W carries the same soft
    // rearrangement in both.
    let parent = MUV_GLUON_PARENT.node(&oracle.graph)?;
    let bare_child = oracle.source(&child, &root);
    let cograph = oracle.source(&parent, &child);
    let boundary = QUARK_CHILD
        .on_shell
        .expect("the OS child has a known boundary");
    let child_reference = -oracle.operation(&bare_child, &child, QUARK_CHILD)?;
    let on_shell = oracle.on_shell(&bare_child, &child, boundary);
    let remainder = -(&on_shell - oracle.jet(&on_shell, &child, true)?);
    let scheme_change = oracle.source(&parent, &root) + (child_reference - remainder) * &cograph;
    let soft = oracle.jet(&scheme_change, &parent, false)?;
    let expected = -(&soft - oracle.jet(&soft, &parent, true)?);
    assert_rational_zero(
        "IR minus MUV over OS is S - US of the bare parent and the vacuum child",
        &oracle.graph,
        &parent,
        &(difference - expected),
        SpinReduction::SymbolicFirst,
    )
}

const CURRENT_TRIANGLE_OVER_OS_SOURCE: &str = include_str!(
    "../../../../../tests/resources/graphs/local_muv_z_triangle_with_os_top_self_energy.dot"
);
const TOP_SELF_ENERGY_IN_TRIANGLE: Component = Component {
    edges: &[4, 8],
    degree: 1,
    scheme: ApproximationType::OS,
    on_shell: Some((3, 7)),
};
const MUV_CURRENT_TRIANGLE: Component = Component {
    edges: &[3, 4, 5, 6, 7, 8],
    degree: 1,
    scheme: ApproximationType::MUV,
    on_shell: None,
};

/// The parity-certified degree-one MUV triangle over the OS top self-energy
/// with a `current` boson and two gluons. U[XY] + S_0[WY] - U S_0[WY] removes
/// the hard child, hard parent, simultaneous and correlated hard strata, each
/// against the independent component jets.
///
/// For an axial current the hard-child-loop stratum is not certified: this
/// oracle finds the same nonzero logarithmic hard-child coefficient,
/// proportional to `c_A m_t^2`, when the child is MUV, a history admitted
/// before the parity certificate. It is not introduced by the OS child.
fn assert_current_triangle_over_os_matches_independent_component_jets(
    current: &str,
    axial: bool,
) -> Result<()> {
    let excluded_strata: &[&str] = if axial { &["hard child loop"] } else { &[] };
    ForestOracle::new(
        &CURRENT_TRIANGLE_OVER_OS_SOURCE
            .replace("id=0 particle=Z", &format!("id=0 particle={current}")),
    )?
    .nested_families_with_surface_terms(
        TOP_SELF_ENERGY_IN_TRIANGLE,
        MUV_CURRENT_TRIANGLE,
        [3, 4],
        excluded_strata,
        axial,
    )
    .map(|_| ())
}

#[test]
fn degree_one_muv_z_triangle_over_os_top_matches_independent_component_jets() -> Result<()> {
    test_initialise()?;
    assert_current_triangle_over_os_matches_independent_component_jets("Z", true)
}

#[test]
fn degree_one_muv_photon_triangle_over_os_top_matches_independent_component_jets() -> Result<()> {
    test_initialise()?;
    assert_current_triangle_over_os_matches_independent_component_jets("a", false)
}
