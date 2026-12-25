# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "symbolica==3.0.1",
#     "marimo==0.25.1",
# ]
# ///

"""Interactive showcase of symbolica.community.graph (Linnet)."""

# ruff: noqa: B018, PLR1711 -- marimo uses final expressions and explicit cell returns.

import marimo

__generated_with = "0.25.1"
app = marimo.App(
    width="medium",
    app_title="Linnet live showcase",
)

with app.setup(hide_code=True):
    import copy

    import marimo as mo
    from symbolica import S
    from symbolica.community import graph as g


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    # Linnet: half-edge graphs, algorithms, symmetries, and generation

    `symbolica.community.graph` exposes Linnet's half-edge graph engine directly
    inside Python and Symbolica. An internal edge pairs two half-edges, while an
    external leg is a single dangling half-edge—so cutting, extracting,
    contracting, and sewing subgraphs preserve every vertex degree and boundary
    port automatically.

    This live notebook walks through four pillars of the Python surface:

    1. **Half-edge sewing and subgraph surgery** (`join`, `Subgraph`, `concretize`, `contract`)
    2. **Structural algorithms in pictures** (`all_cuts`, `all_bonds`, `all_spanning_forests`, `cycle_basis`, `bridges`, `tadpoles`)
    3. **Canonization, vertex orbits, and Symbolica payloads** (`canonize`, `is_isomorphic`, `automorphism_generators`)
    4. **Combinatorial diagram generation** (`Theory`, `Legs`, `Structure`, `Plan`)
    """)
    return


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    ## 1. Half-edge graphs, sewing (`join`), and subgraph surgery

    Start from two open three-vertex pieces, each carrying one external leg and
    two unpaired **seam half-edges** (`"top"` and `"bottom"`). `left.join(right, ...)`
    matches dangling half-edges across the boundary and promotes them into internal
    edges—no temporary dummy vertices required.
    """)
    return


@app.cell
def _():
    def _triangle_piece(prefix: str, *, seam_flow: g.Flow) -> g.Graph:
        outer = g.node(f"{prefix}_ext", label=f"{prefix}0")
        upper = g.node(f"{prefix}_top", label=f"{prefix}1")
        lower = g.node(f"{prefix}_bot", label=f"{prefix}2")

        def _seam(target: g.NodeSpec, slot: str) -> g.EdgeSpec:
            port = (
                g.source(target, data=("seam", slot))
                if seam_flow == g.Flow.Source
                else g.sink(target, data=("seam", slot))
            )
            return g.edge(port, f"{prefix}_{slot}", data=("seam", slot))

        ext_port = (
            g.sink(outer, data="ext")
            if seam_flow == g.Flow.Source
            else g.source(outer, data="ext")
        )
        return g.build(
            outer,
            upper,
            lower,
            g.edge(ext_port, f"{prefix}_leg", data="external"),
            g.edge(
                g.source(outer), f"{prefix}_up", g.sink(upper), data=f"{prefix}_loop"
            ),
            g.edge(
                g.source(outer), f"{prefix}_dn", g.sink(lower), data=f"{prefix}_loop"
            ),
            g.edge(
                g.source(upper), f"{prefix}_rung", g.sink(lower), data=f"{prefix}_loop"
            ),
            _seam(upper, "top"),
            _seam(lower, "bottom"),
            name=f"{prefix}_piece",
        )

    left_piece = _triangle_piece("L", seam_flow=g.Flow.Source)
    right_piece = _triangle_piece("R", seam_flow=g.Flow.Sink)

    def _same_seam(left_port: g.HalfEdge, right_port: g.HalfEdge) -> bool:
        return (
            isinstance(left_port.data, tuple)
            and left_port.data[0] == "seam"
            and left_port.data == right_port.data
        )

    def _merge_seam(
        left_port: g.HalfEdge, _right_port: g.HalfEdge
    ) -> tuple[g.Flow, g.Orientation, str | None, g.EdgeValue]:
        slot = left_port.data[1]
        return (
            g.Flow.Source,
            g.Orientation.Default,
            f"seam_{slot}",
            g.EdgeValue(data="seam"),
        )

    sewn = left_piece.join(right_piece, matching=_same_seam, merge=_merge_seam)
    assert sewn.n_nodes == 6 and sewn.n_edges == 10
    assert sewn.external_half_edges().n_half_edges == 2

    left_piece.render_config = g.RenderSettings(title="Left piece")
    right_piece.render_config = g.RenderSettings(title="Right piece")
    sewn.render_config = g.RenderSettings(
        title=f"Sewn {sewn.cyclomatic_number()}-loop graph"
    )
    left_piece, right_piece, sewn
    return (sewn,)


@app.cell(hide_code=True)
def _():
    region_choice = mo.ui.dropdown(
        options={
            "Left triangle (L)": ("L_ext", "L_top", "L_bot"),
            "Right triangle (R)": ("R_ext", "R_top", "R_bot"),
            "Central square (seam rung)": ("L_top", "L_bot", "R_top", "R_bot"),
            "Top rail": ("L_top", "R_top"),
        },
        value="Left triangle (L)",
        label="Selected subgraph",
    )
    region_choice
    return (region_choice,)


@app.cell
def _(region_choice, sewn):
    selection = sewn.subgraph(nodes=region_choice.value)
    cut_edges = sewn.internal_boundary(selection)
    all_boundary = sewn.boundary(selection)

    # concretize() turns the selection into a standalone graph whose cut internal
    # edges automatically become dangling external legs.
    detached = sewn.concretize(selection)
    detached.render_config = g.RenderSettings(title="Concretized subgraph")

    # contract() collapses a selection belonging to that graph into one vertex.
    contracted = copy.copy(sewn)
    contracted.contract(
        contracted.subgraph(nodes=region_choice.value),
        g.NodeValue(data="blob"),
        name="blob",
    )
    contracted.render_config = g.RenderSettings(title="After contract(selection)")

    _selected_nodes = {n.index for n in sewn.nodes_of(selection)}
    _cut_half_edges = set(cut_edges.half_edge_indices())

    def _selection_node(node: g.Node) -> g.NodeDrawing:
        if node.index in _selected_nodes:
            return g.NodeDrawing(
                style={
                    "fill": g.Color("#fcd34d"),
                    "stroke": g.Stroke(
                        paint=g.Color("#b45309"), thickness=g.Length.pt(1.2)
                    ),
                }
            )
        return g.NodeDrawing(
            style={
                "fill": g.Color("#e2e8f0"),
                "stroke": g.Stroke(
                    paint=g.Color("#94a3b8"),
                    thickness=g.Length.pt(0.7),
                    dash=g.Dash(g.DashPattern.Dotted),
                ),
            }
        )

    def _selection_edge(edge: g.Edge) -> g.EdgeDrawing:
        _ports = [p for p in (edge.source, edge.sink) if p is not None]
        if any(p.index in _cut_half_edges for p in _ports):
            return g.EdgeDrawing(
                label=g.TextLabel(edge.name or "", fill=g.Color("#dc2626")),
                style={
                    "stroke": g.Stroke(
                        paint=g.Color("#dc2626"),
                        thickness=g.Length.pt(1.4),
                        dash=g.Dash(g.DashPattern.Dashed),
                    )
                },
            )
        if _ports and all(selection.includes(p.index) for p in _ports):
            return g.EdgeDrawing(
                style={
                    "stroke": g.Stroke(
                        paint=g.Color("#b45309"), thickness=g.Length.pt(1.3)
                    )
                }
            )
        return g.EdgeDrawing(
            style={
                "stroke": g.Stroke(
                    paint=g.Color("#94a3b8"),
                    thickness=g.Length.pt(0.7),
                    dash=g.Dash(g.DashPattern.Dotted),
                )
            }
        )

    selection_view = sewn.render(
        config=g.RenderSettings(
            title="Selection in owner graph (red dashed = cut boundary)",
            selectors=g.DrawingSelectors(node=_selection_node, edge=_selection_edge),
        )
    )

    selection_view, detached, contracted
    return all_boundary, cut_edges, selection


@app.cell(hide_code=True)
def _(all_boundary, cut_edges, selection, sewn):
    mo.md(f"""
    The selection covers **{len(sewn.nodes_of(selection))} nodes** and
    **{selection.n_half_edges} half-edges**, with
    **{cut_edges.n_half_edges} cut internal half-edges**
    (**{all_boundary.n_half_edges} boundary ports** including external legs).
    `concretize()` turns every dashed red cut edge into a dangling leg, and
    `contract()` collapses the highlighted region into a single `blob` node.
    """)
    return


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    ## 2. Structural algorithms in pictures

    Every topological query in Linnet returns `Subgraph` values (or structured
    records wrapping them), so any cut, bond, spanning tree, fundamental cycle,
    bridge, or tadpole displays directly in a notebook, highlighted on its graph.

    Pick an algorithm on the 6-vertex test graph below—which includes two
    parallel loops, a 1PR **bridge**, and a **tadpole** bubble—and step through
    its enumerated results.
    """)
    return


@app.cell
def _():
    n0 = g.node("n0", label="0")
    n1 = g.node("n1", label="1")
    n2 = g.node("n2", label="2")
    n3 = g.node("n3", label="3")
    n4 = g.node("n4", label="4")
    n5 = g.node("n5", label="5")

    algo_graph = g.build(
        n0,
        n1,
        n2,
        n3,
        n4,
        n5,
        # Two-loop diamond core (n0-n1-n2-n3)
        g.edge(g.source(n0), "e_01", g.sink(n1), orientation=g.Orientation.Undirected),
        g.edge(g.source(n0), "e_02", g.sink(n2), orientation=g.Orientation.Undirected),
        g.edge(g.source(n1), "e_12", g.sink(n2), orientation=g.Orientation.Undirected),
        g.edge(g.source(n1), "e_13", g.sink(n3), orientation=g.Orientation.Undirected),
        g.edge(g.source(n2), "e_23", g.sink(n3), orientation=g.Orientation.Undirected),
        # Bridge from n1 to a two-edge tadpole bubble (n4-n5)
        g.edge(
            g.source(n1), "bridge", g.sink(n4), orientation=g.Orientation.Undirected
        ),
        g.edge(g.source(n4), "tad_a", g.sink(n5), orientation=g.Orientation.Undirected),
        g.edge(g.source(n4), "tad_b", g.sink(n5), orientation=g.Orientation.Undirected),
        name="structural_demo",
    )

    cuts = algo_graph.all_cuts(["n0"], ["n5"])
    bonds = algo_graph.all_bonds(min_size=1, max_size=3)
    forests = algo_graph.all_spanning_forests()
    cycles, _basis_tree = algo_graph.cycle_basis()
    bridges_sg = algo_graph.bridges()
    tadpole_list = algo_graph.tadpoles(["n0", "n3"])

    assert len(cuts) == 5
    assert len(forests) == 16
    assert len(cycles) == algo_graph.cyclomatic_number() == 3
    assert len(algo_graph.edges_of(bridges_sg)) == 1
    assert len(tadpole_list) == 1

    algo_graph
    return algo_graph, bonds, bridges_sg, cuts, cycles, forests, tadpole_list


@app.cell(hide_code=True)
def _(algo_graph, bonds, bridges_sg, cuts, cycles, forests, tadpole_list):
    mo.md(f"""
    The graph has **{algo_graph.n_nodes} nodes** and **{algo_graph.n_edges}
    edges** (cyclomatic number **{algo_graph.cyclomatic_number()}**), with
    **{len(cuts)}** s–t cuts, **{len(bonds)}** minimal bonds (size ≤ 3),
    **{len(forests)}** spanning trees, **{len(cycles)}** fundamental cycles,
    **{len(algo_graph.edges_of(bridges_sg))}** bridge and
    **{len(tadpole_list)}** tadpole component.
    """)
    return


@app.cell(hide_code=True)
def _():
    algo_mode = mo.ui.dropdown(
        options=[
            "s-t cuts (all_cuts)",
            "Minimal bonds (all_bonds)",
            "Spanning forests (all_spanning_forests)",
            "Cycle basis (cycle_basis)",
            "Bridges (bridges)",
            "Tadpoles (tadpoles)",
        ],
        value="s-t cuts (all_cuts)",
        label="Algorithm",
    )
    algo_captions = {
        "s-t cuts (all_cuts)": (
            "Source side (`n0`) and target side (`n5`) are separated by the "
            "highlighted cutset."
        ),
        "Minimal bonds (all_bonds)": (
            "An inclusion-minimal edge cutset disconnecting the graph."
        ),
        "Spanning forests (all_spanning_forests)": (
            "Highlighted edges form a maximal acyclic subgraph covering all vertices."
        ),
        "Cycle basis (cycle_basis)": (
            "Each basis cycle closes one chord against the spanning forest "
            "returned by `cycle_basis()`."
        ),
        "Bridges (bridges)": (
            "Removing any highlighted bridge increases the number of connected "
            "components."
        ),
        "Tadpoles (tadpoles)": (
            "Component disconnected from the external terminals `n0` and `n3` "
            "once its bridge is cut."
        ),
    }
    algo_mode
    return algo_captions, algo_mode


@app.cell(hide_code=True)
def _(algo_mode, bonds, cuts, cycles, forests, tadpole_list):
    _counts = {
        "s-t cuts (all_cuts)": len(cuts),
        "Minimal bonds (all_bonds)": len(bonds),
        "Spanning forests (all_spanning_forests)": len(forests),
        "Cycle basis (cycle_basis)": len(cycles),
        "Bridges (bridges)": 1,
        "Tadpoles (tadpoles)": len(tadpole_list),
    }
    _total = max(1, _counts[algo_mode.value])
    algo_index = mo.ui.slider(
        0,
        _total - 1,
        value=0,
        show_value=True,
        label=f"Result index (0..{_total - 1})",
    )
    algo_index if _total > 1 else mo.md("Single result for this query.")
    return (algo_index,)


@app.cell(hide_code=True)
def _(algo_captions, algo_mode):
    mo.md(algo_captions[algo_mode.value])
    return


@app.cell
def _(
    algo_index,
    algo_mode,
    bonds,
    bridges_sg,
    cuts,
    cycles,
    forests,
    tadpole_list,
):
    _results = {
        "s-t cuts (all_cuts)": cuts,
        "Minimal bonds (all_bonds)": bonds,
        "Spanning forests (all_spanning_forests)": forests,
        "Cycle basis (cycle_basis)": cycles,
        "Bridges (bridges)": [bridges_sg],
        "Tadpoles (tadpoles)": tadpole_list,
    }
    _results[algo_mode.value][algo_index.value]
    return


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    ## 3. Canonization, vertex orbits, and Symbolica payloads

    `Graph.canonize()` computes a canonical relabeling, the exact order of the
    automorphism group, and **vertex orbits**—and compares Symbolica `Expression`
    payloads structurally. Toggle the mass assignment below to watch the
    symmetry group shrink and vertex orbits split in real time.
    """)
    return


@app.cell(hide_code=True)
def _():
    break_mass_symmetry = mo.ui.checkbox(
        value=False,
        label="Assign distinct masses (m_1 vs m_2) to top and bottom rails",
    )
    break_mass_symmetry
    return (break_mass_symmetry,)


@app.cell
def _(break_mass_symmetry):
    m1 = S("m_1")
    m2 = S("m_2") if break_mass_symmetry.value else S("m_1")
    m_rung = S("m_r")

    def _double_box(order: tuple[int, ...]) -> g.Graph:
        names = [f"v{i}" for i in range(6)]
        specs = [g.node(names[i], label=names[i]) for i in order]
        by_id = {names[i]: spec for i, spec in zip(order, specs, strict=True)}
        edges = [
            # Top rail: v0 -- v1 -- v2
            (names[0], names[1], m1),
            (names[1], names[2], m1),
            # Bottom rail: v3 -- v4 -- v5
            (names[3], names[4], m2),
            (names[4], names[5], m2),
            # Three vertical rungs
            (names[0], names[3], m_rung),
            (names[1], names[4], m_rung),
            (names[2], names[5], m_rung),
        ]
        return g.build(
            *specs,
            *(
                g.edge(
                    g.source(by_id[a]),
                    f"{a}_{b}",
                    g.sink(by_id[b]),
                    data=mass,
                    orientation=g.Orientation.Undirected,
                )
                for a, b, mass in edges
            ),
            name="double_box",
        )

    box_a = _double_box((0, 1, 2, 3, 4, 5))
    box_b = _double_box((4, 2, 5, 0, 3, 1))

    canonical, _mapping, aut_order, orbits = box_a.canonize()
    generators = box_a.automorphism_generators()
    iso = box_a.isomorphism_to(box_b)

    assert box_a.is_isomorphic(box_b)
    assert box_a.canonical_form() == box_b.canonical_form()
    assert iso is not None
    assert aut_order == (2 if break_mass_symmetry.value else 4)

    _palette = [
        g.Color("#2563eb"),
        g.Color("#d97706"),
        g.Color("#059669"),
        g.Color("#9333ea"),
        g.Color("#dc2626"),
        g.Color("#0891b2"),
    ]
    _unique_orbits = sorted(set(orbits))
    _orbit_color = {
        rep: _palette[i % len(_palette)] for i, rep in enumerate(_unique_orbits)
    }

    def _orbit_node(node: g.Node) -> g.NodeDrawing:
        rep = orbits[node.index]
        return g.NodeDrawing(
            label=g.TextLabel(f"v{node.index} (o{rep})"),
            style={"fill": _orbit_color[rep]},
        )

    def _mass_edge(edge: g.Edge) -> g.EdgeDrawing:
        return g.EdgeDrawing(label=g.TextLabel(str(edge.data)))

    orbit_view = canonical.render(
        config=g.RenderSettings(
            title=f"Canonical graph · |Aut(G)| = {aut_order} · {len(_unique_orbits)} vertex orbits",
            selectors=g.DrawingSelectors(node=_orbit_node, edge=_mass_edge),
        )
    )

    orbit_view
    return aut_order, generators, iso


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    Nodes sharing a color lie in the same vertex orbit. The isomorphism maps
    `box_a` onto its relabeled copy `box_b`, and the automorphism generators
    span the symmetry group counted by $|\mathrm{Aut}(G)|$.
    """)
    return


@app.cell
def _(generators, iso):
    iso, generators
    return


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    ## 4. Combinatorial diagram generation (`Theory`, `Legs`, `Plan`)

    Linnet's generator enumerates unlabeled skeletons and dressed diagrams
    directly from vertex valence signatures—no physics model file required.
    Choose a theory, loop order, and topology constraints to inspect exact counts,
    the weighted symmetry sum $\sum_D 1 / |\mathrm{Aut}(D)|$, and every
    generated `Graph`.
    """)
    return


@app.cell(hide_code=True)
def _():
    theory_choice = mo.ui.dropdown(
        options=["phi^3 scalar", "phi^3 + phi^4 scalar", "Yang-Mills + quark (g, q)"],
        value="Yang-Mills + quark (g, q)",
        label="Theory",
    )
    gen_loops = mo.ui.dropdown(
        options={"0 loops (tree)": 0, "1 loop": 1, "2 loops": 2},
        value="1 loop",
        label="Loop order",
    )
    one_pi_only = mo.ui.checkbox(value=True, label="1PI only (no bridges)")
    allow_tadpoles = mo.ui.checkbox(value=False, label="Allow self-loops (tadpoles)")
    mo.hstack(
        [theory_choice, gen_loops, one_pi_only, allow_tadpoles],
        justify="start",
        wrap=True,
        gap=1.5,
    )
    return allow_tadpoles, gen_loops, one_pi_only, theory_choice


@app.cell
def _(allow_tadpoles, gen_loops, one_pi_only, theory_choice):
    _phi = g.EdgeSignature(S("phi"))
    _gluon = g.EdgeSignature(S("g"))
    _quark = g.EdgeSignature(S("q"), direction=False)

    if theory_choice.value == "phi^3 scalar":
        _theory = g.Theory([[_phi] * 3])
        _legs = g.Legs([(i, _phi) for i in range(1, 5 if gen_loops.value == 0 else 3)])
    elif theory_choice.value == "phi^3 + phi^4 scalar":
        _theory = g.Theory([[_phi] * 3, [_phi] * 4])
        _legs = g.Legs([(i, _phi) for i in range(1, 5 if gen_loops.value == 0 else 3)])
    else:
        _theory = g.Theory(
            [[_gluon] * 3, [_gluon] * 4, [_quark.flip(), _quark, _gluon]]
        )
        _legs = g.Legs(
            [(i, _gluon) for i in range(1, 5 if gen_loops.value == 0 else 3)]
        )

    _structure = g.Structure(
        bridges=g.Bridges.one_pi() if one_pi_only.value else g.Bridges.any(),
        self_loops=allow_tadpoles.value,
    )
    plan = _theory.query(_legs, loops=gen_loops.value, structure=_structure)
    counts = plan.count()
    generated_diagrams = list(plan.diagrams())
    assert len(generated_diagrams) == counts.diagrams
    assert all(
        d.graph().canonize()[2] == d.symmetry_factor() for d in generated_diagrams
    )

    counts
    return counts, generated_diagrams


@app.cell(hide_code=True)
def _(generated_diagrams):
    mo.stop(
        not generated_diagrams, mo.md("No diagrams match the selected constraints.")
    )
    diagram_slider = mo.ui.slider(
        0,
        max(0, len(generated_diagrams) - 1),
        value=0,
        show_value=True,
        label=f"Diagram (0..{max(0, len(generated_diagrams) - 1)})",
    )
    diagram_slider if len(generated_diagrams) > 1 else mo.md("")
    return (diagram_slider,)


@app.cell
def _(diagram_slider, generated_diagrams):
    generated_diagrams[diagram_slider.value]
    return


@app.cell(hide_code=True)
def _(aut_order, counts, cuts, forests, sewn):
    assert sewn.n_nodes == 6 and aut_order >= 2
    mo.Html(
        '<p data-notebook-ready="graph_showcase">'
        f"Linnet showcase verified: {sewn.n_nodes} sewn nodes, "
        f"{len(cuts)} cuts, {len(forests)} spanning trees, "
        f"|Aut|={aut_order}, {counts.diagrams} generated diagram(s)."
        "</p>"
    )
    return


if __name__ == "__main__":
    app.run()
