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
    sewn.render_config = g.RenderSettings(title="Sewn two-loop graph")
    assert sewn.n_nodes == 6 and sewn.n_edges == 10
    assert sewn.external_half_edges().n_half_edges == 2
    mo.hstack(
        [
            left_piece.render(config=g.RenderSettings(title="Left piece")),
            right_piece.render(config=g.RenderSettings(title="Right piece")),
            sewn.render(),
        ],
        widths="equal",
        gap=1,
    )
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

    mo.vstack(
        [
            mo.md(
                f"Selection covers **{len(sewn.nodes_of(selection))} nodes** and "
                f"**{selection.n_half_edges} half-edges**, with "
                f"**{cut_edges.n_half_edges} cut internal half-edges** "
                f"(**{all_boundary.n_half_edges} total boundary ports** including external legs). "
                f"Notice how `concretize()` turns every dashed red cut edge into a dangling leg "
                f"and `contract()` collapses the highlighted region into a single `blob` node."
            ),
            mo.hstack(
                [
                    selection_view,
                    detached.render(),
                    contracted.render(),
                ],
                widths="equal",
                gap=1,
            ),
        ]
    )
    return contracted, detached, selection


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    ## 2. Structural algorithms in pictures

    Every topological query in Linnet returns `Subgraph` values (or structured
    records wrapping them), so you can pass any cut, bond, spanning tree,
    fundamental cycle, bridge, or tadpole directly to `Subgraph.render()`.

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
    cycles, basis_tree = algo_graph.cycle_basis()
    bridges_sg = algo_graph.bridges()
    tadpole_list = algo_graph.tadpoles(["n0", "n3"])

    assert len(cuts) == 5
    assert len(forests) == 16
    assert len(cycles) == algo_graph.cyclomatic_number() == 3
    assert len(algo_graph.edges_of(bridges_sg)) == 1
    assert len(tadpole_list) == 1

    mo.md(
        f"Graph summary: **{algo_graph.n_nodes} nodes**, **{algo_graph.n_edges} edges** "
        f"(cyclomatic number **{algo_graph.cyclomatic_number()}**) · "
        f"**{len(cuts)}** s–t cuts · **{len(bonds)}** minimal bonds (size ≤ 3) · "
        f"**{len(forests)}** spanning trees · **{len(cycles)}** fundamental cycles · "
        f"**{len(algo_graph.edges_of(bridges_sg))}** bridge · **{len(tadpole_list)}** tadpole component(s)."
    )
    return (
        algo_graph,
        basis_tree,
        bonds,
        bridges_sg,
        cuts,
        cycles,
        forests,
        tadpole_list,
    )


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
    algo_mode
    return (algo_mode,)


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


@app.cell
def _(
    algo_graph,
    algo_index,
    algo_mode,
    basis_tree,
    bonds,
    bridges_sg,
    cuts,
    cycles,
    forests,
    tadpole_list,
):
    _idx = algo_index.value
    _mode = algo_mode.value

    if _mode == "s-t cuts (all_cuts)":
        _cut = cuts[_idx]
        _cut_names = [e.name or f"e{e.index}" for e in _cut.edges]
        _cut_ids = {e.index for e in _cut.edges}
        _source_nodes = {n.index for n in algo_graph.nodes_of(_cut.source_side)}

        def _cut_node(node: g.Node) -> g.NodeDrawing:
            _paint = (
                g.Color("#2563eb")
                if node.index in _source_nodes
                else g.Color("#0f766e")
            )
            return g.NodeDrawing(style={"fill": _paint})

        def _cut_edge(edge: g.Edge) -> g.EdgeDrawing:
            if edge.index in _cut_ids:
                return g.EdgeDrawing(
                    label=g.TextLabel(edge.name or "", fill=g.Color("#dc2626")),
                    style={
                        "stroke": g.Stroke(
                            paint=g.Color("#dc2626"),
                            thickness=g.Length.pt(1.5),
                            dash=g.Dash(g.DashPattern.Dashed),
                        )
                    },
                )
            return g.EdgeDrawing()

        _view = algo_graph.render(
            config=g.RenderSettings(
                title=f"Cut {_idx + 1}/{len(cuts)}: cutset = {_cut_names}",
                selectors=g.DrawingSelectors(node=_cut_node, edge=_cut_edge),
            )
        )
        _caption = (
            f"Blue nodes = source side (`n0`), teal nodes = target side (`n5`), "
            f"dashed red edges = separating cutset ({len(_cut.edges)} edge(s))."
        )
    elif _mode == "Minimal bonds (all_bonds)":
        _sg = bonds[_idx]
        _names = [e.name or f"e{e.index}" for e in algo_graph.edges_of(_sg)]
        _view = _sg.render(
            config=g.RenderSettings(
                title=f"Minimal bond {_idx + 1}/{len(bonds)}: {_names}"
            )
        )
        _caption = "An inclusion-minimal edge cutset disconnecting the graph."
    elif _mode == "Spanning forests (all_spanning_forests)":
        _sg = forests[_idx]
        _view = _sg.render(
            config=g.RenderSettings(
                title=f"Spanning forest {_idx + 1}/{len(forests)} ({len(algo_graph.edges_of(_sg))} tree edges)"
            )
        )
        _caption = (
            "Highlighted edges form a maximal acyclic subgraph covering all vertices."
        )
    elif _mode == "Cycle basis (cycle_basis)":
        _cycle = cycles[_idx]
        _view = _cycle.filter.render(
            config=g.RenderSettings(
                title=f"Fundamental cycle {_idx + 1}/{len(cycles)} (tree edges: {len(algo_graph.edges_of(basis_tree))})"
            )
        )
        _caption = "Each basis cycle closes one chord against the spanning forest returned by `cycle_basis()`."
    elif _mode == "Bridges (bridges)":
        _view = bridges_sg.render(
            config=g.RenderSettings(title="1PR bridge edges (graph.bridges())")
        )
        _caption = "Removing any highlighted bridge increases the number of connected components."
    else:
        _sg = tadpole_list[_idx]
        _view = _sg.render(
            config=g.RenderSettings(
                title=f"Tadpole {_idx + 1}/{len(tadpole_list)} relative to externals [n0, n3]"
            )
        )
        _caption = (
            "Component disconnected from the external terminals once its bridge is cut."
        )

    mo.vstack([mo.md(_caption), _view])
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

    canonical, mapping, aut_order, orbits = box_a.canonize()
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

    mo.vstack(
        [
            mo.md(
                f"- `box_a.is_isomorphic(box_b)` → **`{box_a.is_isomorphic(box_b)}`** "
                f"(node map `{iso.nodes}`)\n"
                f"- Automorphism group order **`|Aut(G)| = {aut_order}`** with "
                f"**{len(generators)}** generator(s): "
                f"`{[gen.nodes for gen in generators]}`\n"
                f"- Vertex orbits on canonical indices: **`{orbits}`** "
                f"(nodes sharing a color are equivalent under graph symmetry)"
            ),
            orbit_view,
        ]
    )
    return aut_order, canonical, generators, iso, mapping, orbits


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

    mo.md(
        f"**Query result ({len(_legs)} external legs, {gen_loops.value} loop(s)):** "
        f"**{counts.skeletons}** skeleton(s) · **{counts.diagrams}** diagram(s) · "
        f"$\\sum 1/|\\mathrm{{Aut}}(D)| = \\mathbf{{{counts.sum_inv_aut}}}$ "
        f"(every diagram's symmetry factor verified against `graph().canonize()[2]`)."
    )
    return counts, generated_diagrams, plan


@app.cell(hide_code=True)
def _(generated_diagrams):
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
    mo.stop(
        not generated_diagrams, mo.md("No diagrams match the selected constraints.")
    )
    _diagram = generated_diagrams[diagram_slider.value]
    _graph = _diagram.graph()

    def _field_edge(edge: g.Edge) -> g.EdgeDrawing:
        _label = str(edge.data) if edge.data is not None else ""
        if _label == "g":
            return g.EdgeDrawing(
                label=g.TextLabel("g", fill=g.Color("#b45309")),
                style={
                    "stroke": g.Stroke(
                        paint=g.Color("#d97706"),
                        thickness=g.Length.pt(1.2),
                        dash=g.Dash(g.DashPattern.Dashed),
                    )
                },
            )
        if _label == "q":
            return g.EdgeDrawing(
                label=g.TextLabel("q", fill=g.Color("#1d4ed8")),
                style={
                    "stroke": g.Stroke(
                        paint=g.Color("#2563eb"),
                        thickness=g.Length.pt(1.3),
                    )
                },
            )
        return g.EdgeDrawing(
            label=g.TextLabel(_label, fill=g.Color("#0f766e")),
            style={
                "stroke": g.Stroke(
                    paint=g.Color("#0d9488"),
                    thickness=g.Length.pt(1.1),
                )
            },
        )

    _graph.render(
        config=g.RenderSettings(
            title=(
                f"Diagram {diagram_slider.value + 1}/{len(generated_diagrams)} · "
                f"{_diagram.loops} loop(s) · |Aut| = {_diagram.symmetry_factor()}"
            ),
            selectors=g.DrawingSelectors(edge=_field_edge),
        )
    )
    return


@app.cell(hide_code=True)
def _(aut_order, counts, cuts, forests, sewn):
    assert sewn.n_nodes == 6 and aut_order >= 2 and counts.diagrams >= 1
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
