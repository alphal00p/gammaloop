# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "anywidget>=0.9,<1",
#     "marimo==0.25.1",
#     "symbolica==3.0.1",
# ]
# ///

# ruff: noqa: B018, PLR1711 -- marimo uses final expressions and explicit cell returns.

import marimo

__generated_with = "0.24.0"
app = marimo.App(width="medium", app_title="FeynKit: Models, generation, and graphs")


@app.cell(hide_code=True)
def _():
    # documentation: setup-only
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Models, parameters, and diagram generation

    This tutorial treats a model as physics data: inspect particles and
    parameters, make an immutable parameter update, generate tree and loop
    diagrams, and inspect their graph structure. `Model.phi_3_4()` provides
    one real scalar with independent cubic (`g`) and quartic (`lam`) couplings;
    its mass and both couplings default to one.
    """)
    return


@app.cell
def _():
    import symbolica.community.hepkit as hep

    model = hep.Model.phi_3_4()
    return hep, model


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Particle content

    Lookups are available by model name or PDG code. Spin follows the UFO
    convention $2s+1$, so the scalar entries have `spin == 1`.
    """)
    return


@app.cell
def _(model):
    _phi = model.particle("phi")
    assert _phi.spin == 1
    assert model.particle_by_pdg(9000001).name == _phi.name
    _phi
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Parameter cards and immutability

    `hep.model.ParameterCard` is mutable configuration, while
    `Model.with_parameter_card` returns a new model. Without an evaluator,
    changing an external parameter intentionally invalidates dependent
    internal parameters and couplings rather than leaving stale values; reading
    one raises `hep.model.ModelError`.
    """)
    return


@app.cell
def _(hep, model):
    _card = model.default_parameter_card()
    _card.set("lam", 2.5)
    _updated = model.with_parameter_card(_card)

    try:
        _dependent_coupling = _updated.coupling("SCALAR4_COUPLING").value
    except hep.model.ModelError:
        _dependent_coupling = "not evaluated after the parameter update"

    {
        "original lambda": model.parameter("lam").value,
        "updated lambda": _updated.parameter("lam").value,
        "dependent coupling": _dependent_coupling,
    }
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Model-owned generation and inclusive loop ranges

    Each `Process` method is named after what it returns.
    `process.generate_diagrams(loops=(0, 1))` generates the diagrams with their
    numerators over an inclusive loop interval (equivalent to
    `hep.diagram.Loops.total((0, 1))`), and `process.amplitude(...)` returns
    their coherent sum. External states may use `Particle` objects from that
    model directly. `process.cross_section(loops=...)` instead counts sewn
    forward-graph loops (equivalent to `hep.diagram.Loops.forward(...)`); it
    constructs sewn graphs without integrating phase space.
    `process.amplitude_request(...)` returns a reusable request whose
    `generate()` retains compact prepared assignments without numerators.
    """)
    return


@app.cell
def _(model):
    incoming_particles = [model.particle("phi")]
    outgoing_particles = [
        model.particle_by_pdg(9000001),
        incoming_particles[0].antiparticle,
    ]

    process = model.process(incoming_particles, outgoing_particles)
    process
    return (process,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Selection options are plain keywords on `process.generate_diagrams(...)`. The loop
    interval mixes tree and one-loop diagrams, so strict 1PI (`one_pi=True`)
    would remove the tree-level exchanges. Instead, `amputated=True` keeps
    reducible trees while vetoing external-leg self-energies, tadpoles and
    snails, and `one_pi="loops"` requires one-particle irreducibility only for
    the loop diagrams. Diagram naming is requested inline via `name_prefix="D"`.

    To share one selection across several requests, build the immutable
    `hep.diagram.TopologyRules`, `Restrict`, `Loops`, and `Orders`
    specifications once and pass them as `topology=`, `restrict=`, `loops=`
    or `orders=`; the cell below checks that a reusable `TopologyRules`
    matches the inline keywords, read back with the request method
    `topology()`.
    Execution settings and progress belong to `hep.diagram.Run`, which shows
    progress bars automatically in notebooks and also accepts a custom progress
    callback; `threads=4` is the shorthand for a worker limit alone.
    """)
    return


@app.cell
def _(hep, process):
    generated = process.generate_diagrams(
        loops=(0, 1), amputated=True, max_vertices=3, one_pi="loops", name_prefix="D"
    )
    _shared_rules = hep.diagram.TopologyRules.amputated(
        max_vertices=3, bridges="one_pi_in_loops"
    )
    _request = process.amplitude_request(
        loops=(0, 1), amputated=True, max_vertices=3, one_pi="loops"
    )
    assert repr(_request.topology()) == repr(_shared_rules)
    generated
    return (generated,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Graph interchange and validation

    Diagrams round-trip through JSON for lossless storage and through DOT for
    graph-tool interoperability. Deserialization requires the canonical model,
    verifies its fingerprint, and restores a self-contained diagram.
    """)
    return


@app.cell
def _(generated, hep, model):
    _loop_diagram = next(
        diagram
        for diagram in generated.diagrams
        if diagram.loop_count == 1
        and all(edge.source != edge.target for edge in diagram.edges)
    )

    from_json = hep.FeynmanDiagram.from_json(model, _loop_diagram.to_json())
    _from_dot = hep.FeynmanDiagram.from_dot(model, _loop_diagram.to_dot())
    from_json.validate()
    _from_dot.validate()
    from_json
    return (from_json,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Select interaction regions

    External states live on dangling edges in an amplitude. Every vertex is
    an interaction. Graph analysis calls Rust Linnet directly, and filters
    receive the diagram's physics objects. `diagram.filter(...)` returns a
    `hep.diagram.Subgraph` inheriting `FeynmanDiagram`, so the selected region can compute
    its own numerator, denominator, routing, or CFF expression.
    """)
    return


@app.cell
def _(from_json):
    selected_region = from_json.filter(edge=lambda edge: not edge.is_external)
    selected_region
    return (selected_region,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Routing the selected region's numerator through its own momentum basis
    expresses it in loop and external momenta.
    """)
    return


@app.cell
def _(model, selected_region):
    _basis = selected_region.momentum_basis()
    _numerator = model.expand_couplings(selected_region.numerator_expression())
    _basis.route_expression(_numerator)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Loop-momentum bases

    A basis identifies loop edges, tree edges, dependent external momenta, and
    the signed loop/external momentum signature carried by every edge.
    """)
    return


@app.cell
def _(from_json):
    _bases = from_json.loop_momentum_bases(limit=8)
    _bases[0]
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Loading UFO models

    For a raw UFO model directory, use Python 3.11 or newer and the
    `ufo-model-loader==1.0.1` release pinned in **04 — Loading UFO models**.
    That notebook installs and exercises the optional boundary explicitly.

    Configure a `hep.UfoLoader`, for example
    `hep.UfoLoader(restriction_name="massless").load(path)`. It returns a
    `hep.ufo.LoadedModel` containing the normalized `model`, its `parameters`, and
    detailed loader `diagnostics`. Normalized JSON remains the reproducible,
    dependency-free choice for saved analyses.
    """)
    return


@app.cell(hide_code=True)
def _(from_json, generated, mo):
    mo.Html(
        f'<p data-notebook-ready="01_models_and_diagrams_marimo">Validated a graph round-trip and generated {len(generated)} diagrams across the requested loop orders.</p>'
    )
    return


if __name__ == "__main__":
    app.run()
