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
app = marimo.App(width="medium", app_title="FeynKit: A first diagram")


@app.cell(hide_code=True)
def _():
    # documentation: setup-only
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # FeynKit one-loop quickstart

    This ten-minute tour goes from a normalized quantum-field-theory model to
    typed Feynman diagrams. FeynKit is part of the same `symbolica`
    installation and shares Symbolica's expression engine.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Setup

    Use a Symbolica host built with the HEP community module. Import the
    classes used in each notebook directly from `symbolica.community.hepkit`.

    Built-in constructors need no model files. This example uses a single
    real scalar with a cubic interaction and unit mass and coupling.
    """)
    return


@app.cell
def _():
    from symbolica.community.graph import Bridges
    from symbolica.community.hepkit import Model, TopologyRules

    return Bridges, Model, TopologyRules


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Construct a built-in model

    `Model.phi3()` constructs a real scalar with interaction
    $-g\phi^3/3!$. It is deliberately small enough for an interactive
    tutorial and requires no Python UFO tooling.
    """)
    return


@app.cell
def _(Model):
    model = Model.phi3()
    model
    return (model,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Describe and generate an amplitude

    Particle selectors may be names such as `"phi"`, PDG codes, or
    explicit `ParticleSelector` objects. Here `loops=1` requests exactly
    one loop (equivalent to `Loops.total(1)`). `TopologyRules.amputated(...)`
    vetoes self-energies, tadpoles, and snails, while `bridges=Bridges.one_pi_in_loops()`
    adds the loop-only one-particle-irreducible policy. These are this example's
    criteria, not shared defaults. `request.build(naming="D")` runs discovery
    and numerator construction in one call. Below, we select the first diagram
    without a self-edge for a particularly clear visualization.
    """)
    return


@app.cell
def _(Bridges, TopologyRules, model):
    request = model.process(["phi"], ["phi", "phi"]).amplitude(
        loops=1,
        topology=TopologyRules.amputated(
            max_vertices=3,
            bridges=Bridges.one_pi_in_loops(),
        ),
    )
    generated = request.build(naming="D")
    generated
    return (generated,)


@app.cell
def _(generated):
    generated.report
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Inspect a typed diagram

    Vertices and edges retain physics metadata. Methods ending in
    `_expression` return native `symbolica.core.Expression` objects, ready for
    symbolic manipulation. Diagrams, edges, and expressions all implement
    notebook rich display, so ending a cell with them is enough.
    """)
    return


@app.cell
def _(generated):
    diagram = next(
        item
        for item in generated.diagrams
        if all(edge.source != edge.target for edge in item.edges)
    )
    diagram.validate()
    diagram
    return (diagram,)


@app.cell
def _(diagram):
    diagram.overall_factor_expression(evaluate=True)
    return


@app.cell
def _(diagram):
    diagram.edges
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Where to go next

    - **01 — Models and diagrams** covers particle/parameter lookup, parameter
      cards, loop ranges, graph round trips, and loop-momentum bases.
    - **02 — CFF and Symbolica** constructs a Cross-Free Family representation
      and converts it to a Symbolica expression.
    - **03 — Kinematics and jets** covers the mostly-minus metric, boosts,
      rotations, angular distances, and generalized-$k_T$ clustering.
    - **04 — Loading UFO models** normalizes raw model files and inspects
      the applied restriction card and loader diagnostics.
    - **07 — Vacuum tensor reduction** projects symbolic tensor numerators
      and splits a vacuum graph into scalar contributions.
    """)
    return


@app.cell(hide_code=True)
def _(diagram, generated, mo):
    mo.Html(
        f'<p data-notebook-ready="00_quickstart_marimo">Generated {len(generated)} diagram{"s" if len(generated) != 1 else ""}; '
        f"the displayed diagram has {diagram.loop_count} loop{'s' if diagram.loop_count != 1 else ''}.</p>"
    )
    return


if __name__ == "__main__":
    app.run()
