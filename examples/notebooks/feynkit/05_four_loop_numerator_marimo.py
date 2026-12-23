# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "anywidget>=0.9,<1",
#     "marimo==0.25.1",
#     "symbolica==3.0.1",
# ]
# ///

# Adapted from Symbolica Community examples/hep/four_loop_numerator.py,
# revision 39b556c7d7dcc919f61d125f60ff83f8d49f7ac3 (MIT).
# Copyright (c) 2024 Ruijl Research. See four_loop_numerator.LICENSE.

# ruff: noqa: B018, PLR1711  # Marimo uses expression displays and generated cell returns.

import marimo

__generated_with = "0.24.0"
app = marimo.App(
    width="medium",
    app_title="Four-loop gluon propagator numerators",
)

with app.setup(hide_code=True):
    # MIT License for symbolica-community repository
    #
    # NOTE: this license does not extend to any dependent crates of symbolica-community.
    #
    # Copyright (c) 2024 Ruijl Research
    #
    # Permission is hereby granted, free of charge, to any person obtaining a copy
    # of this software and associated documentation files (the "Software"), to deal
    # in the Software without restriction, including without limitation the rights
    # to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
    # copies of the Software, and to permit persons to whom the Software is
    # furnished to do so, subject to the following conditions:
    #
    # The above copyright notice and this permission notice shall be included in all
    # copies or substantial portions of the Software.
    #
    # THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
    # IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
    # FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
    # AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
    # LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
    # OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
    # SOFTWARE.
    import marimo as mo
    from symbolica import S
    from symbolica.community.graph import Bridges
    from symbolica.community.hepkit import (
        Model,
        Restrict,
        TopologyRules,
    )
    from symbolica.community.tensor import TensorExpression


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    # Four-loop gluon propagator numerators

    Generate all **four-loop 1PI gluon propagator graphs** in QCD with
    **one massless quark flavor**, represented by the down quark.
    Include three- and four-gluon vertices, quark loops, and ghost loops.
    Keep self-energy insertions and exclude tadpoles and reducible graphs.
    Select any topology and particle assignment in the interactive explorer
    below to inspect and reduce its numerator.
    """)
    return


@app.cell(hide_code=True)
def _():
    mo.md("""
    ## Setup and notebook helpers

    The hidden setup cell imports the graph, tensor and notebook primitives.
    The calculation below uses these APIs directly.
    """)
    return


@app.cell(hide_code=True)
def _():
    mo.md("""
    ## Generate the graphs

    The generator supplies the Feynman rules, fermion and ghost arrows,
    symmetry factors, and momentum routing. Generate the diagrams once, then
    select a topology to inspect its numerator and displayed graph. The
    explorer's `value` is the selected `FeynmanDiagram`, used as `diagram` below.
    """)
    return


@app.cell
def _():
    model = Model.qcd().with_massless(["d"])

    process = model.process(["g"], ["g"])
    _request = process.amplitude(
        loops=4,
        restrict=Restrict().exclude_particles(["u", "c", "s", "t", "b"]),
        topology=TopologyRules.amputated(bridges=Bridges.one_pi_in_loops()),
    )
    generation_result = _request.build(naming="D")
    process
    return generation_result, model, process


@app.cell
def _(generation_result):
    explorer = generation_result.widget(selected=0)
    explorer
    return (explorer,)


@app.cell(hide_code=True)
def _(explorer):
    diagram = explorer.value
    mo.stop(
        diagram is None,
        mo.md(
            "Select a dressing in the explorer above to inspect and reduce its numerator."
        ),
    )
    assert diagram is not None
    return (diagram,)


@app.cell
def _(diagram):
    diagram.tensor_reduce(S("D"))
    return


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    ## Build the numerator and projector

    Use the generated loop-momentum routing before contraction, keeping momentum
    differences compact. The quark is already massless in the model, which simplifies
    the Dirac identities.
    Apply $g_{\mu\nu}\delta_{ab}/8$ directly to the generated external ports.
    Color and Lorentz factors stay together; couplings and propagator phases
    are retained. The graph weight is applied separately below.
    """)
    return


@app.cell
def _(diagram, model):
    graph_weight = diagram.overall_factor_expression(evaluate=True)
    _weighted = model.expand_couplings(
        diagram.numerator_expression(in_lmb=True) * graph_weight
    )
    numerator = _weighted.with_lorentz_dimension(S("D")).collect_factors()
    numerator.structure
    return (numerator,)


@app.cell
def _(numerator):
    slots = numerator.structure.slots()
    projector = (
        TensorExpression.g(slots[0], slots[1])
        * TensorExpression.g(slots[2], slots[3])
        / 8
    )
    projector
    return (projector,)


@app.cell
def _(numerator, projector):
    projected_numerator = projector * numerator
    projected_numerator
    return (projected_numerator,)


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    ## Perform simple contractions that do not generate new terms
    """)
    return


@app.cell
def _(projected_numerator):
    projected_numerator.contract().to_dots()
    return


@app.cell
def _(projected_numerator):
    projected_numerator.simplify_algebra(
        contract="minimal", color=True, gamma=False
    ).to_dots()
    return


@app.cell(hide_code=True)
def _():
    mo.md("""
    ## Contract to dot products

    Reduce the projected tensor in one call, including color and Dirac identities
    and Lorentz contractions. The order of contractions is optimized.
    """)
    return


@app.cell
def _(projected_numerator):
    reduced = projected_numerator.simplify_algebra(contract="dots")
    reduced
    return (reduced,)


@app.cell(hide_code=True)
def _():
    mo.md("""
    Number of terms after expanding the numerator:
    """)
    return


@app.cell
def _(reduced):
    expanded_term_count = len(reduced.expand().to_expression())
    expanded_term_count
    return (expanded_term_count,)


@app.cell(hide_code=True)
def _(expanded_term_count, generation_result):
    mo.Html(
        f'<p data-notebook-ready="05_four_loop_numerator_marimo">Generated {len(generation_result):,} graphs and reduced the selected numerator ({expanded_term_count} expanded terms).</p>'
    )
    return


if __name__ == "__main__":
    app.run()
