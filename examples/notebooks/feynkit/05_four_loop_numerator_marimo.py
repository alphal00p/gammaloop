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
    from collections import Counter

    import marimo as mo
    import symbolica.community.hepkit as hep
    from symbolica import S
    from symbolica.community.tensor import TensorExpression


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    # Four-loop gluon propagator numerators

    Generate all **four-loop one-particle-irreducible (1PI) gluon propagator
    graphs** in QCD with **one massless quark flavor**, represented by the down
    quark. Include three- and four-gluon vertices, quark loops, and ghost loops.
    Self-energy insertions on internal lines are 1PI subgraphs and stay;
    reducible graphs, and with them tadpoles, are excluded.
    Select any topology and particle assignment in the interactive explorer
    to inspect and reduce its numerator, then survey the whole collection and
    reduce every two-loop graph in one batch.
    """)
    return


@app.cell(hide_code=True)
def _():
    mo.md("""
    ## Setup and notebook helpers

    The hidden setup cell imports `symbolica.community.hepkit` as `hep`,
    together with the tensor and notebook primitives. The calculation below
    uses these APIs directly.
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

    `TopologyRules.one_pi(snails=Veto.massless())` states the selection
    directly. Strict 1PI forbids every bridge, an internal propagator whose cut
    disconnects the graph. Self-energy insertions on the external gluons and
    tadpoles both hang off such a bridge, so 1PI already removes them and needs
    no `self_energies` or `tadpoles` veto. Snails, loops closing on a single
    four-gluon vertex, create no bridge and are vetoed explicitly; being
    massless, they are scaleless.

    Because every internal particle is massless, `Veto.massless()` and
    `Veto.all()` reject the same snails. At a fixed loop order,
    `Bridges.one_pi_in_loops()` coincides with `Bridges.one_pi()`. The longer
    spelling `TopologyRules.amputated(bridges=Bridges.one_pi_in_loops())`
    therefore generates exactly the same graphs.
    """)
    return


@app.cell
def _():
    def gluon_self_energy(process, loops):
        return process.amplitude(
            loops=loops,
            restrict=hep.diagram.Restrict().exclude_particles(
                ["u", "c", "s", "t", "b"]
            ),
            topology=hep.diagram.TopologyRules.one_pi(
                snails=hep.diagram.Veto.massless()
            ),
        )

    return (gluon_self_energy,)


@app.cell
def _(gluon_self_energy):
    model = hep.Model.qcd().with_massless(["d"])

    process = model.process(["g"], ["g"])
    generation_result = gluon_self_energy(process, 4).build(naming="D")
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
def _():
    mo.md(r"""
    ## Survey the whole collection

    The explorer inspects one graph at a time; a real calculation loops over
    all of them. Iterating a `BuiltDiagramSet` yields `FeynmanDiagram` objects
    without building their aggregate numerators, so classifying thousands of
    graphs by the particles on their internal lines is cheap.
    """)
    return


@app.cell
def _(model):
    def loop_content(diagram):
        codes = {abs(edge.particle_pdg) for edge in diagram.internal_edges}
        return " + ".join(sorted(model.particle_by_pdg(code).name for code in codes))

    return (loop_content,)


@app.cell
def _(generation_result, loop_content):
    _census = Counter(loop_content(item) for item in generation_result)
    dict(_census.most_common())
    return


@app.cell(hide_code=True)
def _():
    mo.md(r"""
    ## Reduce a batch of graphs

    The function below bundles the steps applied to the selected graph: graph
    weight and coupling expansion, the $g_{\mu\nu}\delta_{ab}/8$ projector,
    and reduction to dot products. Applying it to every two-loop graph of the
    same request shows how a multi-diagram calculation proceeds while keeping
    the notebook fast; the four-loop set uses the same loop.
    """)
    return


@app.cell
def _(model):
    def reduce_projected(diagram):
        _weighted = model.expand_couplings(
            diagram.numerator_expression(in_lmb=True)
            * diagram.overall_factor_expression(evaluate=True)
        )
        _numerator = _weighted.with_lorentz_dimension(S("D")).collect_factors()
        _slots = _numerator.structure.slots()
        _projector = (
            TensorExpression.g(_slots[0], _slots[1])
            * TensorExpression.g(_slots[2], _slots[3])
            / 8
        )
        return (_projector * _numerator).simplify_algebra(contract="dots")

    return (reduce_projected,)


@app.cell
def _(gluon_self_energy, process):
    two_loop_graphs = gluon_self_energy(process, 2).build(naming="D")
    two_loop_graphs
    return (two_loop_graphs,)


@app.cell
def _(loop_content, reduce_projected, two_loop_graphs):
    two_loop_terms = Counter()
    two_loop_graph_counts = Counter()
    for _graph in two_loop_graphs:
        _content = loop_content(_graph)
        two_loop_graph_counts[_content] += 1
        two_loop_terms[_content] += len(
            reduce_projected(_graph).expand().to_expression()
        )
    {
        content: {
            "graphs": two_loop_graph_counts[content],
            "expanded terms": two_loop_terms[content],
        }
        for content in sorted(two_loop_graph_counts)
    }
    return (two_loop_terms,)


@app.cell(hide_code=True)
def _(expanded_term_count, generation_result, two_loop_graphs, two_loop_terms):
    mo.Html(
        f'<p data-notebook-ready="05_four_loop_numerator_marimo">Generated {len(generation_result):,} graphs, reduced the selected numerator ({expanded_term_count} expanded terms) '
        f"and reduced all {len(two_loop_graphs)} two-loop graphs ({sum(two_loop_terms.values())} expanded terms).</p>"
    )
    return


if __name__ == "__main__":
    app.run()
