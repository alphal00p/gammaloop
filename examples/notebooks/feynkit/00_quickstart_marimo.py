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
    # FeynKit quickstart

    This ten-minute tour goes from a quantum-field-theory model to typed
    Feynman diagrams, a complete loop integrand and a squared matrix element.
    FeynKit is part of the same `symbolica` installation and shares
    Symbolica's expression engine.

    Every calculation follows the same pipeline:

    `Model` → `Process` → `FeynmanDiagramSet` → `FeynmanDiagram` / `Amplitude`

    `model.process(...)` fixes the external states, and each `Process` method
    is named after what it returns: `process.generate_diagrams(...)` gives the
    diagrams with their numerators and `process.amplitude(...)` their coherent
    sum. `process.amplitude_request(...)` returns a reusable request for
    counting, filtering or generating in stages before numerators are built.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Setup

    Use a Symbolica host built with the HEP community module and import it as
    `hep`. The package root holds the main entry points; request options live
    in `hep.diagram`, amplitudes in `hep.amplitude`, kinematics in
    `hep.kinematics`, and so on.

    Built-in constructors need no model files. `Model.phi3()` is a single
    real scalar with interaction $-g\phi^3/3!$ and unit mass and coupling,
    small enough for an interactive tutorial.
    """)
    return


@app.cell
def _():
    import symbolica.community.hepkit as hep
    from symbolica import S

    model = hep.Model.phi3()
    model
    return S, hep, model


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Generate a one-loop vertex correction

    Particle selectors may be names such as `"phi"`, PDG codes, or
    `hep.diagram.ParticleSelector` objects. `loops=1` requests exactly one
    loop. `one_pi=True` keeps one-particle-irreducible (1PI) diagrams: no
    internal propagator may disconnect the diagram when cut, so corrections on
    the external legs are excluded. `max_vertices=3` bounds the internal
    vertices, and `name_prefix="D"` gives each diagram a canonical name.
    """)
    return


@app.cell
def _(model):
    generated = model.process(["phi"], ["phi", "phi"]).generate_diagrams(
        loops=1, one_pi=True, max_vertices=3, name_prefix="D"
    )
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
    `_expression` return Symbolica expressions, ready for symbolic
    manipulation. Diagrams, edges and expressions all implement notebook rich
    display, so ending a cell with them is enough.
    """)
    return


@app.cell
def _(generated):
    diagram = generated[0]
    diagram.validate()
    diagram
    return (diagram,)


@app.cell
def _(diagram):
    diagram.edges
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Assemble the loop integrand

    A diagram keeps its overall factor (symmetry factor and phases), scalar
    numerator prefactor, numerator and denominator separately. Their product
    is the complete integrand. `in_lmb=True` expresses every edge momentum in
    the loop momentum $K_0$ and the external momenta $P_i$, and
    `model.expand_couplings` replaces named couplings by their parameters.
    """)
    return


@app.cell
def _(diagram, model):
    integrand = model.expand_couplings(
        diagram.overall_factor_expression(evaluate=True)
        * diagram.numerator_prefactor_expression()
        * diagram.numerator_expression(in_lmb=True)
        / diagram.denominator_expression(in_lmb=True)
    )
    integrand
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## From diagrams to a squared matrix element

    At tree level, `process.amplitude(loops=0)` returns the
    $\phi\phi \to \phi\phi$ scattering `Amplitude` directly: it generates
    the $s$-, $t$- and $u$-channel exchanges and sums them coherently.
    """)
    return


@app.cell
def _(model):
    amplitude = model.process(["phi", "phi"], ["phi", "phi"]).amplitude(loops=0)
    amplitude
    return (amplitude,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    `amplitude.squared()` multiplies the amplitude by its conjugate. Scalars
    have no spin or color states to sum, so contracting the result and
    writing scalar products of the external momenta `leg.momentum` in terms of
    the Mandelstam invariants $s$, $t$ and $u$ gives
    $|\mathcal{M}|^2$ directly. `Kinematics.mandelstam` takes the momenta and
    squared masses in the order incoming, incoming, outgoing, outgoing.
    """)
    return


@app.cell
def _(S, amplitude, hep):
    s, t, u = S("s", "t", "u")
    kinematics = hep.Kinematics.mandelstam(
        [leg.momentum for leg in amplitude.legs],
        [leg.particle.mass**2 for leg in amplitude.legs],
        [s, t, u],
    )
    _dots = (
        amplitude.squared()
        .expression()
        .contract(collect_chains=False, collect_traces=False)
        .to_dots()
    )
    matrix_element = kinematics.apply(_dots.to_expression())
    matrix_element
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
    - **05 — Four-loop numerators** generates every four-loop gluon
      propagator graph and reduces their numerators.
    - **06 — Amplitudes and squared matrix elements** carries QED
      $e^-e^+ \to \mu^-\mu^+$ to its cross section and filters one-loop QCD
      diagrams while they are generated.
    - **07 — Vacuum tensor reduction** projects symbolic tensor numerators
      and splits a vacuum graph into scalar contributions.
    """)
    return


@app.cell(hide_code=True)
def _(amplitude, diagram, generated, mo):
    mo.Html(
        f'<p data-notebook-ready="00_quickstart_marimo">Generated {len(generated)} one-loop diagram{"s" if len(generated) != 1 else ""} '
        f"(the displayed diagram has {diagram.loop_count} loop{'s' if diagram.loop_count != 1 else ''}) "
        f"and squared a {len(amplitude.diagrams)}-diagram tree amplitude.</p>"
    )
    return


if __name__ == "__main__":
    app.run()
