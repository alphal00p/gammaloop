# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "anywidget>=0.9,<1",
#     "marimo==0.25.1",
#     "symbolica==3.0.1",
#     "ufo-model-loader==1.0.1",
# ]
# ///

# ruff: noqa: B018, PLR1711 -- marimo uses final expressions and explicit cell returns.

import marimo

__generated_with = "0.24.0"
app = marimo.App(width="medium", app_title="FeynKit: Loading UFO models")


@app.cell(hide_code=True)
def _():
    # documentation: setup-only
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Loading a raw UFO model

    This tutorial crosses FeynKit's optional UFO boundary: a conventional Python UFO package is normalized into the same typed `Model` used by the core diagram and expression APIs. We use a tiny scalar theory so every diagnostic count is easy to inspect.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Requirements

    Raw UFO import requires **Python 3.11 or newer** and `ufo-model-loader==1.0.1`. With the shared Symbolica host installed, use:

    ```bash
    python -m pip install --no-deps 'ufo-model-loader==1.0.1'
    ```

    The UFO loader is optional for the other showcases. They share the Marimo and Typst dependencies; normalized JSON loading itself needs no UFO tooling.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    import importlib.util
    import sys
    from pathlib import Path

    _requirements_met = (
        sys.version_info >= (3, 11)
        and importlib.util.find_spec("ufo_model_loader") is not None
    )
    mo.stop(
        not _requirements_met,
        mo.callout(
            mo.md(
                "This optional tutorial needs Python 3.11 or newer and "
                "the pinned `ufo-model-loader==1.0.1` release above. Install it, then rerun "
                "this cell."
            ),
            kind="warn",
            title="UFO loader unavailable",
        ),
    )
    UFO_MODEL = Path(__file__).resolve().parents[3] / "assets/models/ufo/scalars"
    return (UFO_MODEL,)


@app.cell
def _():
    import os

    from symbolica.community.hepkit import (
        Restrict,
        TopologyRules,
        UfoLoader,
    )

    return Restrict, TopologyRules, UfoLoader, os


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Normalize the UFO package

    `UfoLoader.load` returns three typed results together: `model` for physics operations, `parameters` for the applied numerical inputs, and `diagnostics` recording exactly how normalization was requested. `restriction_name="default"` applies `restrict_default.dat`. Here `UFO_MODEL` is the path of the small scalar UFO package shipped in the repository's `assets/models/ufo/scalars`.

    The environment variable below belongs to this teaching fixture—not to FeynKit generally. It limits this generated scalar model to two- and three-point interactions, keeping the tutorial fast and deterministic.
    """)
    return


@app.cell
def _(UFO_MODEL, UfoLoader, os):
    _interaction_key = "UFO_SCALARS_MODEL_N_POINT_INTERACTIONS"
    _previous_interactions = os.environ.get(_interaction_key)
    os.environ[_interaction_key] = "2,3"
    try:
        loaded = UfoLoader(restriction_name="default").load(UFO_MODEL)
    finally:
        if _previous_interactions is None:
            os.environ.pop(_interaction_key, None)
        else:
            os.environ[_interaction_key] = _previous_interactions

    model = loaded.model
    parameters = loaded.parameters
    diagnostics = loaded.diagnostics
    loaded
    return diagnostics, model, parameters


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Check normalization diagnostics

    These counts describe the normalized model actually handed to Rust. They are useful provenance when comparing model restrictions or diagnosing an unexpected set of interaction rules.
    """)
    return


@app.cell
def _(diagnostics):
    diagnostics
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Inspect the typed model and restriction card

    The loader has now left the Python UFO object model behind. Particle, parameter, coupling, and vertex lookups use FeynKit's typed API. Zero widths in the restriction card become internal zero parameters during simplification, while the scalar coupling, masses, and compatibility inputs remain inspectable in the parameter card.

    Model parameters are symbols as well as numbers. This UFO package supplies a LaTeX `texname` for each one, from which FeynKit derives the MathML shown in the cards and in the numerator below.
    """)
    return


@app.cell
def _(model):
    model.particles
    return


@app.cell
def _(parameters):
    parameters
    return


@app.cell
def _(model):
    model.couplings
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Reuse the model in diagram generation

    Nothing downstream is UFO-specific. Generate diagrams directly from the
    loaded `model`; selectors, generation options, graph inspection, CFF
    construction, and Symbolica expressions all compose unchanged.
    """)
    return


@app.cell
def _(Restrict, TopologyRules, model):
    _request = model.process(["scalar_0"], ["scalar_0", "scalar_0"]).amplitude(
        loops=0,
        restrict=Restrict().only_vertices(["V_3_SCALAR_000"]),
        topology=TopologyRules(max_vertices=3),
    )
    generated = _request.build(naming="D")
    generated
    return (generated,)


@app.cell
def _(generated):
    diagram = generated.diagrams[0]
    diagram
    return (diagram,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Expanding the couplings writes the numerator of this first diagram in
    terms of the model parameters.
    """)
    return


@app.cell
def _(diagram, model):
    model.expand_couplings(diagram.numerator_expression())
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Working with your own UFO

    Point `UfoLoader.load` at the UFO package directory and choose a
    `restriction_name` matching `restrict_<name>.dat`; use `None` to accept the
    package's default behavior. Keep `simplify_model=True` for the usual removal
    of zero contributions. Disable `wrap_indices_in_lorentz_structures` only
    when interoperating with code that specifically expects unwrapped UFO
    syntax.

    For reproducible production workflows, normalize once with the UFO bridge and serialize the resulting `Model` to JSON; later sessions can load that JSON without the optional Python dependency.
    """)
    return


@app.cell(hide_code=True)
def _(generated, mo):
    mo.Html(
        f'<p data-notebook-ready="04_ufo_loading_marimo">Loaded the UFO model and generated {len(generated)} tree diagrams.</p>'
    )
    return


if __name__ == "__main__":
    app.run()
