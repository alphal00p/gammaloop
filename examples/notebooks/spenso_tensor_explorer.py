# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "symbolica==3.0.1",
#     "marimo==0.25.1",
#     "anywidget>=0.9,<1",
# ]
# ///

"""Explore a concrete rank-three spinor current and its matrix slices."""

# ruff: noqa: B018, PLR1711 -- marimo uses final expressions and explicit cell returns.

import marimo

__generated_with = "0.24.0"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    from symbolica import S
    from symbolica.community.tensor import (
        Representation,
        TensorExpression,
        TensorLibrary,
        TensorName,
    )

    return Representation, S, TensorExpression, TensorLibrary, TensorName, mo


@app.cell
def _(Representation, TensorExpression, TensorName):
    spinor = Representation.bis(4)
    Jbar = TensorName(
        "Jbar",
        print={
            "typst": "macron(J)",
            "latex": r"\bar{J}",
            "mathml": '<mover accent="true"><mi>J</mi><mo>‾</mo></mover>',
        },
    )(spinor)
    gamma = TensorExpression.dirac_gamma(4)
    current = Jbar(1) * gamma(1, 2, 1) * gamma(2, 3, 2) * gamma(3, 4, 3)
    current
    return (current,)


@app.cell
def _(TensorLibrary, current):
    current.to_network(library=TensorLibrary.hep_lib_atom())
    return


@app.cell
def _(TensorLibrary, current):
    library = TensorLibrary.hep_lib_atom()
    network = current.to_network(library=library)
    network.execute(library=library)
    kernel = network.result_tensor(library=library)
    kernel
    return kernel, library


@app.cell
def _(library):
    library
    return


@app.cell
def _(Representation, mo):
    _lorentz = Representation.mink(4)
    mo.hstack(
        [mo.as_html(_lorentz.name), mo.as_html(_lorentz), mo.as_html(_lorentz(1))],
        justify="start",
        align="start",
        gap=2,
        wrap=True,
    )
    return


@app.cell
def _(TensorExpression):
    TensorExpression.dirac_gamma(4)(1, 2, 1)
    return


@app.cell
def _(Representation, S, TensorName):
    TensorName("explorer::A")(
        S("x"), 7, Representation.mink(4)(1), Representation.bis(4)
    ).structure
    return


@app.cell
def _(kernel):
    kernel.structure
    return


@app.cell
def _(kernel, mo):
    assert kernel.shape == (4, 4, 4, 4)
    component_index = mo.ui.slider(
        0, 255, value=0, label="Flat component index", show_value=True
    )
    component_index
    return (component_index,)


@app.cell
def _(component_index, kernel, mo):
    selected_component = kernel[component_index.value]
    mo.vstack(
        [
            mo.md(f"Component **{component_index.value}** of the 256-entry current"),
            mo.as_html(selected_component),
        ]
    )
    return (selected_component,)


@app.cell(hide_code=True)
def _(mo, selected_component):
    assert selected_component is not None
    mo.Html(
        '<span data-notebook-ready="spenso_tensor_explorer">Example computations completed.</span>'
    )
    return


if __name__ == "__main__":
    app.run()
