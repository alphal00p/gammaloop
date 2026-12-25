# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "symbolica==3.0.1",
#     "marimo==0.25.1",
#     "anywidget>=0.9,<1",
# ]
# ///

# ruff: noqa: PLR1711  # Empty cell returns are Marimo syntax.

import marimo

__generated_with = "0.24.0"
app = marimo.App(width="medium", app_title="Gamma five, slices and projections")


@app.cell(hide_code=True)
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Gamma five, slices and projections

    Dimensional regularization continues the Lorentz algebra to $d$ dimensions,
    but $\gamma_5$ and the Levi-Civita tensor do not continue uniquely. This
    notebook follows the choices Spenso and Idenso make explicit:

    1. **Index spaces.** The physical and evanescent parts of $d$-dimensional
       Minkowski space are coordinate *slices* of one root space, connected by
       the projection tensor $\Pi$.
    2. **Prescriptions.** One `gamma_scheme` and one `epsilon_convention` are
       applied to the same benchmark traces.
    3. **A BMHV calculation.** A $d$-dimensional chiral line is split,
       its external momentum is declared four-dimensional, its loop momentum is
       embedded and its four-dimensional limit is taken.

    Every displayed result is checked by an `assert`: if a cell runs, its identity holds.
    """)
    return


@app.cell
def _():
    import symbolica as sy
    from symbolica.community import tensor as spenso
    from symbolica.community.tensor import (
        AUTO,
        DisplaySettings,
        Representation,
        Tensor,
        TensorExpression,
        TensorName,
        TensorNetwork,
        chain,
        trace,
    )

    return (
        AUTO,
        DisplaySettings,
        Representation,
        Tensor,
        TensorExpression,
        TensorName,
        TensorNetwork,
        chain,
        spenso,
        sy,
        trace,
    )


@app.cell(hide_code=True)
def _(mo):
    layout = mo.ui.radio(
        options={
            "Ports": "ports",
            "Schoonschip": "schoonschip",
            "Function call": "call",
        },
        value="Ports",
        inline=True,
        label="Tensor layout",
    )
    show_dimensions = mo.ui.switch(value=True, label="Show dimensions")
    parentheses = mo.ui.switch(value=True, label="Parentheses")
    commas = mo.ui.switch(value=False, label="Commas")
    symbol_scripts = mo.ui.switch(value=True, label="Symbol scripts")
    index_gap = mo.ui.dropdown(
        options={"Tight": "0em", "Default": "0.08em", "Open": "0.18em"},
        value="Default",
        label="Index spacing",
    )
    factor_gap = mo.ui.dropdown(
        options={"Tight": "0.04em", "Default": "0.12em", "Open": "0.24em"},
        value="Default",
        label="Factor spacing",
    )
    mo.vstack(
        [
            mo.md(
                "**Display.** Keep *Show dimensions* on to tell a barred "
                "`slice(d, 0, 4)` index from a hatted `slice(d, 4, dh)` one."
            ),
            layout,
            mo.hstack(
                [show_dimensions, parentheses, commas, symbol_scripts],
                justify="start",
                wrap=True,
            ),
            mo.hstack([index_gap, factor_gap], justify="start", wrap=True),
        ],
        gap=1,
    )
    return (
        commas,
        factor_gap,
        index_gap,
        layout,
        parentheses,
        show_dimensions,
        symbol_scripts,
    )


@app.cell
def _(
    DisplaySettings,
    commas,
    factor_gap,
    index_gap,
    layout,
    parentheses,
    show_dimensions,
    symbol_scripts,
):
    display_settings = DisplaySettings(
        tensor_layout=layout.value,
        show_dimensions=show_dimensions.value,
        parentheses=parentheses.value,
        commas=commas.value,
        symbol_scripts=symbol_scripts.value,
        index_gap=index_gap.value,
        factor_gap=factor_gap.value,
    )
    return (display_settings,)


@app.cell(hide_code=True)
def _(display_settings, mo, spenso):
    # documentation: setup-only
    def math(expression):
        """Render a TensorExpression or Symbolica expression with the controls."""
        if hasattr(expression, "to_html"):
            return mo.Html(expression.to_html(settings=display_settings))
        return mo.Html(spenso.to_html(expression, settings=display_settings))

    def card(label, expression, note=""):
        parts = [mo.md(f"**{label}**"), math(expression)]
        if note:
            parts.append(mo.md(note))
        return mo.vstack(parts, gap=0.5)

    return card, math


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 1. Orthogonal subspaces and the projection $\Pi$

    `Representation.slice(offset, length)` selects coordinates of a root space.
    The 't Hooft–Veltman split of $d = 4 + \hat d$ dimensions uses

    | Space | Constructor | Dimension |
    |---|---|---|
    | full | `Representation.mink(d)` | $d$ |
    | barred | `full.slice(0, 4)` | `slice(d, 0, 4)` |
    | hatted | `full.slice(4, dh)` | `slice(d, 4, dh)` |
    | time | `bar.slice(0, 1)` | `slice(d, 0, 1)` |
    | space | `bar.slice(1, 3)` | `slice(d, 1, 3)` |

    Nested slices compose onto the root, so `bar.slice(1, 3)` and
    `full.slice(1, 3)` are the same space. `TensorExpression.proj` builds
    $\Pi$, the identity on the coordinates that two slices share. It is
    rectangular: it maps a $d$-dimensional index to a 4-dimensional one, and
    no relation such as $d = 4 + \hat d$ is assumed.
    """)
    return


@app.cell
def _(Representation, TensorExpression, sy):
    d, dh = sy.S("d"), sy.S("dh")
    full = Representation.mink(d)
    bar = full.slice(0, 4)
    hat = full.slice(4, dh)
    time_slice = bar.slice(0, 1)
    space_slice = bar.slice(1, 3)
    mink4 = Representation.mink(4)

    # Slices keep their provenance and compose onto the root space.
    assert bar.dimension == sy.E("spenso::slice(d,0,4)")
    assert hat.dimension == sy.E("spenso::slice(d,4,dh)")
    assert space_slice == full.slice(1, 3)
    assert bar.slice(0, 4) == bar
    assert full.slice(0, d) == full
    assert bar != mink4
    assert TensorExpression.g(bar).shape == (4, 4)
    assert TensorExpression.g(hat).shape == (dh, dh)
    return bar, d, dh, full, hat, mink4, space_slice, time_slice


@app.cell
def _(TensorExpression, bar, dh, full, hat, mink4, space_slice, time_slice):
    _proj = TensorExpression.proj

    # Π(bar, full) Π(full, bar): retraction onto the barred metric.
    retraction_input = _proj(bar("x"), full("mu")) * _proj(full("mu"), bar("y"))
    retraction = retraction_input.contract()
    assert retraction == TensorExpression.g(bar("x"), bar("y"))

    # Π(bar, full) Π(full, hat): the orthogonal complement vanishes.
    orthogonal_input = _proj(bar("x"), full("mu")) * _proj(full("mu"), hat("y"))
    orthogonal = orthogonal_input.contract()
    assert orthogonal.to_expression() == 0

    # Π(full, bar) Π(bar, full) is the barred projector P on d dimensions. It
    # is neither g(d) nor g(bar), so it stays explicit after contraction.
    projector_input = _proj(full("mu"), bar("x")) * _proj(bar("x"), full("nu"))
    projector = projector_input.contract()
    assert projector == projector_input
    assert projector != TensorExpression.g(full("mu"), full("nu"))
    assert "spenso::Π" in projector.to_expression().format_plain()

    # Traces of the two projectors count the coordinates of each slice.
    bar_count_input = _proj(bar("x"), full("mu")) * _proj(full("mu"), bar("x"))
    hat_count_input = _proj(hat("y"), full("mu")) * _proj(full("mu"), hat("y"))
    bar_count = bar_count_input.contract()
    hat_count = hat_count_input.contract()
    assert bar_count.to_expression() == 4
    assert hat_count.to_expression() == dh
    assert "slice" not in hat_count.to_expression().format_plain()

    # Nested 3 + 1 slices: time and space are orthogonal inside the barred space.
    time_space = (
        _proj(time_slice("t"), bar("x")) * _proj(bar("x"), space_slice("i"))
    ).contract()
    space_count = (
        _proj(space_slice("i"), full("mu")) * _proj(full("mu"), space_slice("i"))
    ).contract()
    assert time_space.to_expression() == 0
    assert space_count.to_expression() == 3

    # A native mink(4) has four coordinates but is not a slice of mink(d).
    try:
        _proj(mink4("x"), bar("y"))
    except ValueError as _error:
        provenance_error = str(_error)
    else:
        raise AssertionError("mink(4) and mink(d).slice(0, 4) must not project")
    assert "subspaces of one representation space" in provenance_error
    return (
        bar_count,
        bar_count_input,
        hat_count,
        hat_count_input,
        orthogonal,
        orthogonal_input,
        projector,
        projector_input,
        provenance_error,
        retraction,
        retraction_input,
        space_count,
        time_space,
    )


@app.cell
def _(Tensor, TensorExpression, TensorName, TensorNetwork, mink4):
    # A concrete 3 + 1 split of mink(4): the spatial slice keeps the root's
    # metric signs, and Π restricts components without changing their sign.
    spatial = mink4.slice(1, 3)
    u = Tensor.dense(TensorName.vector("u")(spatial), [1.0, 2.0, 3.0])
    w = Tensor.dense(TensorName.vector("w")(spatial), [4.0, 5.0, 6.0])
    spatial_product = u * w
    spatial_product.execute()
    spatial_dot = float(str(spatial_product.result_scalar()))
    assert spatial_dot == -(1 * 4 + 2 * 5 + 3 * 6)

    spatial_metric_network = TensorNetwork(TensorExpression.g(spatial)("i", "j"))
    spatial_metric_network.execute()
    spatial_metric_tensor = spatial_metric_network.result_tensor()
    spatial_metric = [
        [int(str(spatial_metric_tensor[row, column])) for column in range(3)]
        for row in range(3)
    ]
    assert spatial_metric == [[-1, 0, 0], [0, -1, 0], [0, 0, -1]]

    embedding_network = TensorNetwork(TensorExpression.proj(mink4("mu"), spatial("i")))
    embedding_network.execute()
    embedding_tensor = embedding_network.result_tensor()
    embedding_matrix = [
        [int(str(embedding_tensor[row, column])) for column in range(3)]
        for row in range(4)
    ]
    # Stored components carry the metric of the root, like g(mink(4)).
    assert embedding_matrix == [[0, 0, 0], [-1, 0, 0], [0, -1, 0], [0, 0, -1]]

    v_components = [10.0, 11.0, 12.0, 13.0]
    v = Tensor.dense(TensorName.vector("v")(mink4), v_components)
    restriction = TensorNetwork(TensorExpression.proj(spatial("i"), mink4("mu"))) * v
    restriction.execute()
    restricted_tensor = restriction.result_tensor()
    restricted = [float(str(restricted_tensor[index])) for index in range(3)]
    # Π(space, 4) v(4) = (v_1, v_2, v_3): the contraction metric cancels the
    # signs stored in Π.
    assert restricted == v_components[1:]
    return (
        embedding_matrix,
        restricted,
        restriction,
        spatial_dot,
        spatial_metric,
        v_components,
    )


@app.cell(hide_code=True)
def _(
    bar_count,
    bar_count_input,
    card,
    embedding_matrix,
    hat_count,
    hat_count_input,
    math,
    mo,
    orthogonal,
    orthogonal_input,
    projector,
    projector_input,
    provenance_error,
    restricted,
    restriction,
    retraction,
    retraction_input,
    space_count,
    spatial_dot,
    spatial_metric,
    time_space,
    v_components,
):
    def identity(label, before, after, note=""):
        return mo.vstack(
            [
                mo.md(f"**{label}**"),
                mo.hstack(
                    [math(before), mo.md("$\\longrightarrow$"), math(after)],
                    justify="start",
                    align="center",
                    gap=1,
                    wrap=True,
                ),
                mo.md(note) if note else mo.md(""),
            ],
            gap=0.25,
        )

    def matrix_table(rows, row_labels, column_labels):
        header = "| | " + " | ".join(column_labels) + " |"
        rule = "|---" * (len(column_labels) + 1) + "|"
        body = [
            f"| {label} | " + " | ".join(f"{value:g}" for value in row) + " |"
            for label, row in zip(row_labels, rows, strict=True)
        ]
        return mo.md("\n".join([header, rule, *body]))

    projections = mo.vstack(
        [
            identity(
                "Retraction to the subspace metric",
                retraction_input,
                retraction,
                r"$\Pi(\bar 4, d)\,\Pi(d, \bar 4) = \bar g$.",
            ),
            identity(
                "The orthogonal complement vanishes",
                orthogonal_input,
                orthogonal,
                r"$\Pi(\bar 4, d)\,\Pi(d, \hat d) = 0$.",
            ),
            identity(
                "The projector on d dimensions stays explicit",
                projector_input,
                projector,
                r"$P_{\bar 4} = \Pi(d, \bar 4)\,\Pi(\bar 4, d)$ is the barred part "
                r"of $g_d$. It is neither $g_d$ nor $g_{\bar 4}$.",
            ),
            mo.hstack(
                [
                    identity("Barred cardinality", bar_count_input, bar_count),
                    identity("Hatted cardinality", hat_count_input, hat_count),
                ],
                widths="equal",
                align="start",
                gap=2,
            ),
        ],
        gap=1.5,
    )
    nested = mo.vstack(
        [
            mo.hstack(
                [
                    card(r"Π(time, bar) Π(bar, space)", time_space),
                    card(r"Tr Π(space, full) Π(full, space)", space_count),
                ],
                widths="equal",
                align="start",
                gap=2,
            ),
            mo.callout(
                mo.md(
                    '`TensorExpression.proj(Representation.mink(4)("x"), '
                    'bar("y"))` raises `ValueError`:\n\n'
                    f"> {provenance_error}"
                ),
                kind="info",
                title="Provenance check",
            ),
        ],
        gap=1,
    )
    numerical = mo.vstack(
        [
            mo.md(
                "A concrete split of `mink(4)`: `spatial = mink(4).slice(1, 3)`. "
                "The dense spatial vectors $u = (1, 2, 3)$ and $w = (4, 5, 6)$ "
                f"contract to **{spatial_dot:g}** because the slice keeps the "
                "root signs."
            ),
            mo.hstack(
                [
                    mo.vstack(
                        [
                            mo.md("**g(spatial)**: offset-aware signs"),
                            matrix_table(spatial_metric, "123", ["1", "2", "3"]),
                        ]
                    ),
                    mo.vstack(
                        [
                            mo.md("**Π(mink(4), spatial)**: stored 4 × 3 components"),
                            matrix_table(embedding_matrix, "0123", ["1", "2", "3"]),
                        ]
                    ),
                ],
                widths="equal",
                align="start",
                gap=2,
            ),
            mo.md(
                f"Contracting $\\Pi$ with $v = {tuple(v_components)}$ gives "
                f"**{tuple(restricted)}**: the components $(v_1, v_2, v_3)$, "
                "with no sign flip, because the contraction metric cancels "
                "the signs stored in $\\Pi$."
            ),
            mo.accordion(
                {
                    "Restriction network (DOT)": mo.md(
                        f"```dot\n{restriction.to_dot()}\n```"
                    )
                }
            ),
        ],
        gap=1,
    )
    mo.ui.tabs(
        {
            "Π algebra": projections,
            "3 + 1 slices and provenance": nested,
            "Numerical slice": numerical,
        }
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 2. Gamma-five schemes and epsilon conventions

    `simplify_algebra(gamma_scheme=..., epsilon_convention=...)` applies one
    prescription to a whole expression. The benchmarks are:

    * the four-dimensional axial trace
      $\operatorname{tr}(\gamma_5\gamma^\mu\gamma^\nu\gamma^\rho\gamma^\sigma)$,
      which depends only on the $\varepsilon$ normalization;
    * the $d$-dimensional trace
      $\operatorname{tr}(\gamma_5\gamma^\mu\gamma_5\gamma^\nu)$;
    * the open word $\gamma_5\gamma^\mu\gamma_5$ in $d$ dimensions.

    The default `four_dimensional` scheme requires evidence that a
    four-dimensional identity applies, so the $d$-dimensional benchmarks stay
    unevaluated under it.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    gamma_scheme = mo.ui.dropdown(
        options={
            "Four-dimensional (default)": "four_dimensional",
            "Anticommuting γ5 pairs": "anticommuting_gamma5_pairs",
            "NDR": "ndr",
            "Larin": "larin",
            "KKS": "kks",
            "BMHV": "bmhv",
        },
        value="Four-dimensional (default)",
        label="gamma_scheme",
    )
    epsilon_convention = mo.ui.radio(
        options={
            "imaginary_minus (FORM, default)": "imaginary_minus",
            "imaginary_plus": "imaginary_plus",
            "real_plus (Peskin–Schroeder, FeynCalc)": "real_plus",
            "real_minus (Bjorken–Drell, UFO)": "real_minus",
        },
        value="imaginary_minus (FORM, default)",
        label="epsilon_convention",
    )
    reading_point = mo.ui.slider(
        start=0, stop=6, value=0, step=1, label="KKS reading point", show_value=True
    )
    mo.hstack([gamma_scheme, epsilon_convention], justify="start", align="start", gap=2)
    return epsilon_convention, gamma_scheme, reading_point


@app.cell
def _(
    AUTO,
    Representation,
    TensorExpression,
    chain,
    d,
    dh,
    full,
    mink4,
    sy,
    trace,
):
    import functools

    spin = Representation.bis(4)
    gamma5 = TensorExpression.gamma5(4)
    gamma4 = TensorExpression.dirac_gamma(4)
    gamma_d = TensorExpression.dirac_gamma(d)

    SCHEMES = (
        "four_dimensional",
        "anticommuting_gamma5_pairs",
        "ndr",
        "larin",
        "kks",
        "bmhv",
    )
    CONVENTIONS = ("imaginary_minus", "imaginary_plus", "real_plus", "real_minus")

    def scheme_options(scheme, convention="imaginary_minus", *, epsilon=False):
        options = {
            "color": False,
            "epsilon": epsilon,
            "gamma_scheme": scheme,
            "epsilon_convention": convention,
        }
        if scheme == "bmhv":
            options.update(bmhv_dimension=d, bmhv_hat_dimension=dh)
        return options

    benchmarks = {
        "axial_trace_4": trace(
            spin,
            gamma5,
            *(
                gamma4(AUTO, AUTO, mink4(label))
                for label in ("mu", "nu", "rho", "sigma")
            ),
        ),
        "two_gamma5_trace_d": trace(
            spin,
            gamma5,
            gamma_d(AUTO, AUTO, full("mu")),
            gamma5,
            gamma_d(AUTO, AUTO, full("nu")),
        ),
        "open_word_d": chain(
            spin("i"), spin("j"), gamma5, gamma_d(AUTO, AUTO, full("mu")), gamma5
        ),
    }
    # Traces enable epsilon identities: Larin writes a bare gamma five through
    # an epsilon tensor and needs them to close the pair. The open word keeps
    # its bare insertion visible.
    EPSILON = {"axial_trace_4": True, "two_gamma5_trace_d": True, "open_word_d": False}

    @functools.cache
    def evaluate(benchmark, scheme, convention="imaginary_minus"):
        return benchmarks[benchmark].simplify_algebra(
            **scheme_options(scheme, convention, epsilon=EPSILON[benchmark])
        )

    epsilon4 = TensorExpression.levi_civita(mink4, rank=4)("mu", "nu", "rho", "sigma")
    LINEAR_FACTOR = {
        "imaginary_minus": sy.E("4"),
        "imaginary_plus": sy.E("-4"),
        "real_plus": sy.E("-4i"),
        "real_minus": sy.E("4i"),
    }
    return (
        CONVENTIONS,
        LINEAR_FACTOR,
        SCHEMES,
        benchmarks,
        epsilon4,
        evaluate,
        gamma4,
        gamma5,
        gamma_d,
        scheme_options,
        spin,
    )


@app.cell
def _(
    AUTO,
    CONVENTIONS,
    LINEAR_FACTOR,
    Representation,
    SCHEMES,
    TensorExpression,
    bar,
    benchmarks,
    chain,
    d,
    dh,
    epsilon4,
    evaluate,
    full,
    gamma4,
    gamma_d,
    mink4,
    scheme_options,
    spin,
    trace,
):
    # Every scheme agrees on the four-dimensional axial trace; only the epsilon
    # normalization changes its prefactor.
    for _convention in CONVENTIONS:
        for _scheme in SCHEMES:
            assert evaluate("axial_trace_4", _scheme, _convention) == (
                LINEAR_FACTOR[_convention] * epsilon4
            ), (_scheme, _convention)

    _metric_d = TensorExpression.g(full)("mu", "nu")
    _metric_4 = TensorExpression.g(mink4)("mu", "nu")
    _ordinary_d = chain(spin("i"), spin("j"), gamma_d(AUTO, AUTO, full("mu")))
    _ordinary_4 = chain(spin("i"), spin("j"), gamma4(AUTO, AUTO, mink4("mu")))

    def _difference(left, right):
        return (left.to_expression() - right.to_expression()).expand()

    _two = {scheme: evaluate("two_gamma5_trace_d", scheme) for scheme in SCHEMES}
    _open = {scheme: evaluate("open_word_d", scheme) for scheme in SCHEMES}

    # Default: no four-dimensional evidence, so both words stay unevaluated.
    assert _two["four_dimensional"] == benchmarks["two_gamma5_trace_d"]
    assert _open["four_dimensional"] == benchmarks["open_word_d"]
    # Anticommuting pairs cancel inside even traces only.
    assert _two["anticommuting_gamma5_pairs"] == -4 * _metric_d
    assert _open["anticommuting_gamma5_pairs"] == benchmarks["open_word_d"]
    # NDR and KKS anticommute gamma five in d dimensions.
    for _scheme in ("ndr", "kks"):
        assert _two[_scheme] == -4 * _metric_d, _scheme
        assert _open[_scheme] == -_ordinary_d, _scheme
    # Larin: the bare insertion gives the dimensional factor exactly, which is
    # -4 at d = 4, and keeps the open word as an epsilon insertion.
    _larin_factor = (d - 1) * (d - 2) * (d - 3) * (d - 8) / 6
    assert _difference(_two["larin"], _larin_factor * _metric_d) == 0
    assert _larin_factor.replace(d, 4).expand() == -4
    # Without epsilon identities the two four-forms stay whole tensors, and
    # contracting them afterwards gives the same factor.
    _larin_unpaired = benchmarks["two_gamma5_trace_d"].simplify_algebra(
        **scheme_options("larin")
    )
    assert "spenso::epsilon" in _larin_unpaired.to_expression().format_plain()
    _larin_paired = _larin_unpaired.simplify_algebra(
        **scheme_options("larin", epsilon=True)
    )
    assert _difference(_larin_paired, _larin_factor * _metric_d) == 0
    _larin_open = _open["larin"].to_expression().format_plain()
    assert _larin_open.count("spenso::epsilon") == 2
    assert "spenso::gamma5" not in _larin_open
    # Explicit Larin constructors Γ_{5,L}^μ and γ_{5,L} display with dedicated
    # structured notation and lower under the active epsilon convention.
    _larin_axial = TensorExpression.larin_axial_current(d)
    _larin_pseudo = TensorExpression.larin_pseudoscalar(d)
    larin_axial_trace = trace(
        spin,
        _larin_axial(AUTO, AUTO, full("mu")),
        *(gamma_d(AUTO, AUTO, full(label)) for label in ("nu", "rho", "sigma")),
    )
    larin_pseudo_trace = trace(
        spin,
        _larin_pseudo,
        gamma_d(AUTO, AUTO, full("mu")),
        _larin_pseudo,
        gamma_d(AUTO, AUTO, full("nu")),
    )
    _eps_d_all = TensorExpression.levi_civita(full, rank=4)("mu", "nu", "rho", "sigma")
    larin_axial_reduced = {}
    for _convention in CONVENTIONS:
        _reduced_axial = larin_axial_trace.simplify_algebra(
            **scheme_options("larin", _convention)
        )
        assert (
            _difference(_reduced_axial, -LINEAR_FACTOR[_convention] * _eps_d_all) == 0
        ), _convention
        larin_axial_reduced[_convention] = _reduced_axial
    _reduced_pseudo = larin_pseudo_trace.simplify_algebra(
        **scheme_options("larin", epsilon=True)
    )
    assert _difference(_reduced_pseudo, _larin_factor * _metric_d) == 0
    # BMHV: the split through Π and its physical projection.
    _bmhv_two = _two["bmhv"].to_expression().format_plain()
    assert "spenso::Π" in _bmhv_two
    assert "slice(d,0,4)" in _bmhv_two and "slice(d,4,dh)" in _bmhv_two
    assert _two["bmhv"].bmhv_physical_projection(d, dh) == -4 * _metric_4
    assert _open["bmhv"].bmhv_physical_projection(d, dh) == -_ordinary_4

    # Pair contractions follow the convention: ε ε = +24 for the imaginary
    # normalizations (ε^{0123} = ±i) and -24 for the real ones (ε^{0123} = ±1),
    # because (±i)^2 = -1 flips the sign of an even product relative to (±1)^2 = +1.
    _eps_d = TensorExpression.levi_civita(full, rank=4)
    _eps_bar = TensorExpression.levi_civita(bar, rank=4)
    _cof3 = Representation.cof(3)
    _eps_col = TensorExpression.levi_civita(_cof3, rank=3)
    _eps_col_dual = TensorExpression.levi_civita(_cof3.dual(), rank=3)
    _eps_d_pair = _eps_d("x", "y", "a", "b") * _eps_d("y", "c", "x", "d")
    _eps_bar_pair = _eps_bar("x", "y", "z", "a") * _eps_bar("z", "x", "b", "y")
    _eps_col_pair = _eps_col("i", "j", "k") * _eps_col_dual("i", "j", "l")
    _g_d = TensorExpression.g(full)
    _g_bar = TensorExpression.g(bar)
    _col_expected = 2 * TensorExpression.g(_cof3("k"), _cof3.dual()("l"))
    _PAIR_SIGN = {
        "imaginary_minus": 1,
        "imaginary_plus": 1,
        "real_plus": -1,
        "real_minus": -1,
    }

    epsilon_pair = {}
    epsilon_contractions = {}
    for _convention in CONVENTIONS:
        _sign = _PAIR_SIGN[_convention]
        epsilon_pair[_convention] = (
            (epsilon4 * epsilon4)
            .simplify_algebra(
                gamma=False, color=False, epsilon=True, epsilon_convention=_convention
            )
            .to_expression()
        )
        _d_reduced = _eps_d_pair.simplify_algebra(
            gamma=False, color=False, epsilon=True, epsilon_convention=_convention
        )
        _bar_reduced = _eps_bar_pair.simplify_algebra(
            gamma=False, color=False, epsilon=True, epsilon_convention=_convention
        )
        _col_reduced = _eps_col_pair.simplify_algebra(
            gamma=False, color=False, epsilon=True, epsilon_convention=_convention
        )
        assert (
            _difference(
                _d_reduced,
                _sign
                * (d - 3)
                * (d - 2)
                * (_g_d("a", "c") * _g_d("b", "d") - _g_d("a", "d") * _g_d("b", "c")),
            )
            == 0
        ), _convention
        assert _difference(_bar_reduced, -6 * _sign * _g_bar("a", "b")) == 0, (
            _convention
        )
        assert _difference(_col_reduced, _col_expected) == 0, _convention
        epsilon_contractions[_convention] = {
            "larin_d": (_eps_d_pair, _d_reduced),
            "slice_4": (_eps_bar_pair, _bar_reduced),
            "color_su3": (_eps_col_pair, _col_reduced),
        }
    assert epsilon_pair == {
        "imaginary_minus": 24,
        "imaginary_plus": 24,
        "real_plus": -24,
        "real_minus": -24,
    }
    return (
        epsilon_contractions,
        epsilon_pair,
        larin_axial_reduced,
        larin_axial_trace,
        larin_pseudo_trace,
    )


@app.cell
def _(AUTO, d, full, gamma5, gamma_d, spin, trace):
    # KKS needs a non-cyclic ordered trace with a reading point. Inserting a
    # contracted pair after gamma five makes the result depend on that point.
    _axial = [gamma5, *(gamma_d(AUTO, AUTO, full(label)) for label in "pqrs")]
    _reference = (
        trace(spin, *_axial, cyclic=False)
        .simplify_algebra(color=False, gamma_scheme="kks")
        .to_expression()
        .expand()
    )
    kks_line = (
        gamma5
        * gamma_d(AUTO, AUTO, full("a"))
        * gamma_d(AUTO, AUTO, full("a"))
        * _axial[1]
        * _axial[2]
        * _axial[3]
        * _axial[4]
    )

    def kks_coefficient(point):
        value = (
            kks_line.trace(reading_point=point)
            .simplify_algebra(color=False, gamma_scheme="kks")
            .to_expression()
        )
        return (value.expand() / _reference).together()

    # Reading from gamma five gives d T; reading from the second gamma of the
    # pair gives (8 - d) T. Both are 4 T in four dimensions.
    assert kks_coefficient(0) == d
    assert (kks_coefficient(2) - (8 - d)).expand() == 0
    return kks_coefficient, kks_line


@app.cell(hide_code=True)
def _(
    benchmarks,
    d,
    epsilon_contractions,
    epsilon_convention,
    epsilon_pair,
    evaluate,
    gamma_scheme,
    kks_coefficient,
    kks_line,
    larin_axial_reduced,
    larin_axial_trace,
    larin_pseudo_trace,
    math,
    mo,
    reading_point,
):
    _scheme = gamma_scheme.value
    _convention = epsilon_convention.value
    _labels = {
        "axial_trace_4": r"$\operatorname{tr}(\gamma_5\gamma^\mu\gamma^\nu\gamma^\rho\gamma^\sigma)$, 4 dimensions",
        "two_gamma5_trace_d": r"$\operatorname{tr}(\gamma_5\gamma^\mu\gamma_5\gamma^\nu)$, $d$ dimensions",
        "open_word_d": r"$\gamma_5\gamma^\mu\gamma_5$, $d$ dimensions",
    }
    _larin_prefactors = {
        "imaginary_minus": "",
        "imaginary_plus": "-",
        "real_plus": r"-i\,",
        "real_minus": r"i\,",
    }
    _larin_insertion = (
        f"{_larin_prefactors[_convention]}\\varepsilon\\gamma\\gamma\\gamma\\gamma/24"
    )
    _notes = {
        "four_dimensional": "Without four-dimensional evidence the $d$-dimensional words stay unevaluated.",
        "anticommuting_gamma5_pairs": "Pairs of $\\gamma_5$ cancel inside even traces; open words are kept.",
        "ndr": "$\\gamma_5$ anticommutes with every $d$-dimensional $\\gamma$.",
        "larin": f"Under `epsilon_convention={_convention!r}`, a bare $\\gamma_5$ becomes "
        f"${_larin_insertion}$: the trace keeps "
        "$(d-1)(d-2)(d-3)(d-8)/6$, which is $-4$ at $d=4$. The open word shows the bare insertion.",
        "kks": "Even words anticommute. An odd loop needs a non-cyclic ordered trace (`trace(..., reading_point=i)` or `line.trace(reading_point=i)`), shown below.",
        "bmhv": "Free full indices are split through $\\Pi$: $4(-\\bar g^{\\mu\\nu} + \\hat g^{\\mu\\nu})$ and "
        "$-\\bar\\gamma^\\mu + \\hat\\gamma^\\mu$. Section 3 projects such results to four dimensions.",
    }
    _rows = []
    for _benchmark, _label in _labels.items():
        _result = evaluate(_benchmark, _scheme, _convention)
        _rows.append(
            mo.vstack(
                [
                    mo.md(f"**{_label}**"),
                    mo.hstack(
                        [
                            math(benchmarks[_benchmark]),
                            mo.md("$\\longrightarrow$"),
                            math(_result),
                        ],
                        justify="start",
                        align="center",
                        gap=1,
                        wrap=True,
                    ),
                ],
                gap=0.25,
            )
        )

    def _arrow(label, before, after):
        return mo.vstack(
            [
                mo.md(f"**{label}**"),
                mo.hstack(
                    [math(before), mo.md("$\\longrightarrow$"), math(after)],
                    justify="start",
                    align="center",
                    gap=1,
                    wrap=True,
                ),
            ],
            gap=0.25,
        )

    _eps_examples = epsilon_contractions[_convention]
    _extras = [
        mo.callout(
            mo.md(_notes[_scheme]), kind="neutral", title=f"gamma_scheme = {_scheme!r}"
        ),
        mo.md(
            f"Under `epsilon_convention={_convention!r}`, the pair contraction "
            f"$\\varepsilon_{{\\mu\\nu\\rho\\sigma}}\\varepsilon^{{\\mu\\nu\\rho\\sigma}}$ "
            f"is **{epsilon_pair[_convention]}**."
        ),
        mo.accordion(
            {
                "Closed-form epsilon contractions (d dims, 4D slice, SU(3))": mo.vstack(
                    [
                        _arrow(
                            "Symbolic d dimensions (2 shared dummies, rising factorial)",
                            *_eps_examples["larin_d"],
                        ),
                        _arrow(
                            "Four-dimensional slice d[0:4] (3 shared dummies)",
                            *_eps_examples["slice_4"],
                        ),
                        _arrow(
                            "Dual SU(3) color representations (2 shared dummies)",
                            *_eps_examples["color_su3"],
                        ),
                    ],
                    gap=0.9,
                )
            }
        ),
    ]
    if _scheme == "larin":
        _extras.append(
            mo.vstack(
                [
                    _arrow(
                        "Explicit Larin axial current Γ₅,L",
                        larin_axial_trace,
                        larin_axial_reduced[_convention],
                    ),
                    _arrow(
                        "Explicit Larin pseudoscalar γ₅,L(d)",
                        larin_pseudo_trace,
                        evaluate("two_gamma5_trace_d", "larin", _convention),
                    ),
                ],
                gap=0.75,
            )
        )
    if _scheme == "kks":
        _ordered_trace = kks_line.trace(reading_point=reading_point.value)
        _coefficient = kks_coefficient(reading_point.value)
        assert _coefficient.replace(d, 4).expand() == 4
        _extras.append(
            mo.vstack(
                [
                    mo.md(
                        "Read $[\\gamma_5, \\gamma^a, \\gamma_a, \\gamma^p, \\gamma^q, "
                        "\\gamma^r, \\gamma^s]$ from a chosen matrix (`|` marks the "
                        "non-cyclic reading point). Relative to the reading $T$ of "
                        "$[\\gamma_5, \\gamma^p, \\gamma^q, \\gamma^r, \\gamma^s]$ at zero:"
                    ),
                    reading_point,
                    math(_ordered_trace),
                    mo.md(
                        f"$\\mathrm{{KKS}}_{{{reading_point.value}}} = "
                        f"({_coefficient.to_latex()})\\, T$"
                    ),
                ],
                gap=0.5,
            )
        )
    mo.vstack([*_rows, *_extras], gap=1.25)
    return


@app.cell(hide_code=True)
def _(CONVENTIONS, LINEAR_FACTOR, SCHEMES, evaluate, math, mo):
    # A fixed comparison: the live controls above do not affect this table.
    def _cell(expression):
        return math(expression).text

    _table_style = "border-collapse:collapse;width:100%"
    _th_style = (
        "border-bottom:1px solid var(--gray-5,#ddd);"
        "padding:0.35em 0.6em;text-align:left;vertical-align:middle"
    )
    _td_style = f"{_th_style};max-width:32em;overflow-x:auto"

    def _th(content):
        return f'<th style="{_th_style}">{content}</th>'

    def _td(content):
        return f'<td style="{_td_style}">{content}</td>'

    _header = (
        f"<tr>{_th('gamma_scheme')}"
        f"{_th('tr(γ5 γ<sup>μ</sup> γ5 γ<sup>ν</sup>), d dims')}"
        f"{_th('γ5 γ<sup>μ</sup> γ5, d dims')}</tr>"
    )
    _rows = "".join(
        f"<tr>{_td(f'<code>{scheme}</code>')}"
        f"{_td(_cell(evaluate('two_gamma5_trace_d', scheme)))}"
        f"{_td(_cell(evaluate('open_word_d', scheme)))}</tr>"
        for scheme in SCHEMES
    )
    _conventions_header = (
        f"<tr>{_th('epsilon_convention')}"
        f"{_th('tr(γ5 γ<sup>μ</sup> γ<sup>ν</sup> γ<sup>ρ</sup> γ<sup>σ</sup>), 4 dims')}"
        f"{_th('prefactor of ε')}</tr>"
    )
    _conventions = "".join(
        f"<tr>{_td(f'<code>{convention}</code>')}"
        f"{_td(_cell(evaluate('axial_trace_4', 'four_dimensional', convention)))}"
        f"{_td(LINEAR_FACTOR[convention])}</tr>"
        for convention in CONVENTIONS
    )
    mo.vstack(
        [
            mo.md("### Comparison across all schemes and conventions"),
            mo.Html(f'<table style="{_table_style}">{_header}{_rows}</table>'),
            mo.Html(
                f'<table style="{_table_style}">{_conventions_header}{_conventions}</table>'
            ),
        ],
        gap=1,
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. A BMHV calculation: split, declare, embed, project

    Sandwich the axial Ward-identity combination between a contracted pair:

    $$
    X = \gamma^a\left[(\not k + \not p)\gamma_5 + \gamma_5 \not k\right]\gamma_a ,
    $$

    with loop momentum $k$ and external momentum $p$, both $d$-dimensional. In four
    dimensions $X = 2\not p\gamma_5$. In BMHV, $\gamma_5$ anticommutes only with the
    barred part of a slash, $\{\not k, \gamma_5\} = 2\gamma_5\hat{\not k}$, and
    the contracted pair leaves an evanescent factor $\hat d$.
    """)
    return


@app.cell
def _(
    AUTO,
    TensorExpression,
    TensorName,
    bar,
    chain,
    d,
    dh,
    full,
    gamma5,
    hat,
    mink4,
    scheme_options,
    spin,
    sy,
):
    _k = TensorName.vector("k")
    p = TensorName.vector("p")
    bmhv = scheme_options("bmhv", epsilon=True)
    ends = (spin("i"), spin("j"))

    def slash(vector, space, label):
        gamma = TensorExpression.dirac_gamma(space.dimension)
        return (gamma(AUTO, AUTO, space(label)) * vector(space)(label)).contract()

    def ward_sandwich(space):
        gamma = TensorExpression.dirac_gamma(space.dimension)

        def line(*factors):
            return chain(
                *ends,
                gamma(AUTO, AUTO, space("a")),
                *factors,
                gamma(AUTO, AUTO, space("a")),
            )

        return (
            line(slash(_k, space, "l"), gamma5)
            + line(slash(p, space, "l"), gamma5)
            + line(gamma5, slash(_k, space, "l"))
        )

    def same(left, right):
        return (left.to_expression() - right.to_expression()).expand() == 0

    sandwich = ward_sandwich(full)
    pbar_line = chain(*ends, slash(p, bar, "l"), gamma5)
    phat_line = chain(*ends, slash(p, hat, "l"), gamma5)
    khat_line = chain(*ends, slash(_k, hat, "l"), gamma5)
    p4_line = chain(*ends, slash(p, mink4, "l"), gamma5)

    # Four dimensions: the naive Ward identity.
    assert same(ward_sandwich(mink4).simplify_algebra(color=False), 2 * p4_line)

    # 1. Split in BMHV: barred and hatted slashes, the evanescent tag dh.
    split = sandwich.simplify_algebra(**bmhv)
    assert same(
        split,
        (2 - dh) * pbar_line + (6 - dh) * phat_line + (12 - 2 * dh) * khat_line,
    )
    _split_text = split.to_expression().format_plain()
    assert "slice(d,0,4)" in _split_text and "slice(d,4,dh)" in _split_text

    # 2. Declare the external momentum four-dimensional: p-hat = 0.
    declared = split.simplify_algebra(**bmhv, bmhv_four_dimensional=[sy.S("p")])
    assert same(declared, (2 - dh) * pbar_line + (12 - 2 * dh) * khat_line)

    # 3. Embed the loop momentum: k-hat through its full components and Π, the
    #    form a d-dimensional tensor reduction consumes. Rust performs this
    #    rewrite with BmhvSpaces::embed_in_full_space; here it is written out.
    gamma_hat = TensorExpression.dirac_gamma(hat.dimension)
    khat_embedded = (
        chain(*ends, gamma_hat(AUTO, AUTO, hat("y")), gamma5)
        * TensorExpression.proj(full("b"), hat("y"))
        * _k(full)("b")
    )
    embedded = (2 - dh) * pbar_line + (12 - 2 * dh) * khat_embedded
    assert "spenso::Π" in embedded.to_expression().format_plain()
    # The scheme's absorption rules undo the embedding.
    assert same(embedded.simplify_algebra(**bmhv), declared)
    # The physical projection does not commute with open contractions.
    try:
        embedded.bmhv_physical_projection(d, dh)
    except ValueError as _error:
        # Keep the reason; the remainder lists the offending slots.
        embedded_projection_error = str(_error).split(";")[0]
    else:
        raise AssertionError("an embedded expression must be reduced first")

    # 4. Formal physical projection of the compact step-2 expression (in a
    #    genuine loop calculation, d-dimensional tensor reduction on step 3
    #    runs before discarding remaining external hatted terms).
    projected = declared.bmhv_physical_projection(d, dh)
    assert same(projected, (2 - dh) * p4_line)
    _projected = projected.to_expression()
    assert "slice" not in _projected.format_plain()
    # The evanescent tag survives, and dh -> 0 recovers the four-dimensional result.
    assert _projected.replace(dh, 0) != _projected
    assert (_projected.replace(dh, 0) - 2 * p4_line.to_expression()).expand() == 0
    # NDR keeps 2 + dh instead: the schemes differ by evanescent terms.
    ndr = sandwich.simplify_algebra(**scheme_options("ndr"))
    ndr_line = chain(*ends, slash(p, full, "l"), gamma5)
    assert same(ndr, (d - 2) * ndr_line)
    return (
        declared,
        embedded,
        embedded_projection_error,
        ndr,
        projected,
        sandwich,
        split,
    )


@app.cell(hide_code=True)
def _(
    d,
    declared,
    dh,
    embedded,
    embedded_projection_error,
    evaluate,
    math,
    mo,
    ndr,
    projected,
    sandwich,
    split,
):
    def _step(title, expression, note):
        return mo.vstack(
            [mo.md(f"**{title}**"), math(expression), mo.md(note)], gap=0.4
        )

    _two_bmhv = evaluate("two_gamma5_trace_d", "bmhv")
    mo.vstack(
        [
            _step("Input: X in d dimensions", sandwich, "Three open chiral lines."),
            _step(
                "1. Split with gamma_scheme='bmhv'",
                split,
                r"Barred slashes live on `slice(d, 0, 4)`, hatted ones on "
                r"`slice(d, 4, dh)`. The result is $(2-\hat d)\bar{\not p}\gamma_5"
                r" + (6-\hat d)\hat{\not p}\gamma_5 + (12-2\hat d)\hat{\not k}\gamma_5$: "
                r"the factor $\hat d$ comes from the closed hatted part of $\gamma^a\ldots\gamma_a$.",
            ),
            _step(
                "2. bmhv_four_dimensional=[p]",
                declared,
                r"The external momentum has no hatted part: the $\hat{\not p}$ term drops.",
            ),
            _step(
                "3. Loop momentum embedded in the full space",
                embedded,
                r"$\hat k^y = \Pi^{b y} k_b$ exposes the full components of $k$ for a "
                r"$d$-dimensional tensor reduction. Rust provides this rewrite as "
                r"`BmhvSpaces::embed_in_full_space`. `simplify_algebra` absorbs $\Pi$ "
                r"and returns step 2 exactly; the physical projection refuses the "
                f"embedded form:\n\n> {embedded_projection_error}",
            ),
            _step(
                "4. bmhv_physical_projection(d, dh) (formal projection of step 2)",
                projected,
                r"Applied directly to the compact step-2 expression, the formal physical "
                r"projection drops the uncontracted hatted $\hat{\not k}$ term, turns "
                r"`slice(d, 0, 4)` into `mink(4)`, and keeps the evanescent $\hat d$: "
                r"$(2 - \hat d)\not p\gamma_5 \to 2\not p\gamma_5$ as $\hat d \to 0$. "
                r"In a genuine loop calculation, $d$-dimensional tensor reduction on step 3 "
                r"runs before discarding remaining external hatted terms.",
            ),
            mo.accordion(
                {
                    "Π collapses to the native metric": mo.vstack(
                        [
                            math(_two_bmhv),
                            mo.md(r"$\longrightarrow$"),
                            math(_two_bmhv.bmhv_physical_projection(d, dh)),
                        ]
                    ),
                    "NDR on the same input": mo.vstack(
                        [
                            math(ndr),
                            mo.md(
                                r"NDR keeps $(d-2)\not p\gamma_5 = (2+\hat d)\not p\gamma_5$. "
                                r"The two schemes agree at $d = 4$ and differ by evanescent terms."
                            ),
                        ]
                    ),
                }
            ),
        ],
        gap=1.25,
    )
    return


@app.cell(hide_code=True)
def _(
    SCHEMES,
    epsilon_contractions,
    epsilon_pair,
    kks_coefficient,
    larin_axial_reduced,
    mo,
    projected,
    restricted,
):
    # Depend on every checking cell, so the marker appears only after all pass.
    assert restricted == [11.0, 12.0, 13.0]
    assert len(epsilon_pair) == 4 and len(epsilon_contractions) == 4
    assert len(larin_axial_reduced) == 4 and callable(kks_coefficient)
    assert projected.to_expression() != 0
    mo.Html(
        '<span data-notebook-ready="idenso_gamma5_slices">'
        f"Slices, {len(SCHEMES)} gamma-five schemes and the BMHV projection "
        "checked.</span>"
    )
    return


if __name__ == "__main__":
    app.run()
