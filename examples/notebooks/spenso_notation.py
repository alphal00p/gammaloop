# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "symbolica==3.0.1",
#     "marimo==0.25.1",
#     "anywidget>=0.9,<1",
# ]
# ///

"""An executable guide to Spenso's symbolic and component notation."""

# ruff: noqa: B018, PLR1711 -- marimo uses final expressions and explicit cell returns.

import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium", app_title="Reading Spenso tensor notation")


@app.cell(hide_code=True)
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Reading Spenso tensor notation

    A tensor has **indices in specified vector spaces**, described by Spenso's
    representations. This notebook builds tensors step by step and lets each
    Spenso object render itself: every formula below is the ordinary notebook
    display of a `TensorExpression`, a `Tensor` or a scalar expression.

    In Spenso's API, a **port** is a tensor axis that can be connected to another
    tensor. Display settings change presentation only. `contract()` changes the
    symbolic notation while preserving the represented tensor, and
    `simplify_algebra()` additionally applies tensor-algebra identities.
    """)
    return


@app.cell
def _():
    import importlib
    import sys
    from types import ModuleType

    from symbolica import Expression, Print, PrintMode, S, Symbol
    from symbolica.community.tensor import (
        AUTO,
        DisplaySettings,
        Representation,
        TensorExpression,
        TensorLibrary,
        TensorName,
        as_tensor,
        chain,
        dot,
        formatted,
        trace,
    )

    return (
        AUTO,
        DisplaySettings,
        Expression,
        ModuleType,
        Print,
        PrintMode,
        Representation,
        S,
        Symbol,
        TensorExpression,
        TensorLibrary,
        TensorName,
        as_tensor,
        chain,
        dot,
        formatted,
        importlib,
        sys,
        trace,
    )


@app.cell
def _(Representation, TensorExpression, TensorName):
    lorentz = Representation.mink(4)
    spinor = Representation.bis(4)
    p = TensorName.vector("notation::p")(lorentz)
    q = TensorName.vector("notation::q")(lorentz)
    Q = TensorName.vector("notation::Q")(spinor)
    A = TensorName("notation::A")(spinor, spinor, lorentz)
    gamma = TensorExpression.dirac_gamma(4)
    return A, Q, gamma, lorentz, p, q, spinor


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 1. Vectors, family labels and sums

    `p` is a four-dimensional Minkowski vector. Unresolved, its slot shows a
    hollow square `□`; `p("mu")` assigns an abstract Lorentz index. Indexing gives
    the whole indexed vector, not a numerical component.
    """)
    return


@app.cell
def _(mo, p):
    mo.hstack([p, p("mu")], justify="start", gap=3)
    return


@app.cell
def _(p):
    p, p("mu")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    A vector **family** takes scalar arguments before its space. The `7` below is
    drawn underneath the head: it identifies a family member, while the index
    labels the tensor axis. A sum of vectors in the same space still has one axis.
    """)
    return


@app.cell
def _(TensorName, lorentz, mo, p, q):
    P = TensorName.vector("notation::P")
    assert P(7, lorentz("mu")) == P(7, lorentz)("mu")
    assert (p + q)("mu").rank == 1
    mo.hstack(
        [P(7, lorentz), P(7, lorentz("mu")), (p + q)("mu")], justify="start", gap=3
    )
    return (P,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 2. Representations, variance and open ports

    `A` has two bispinor axes and one Lorentz axis. Unresolved, each axis is a
    numbered open port; the subscripts are **axis numbers, not coordinates**.
    `AUTO` leaves an axis open for a later connection. All three have rank three.
    """)
    return


@app.cell
def _(A, AUTO, mo):
    mo.hstack([A, A("a", "b", "mu"), A("a", AUTO, "mu")], justify="start", gap=3)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Minkowski and bispinor spaces are self-dual. A space that differs from its
    dual gives its indices a **variance**: `V.dual()` lowers the index. Supplying
    a covector to an upper index produces a ket; supplying a vector to a lower
    index produces a bra. A bra/ket records the contraction, not a conjugation.
    """)
    return


@app.cell
def _(AUTO, Representation, TensorName, mo):
    V = Representation("notation::V", 3, is_self_dual=False)
    M = TensorName("notation::M")(V.dual(), V)
    v = TensorName.vector("notation::v")(V)
    w = TensorName.vector("notation::w")(V.dual())
    ket = (M(AUTO, "i") * w("i")).contract()
    bra = (v("i") * M("i", AUTO)).contract()
    assert ket.rank == bra.rank == 1
    mo.hstack([M, M("i", "j"), ket, bra], justify="start", gap=3)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. Index alphabets, graph-derived indices and scopes

    A Feynman-diagram numerator uses **indices derived from its graph**:
    `hedge(2, 1)` is index 1 on half-edge 2. By default, Spenso gives such
    indices readable letters from the representation's alphabet — Greek for
    Lorentz, Latin for bispinor. The other `index_style` values show the graph
    origin or the stored expression; `show_dimensions` adds the space sizes.
    All four displays below are the **same tensor**.
    """)
    return


@app.cell
def _(S, gamma):
    hedge = S("gammalooprs::hedge", tags=["spenso::index"])
    graph_gamma = gamma(hedge(2, 1), hedge(3, 1), hedge(4, 1))
    graph_gamma
    return graph_gamma, hedge


@app.cell
def _(DisplaySettings, graph_gamma, mo):
    mo.hstack(
        [
            graph_gamma.formatted(settings=DisplaySettings(index_style="graph")),
            graph_gamma.formatted(settings=DisplaySettings(index_style="raw")),
            graph_gamma.formatted(settings=DisplaySettings(show_dimensions=True)),
        ],
        justify="start",
        gap=3,
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    `wrap_indices(scope)` moves a copy's indices into a separate namespace, shown
    with a prime. This keeps independent copies — such as a numerator and its
    conjugate — from contracting by accident. **A prime does not mean
    conjugation.**
    """)
    return


@app.cell
def _(S, hedge, p):
    original = p(hedge(4, 1))
    copy = original.wrap_indices(S("notation::copy"))
    assert (original * copy).rank == 2
    original * copy
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 4. Scalar products, metrics and Schoonschip contractions

    Start from the indexed metric times two vectors. `contract(metrics=False)`
    keeps the metric and moves the vectors into its contracted positions;
    `to_dots()` then writes the dot product. All three are the **same scalar**.
    """)
    return


@app.cell
def _(TensorExpression, dot, lorentz, mo, p, q):
    metric_source = TensorExpression.g(lorentz("mu"), lorentz("nu")) * p("mu") * q("nu")
    metric_product = metric_source.contract(metrics=False)
    dotted = metric_product.to_dots()
    assert dotted == p * q == dot(p, q)
    mo.hstack([metric_source, metric_product, dotted], justify="start", gap=3)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Contracting a metric with a vector simply **relabels** the vector's axis:
    """)
    return


@app.cell
def _(TensorExpression, lorentz, mo, p):
    relabel_source = TensorExpression.g(lorentz("mu"), lorentz("nu")) * p("nu")
    assert relabel_source.contract() == p("mu")
    mo.hstack([relabel_source, relabel_source.contract()], justify="start", gap=3)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    **Schoonschip notation** writes a vector in the position of the index it is
    contracted with ([*FORM for Pedestrians*, §1.2.2](https://www.nikhef.nl/~form/maindir/documentation/tutorial/book.pdf#page=14)).
    Below, a spinor and a Minkowski vector are contracted into the rank-three
    tensor `A`. After `contract()` only the second bispinor axis stays free, so
    the result has **rank one**.
    """)
    return


@app.cell
def _(A, AUTO, Q, Symbol, mo, p):
    generic_source = A(1, AUTO, 1) * Q(1) * p(1) * Symbol.I
    generic_compact = generic_source.contract()
    assert generic_compact.rank == 1
    mo.hstack([generic_source, generic_compact], justify="start", gap=3)
    return generic_compact, generic_source


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The default `ports` layout keeps markers at the former index positions and
    writes the vectors in a bra/ket. `DisplaySettings.schoonschip()` puts bold
    vector heads in the index positions; `DisplaySettings.call()` writes them as
    function arguments. Three presentations of one tensor:
    """)
    return


@app.cell
def _(DisplaySettings, generic_compact, mo):
    mo.hstack(
        [
            generic_compact,
            generic_compact.formatted(settings=DisplaySettings.schoonschip()),
            generic_compact.formatted(settings=DisplaySettings.call()),
        ],
        justify="start",
        gap=3,
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 5. Dirac slashes, ordered chains and traces

    A gamma matrix contracted with a vector becomes a **slash**: a matrix with two
    open spinor ports and no Lorentz port. Contracting the spinor `Q` into its row
    leaves one open port.
    """)
    return


@app.cell
def _(AUTO, Q, Symbol, gamma, mo, p):
    slash = (gamma(AUTO, AUTO, "mu") * p("mu")).contract()
    joined = (gamma(1, AUTO, 1) * Q(1) * p(1) * Symbol.I).contract()
    assert slash.rank == 2 and joined.rank == 1
    mo.hstack(
        [gamma(AUTO, AUTO, "mu") * p("mu"), slash, joined], justify="start", gap=3
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    A repeated bispinor index connects matrices into an **ordered chain**, shown
    in square brackets; swapping the factors generally changes the tensor.
    """)
    return


@app.cell
def _(AUTO, Q, gamma, mo, p, q):
    chain_source = (
        Q("a") * gamma("a", "b", "mu") * p("mu") * gamma("b", AUTO, "nu") * q("nu")
    )
    chain_compact = chain_source.contract()
    assert chain_compact.rank == 1
    mo.hstack([chain_source, chain_compact], justify="start", gap=3)
    return chain_compact, chain_source


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Connecting both pairs of spinor indices closes the chain into a **trace**,
    which still has two free Lorentz indices: a matrix trace need not be a scalar.
    `simplify_algebra(color=False)` evaluates the Dirac identity.
    """)
    return


@app.cell
def _(gamma, mo):
    closed = (gamma("a", "b", "mu") * gamma("b", "a", "nu")).contract()
    evaluated = closed.simplify_algebra(color=False)
    assert closed.rank == evaluated.rank == 2
    mo.hstack([closed, evaluated], justify="start", gap=3)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 6. Color algebra and scalar invariants

    Casimirs and Dynkin indices are **scalars**, not tensors with hidden indices.
    The quadratic ones use the familiar compact names:
    """)
    return


@app.cell
def _(Representation):
    fundamental = Representation.cof(3)
    adjoint = Representation.coad(8)
    color_factor = (
        fundamental.casimir() + adjoint.casimir() + fundamental.dynkin_index()
    )
    color_factor
    return (color_factor,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    `invariant_style="explicit"` writes the degree and representation;
    `show_dimensions=True` also identifies the representation size. Neither
    replaces the symbol by its numerical value.
    """)
    return


@app.cell
def _(DisplaySettings, color_factor, formatted, mo):
    mo.vstack(
        [
            formatted(
                color_factor, settings=DisplaySettings(invariant_style="explicit")
            ),
            formatted(color_factor, settings=DisplaySettings(show_dimensions=True)),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 7. Concrete components and tensor views

    `to_tensor()` turns a symbolic tensor into components. Indexing it with
    numbers selects one component: its **zero-based coordinates** appear as
    superscripts, or in brackets with `component_style="array"`. The scalar
    arguments `x` and `7` stay in parentheses.
    """)
    return


@app.cell
def _(DisplaySettings, Expression, Representation, S, TensorName, formatted, mo):
    component_tensor = TensorName("notation::C")(
        S("notation::x"), 7, Representation.euc(2), Representation.euc(3)
    ).to_tensor()
    component = component_tensor[0, 1]
    assert isinstance(component, Expression)
    mo.hstack(
        [
            formatted(component),
            formatted(component, settings=DisplaySettings(component_style="array")),
        ],
        justify="start",
        gap=3,
    )
    return component, component_tensor


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    The tensor itself opens in an interactive explorer. Its memory grid colours
    each stored component by payload size in bytes; the Matrix toggle shows the
    component expressions. A missing sparse entry is an implicit zero.
    """)
    return


@app.cell
def _(component_tensor):
    component_tensor
    return


@app.cell
def _(DisplaySettings, component_tensor):
    component_tensor.formatted(settings=DisplaySettings(tensor_view="matrix"))
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 8. Your own notation

    `print=` customizes a head. A **mapping** with LaTeX and Typst source is
    enough: Symbolica derives the MathML for standard accents and styles itself.
    Spenso still adds the arguments and indices. The arrow and bar are chosen
    names, not operations.
    """)
    return


@app.cell
def _(TensorName, lorentz, mo, spinor):
    v_arrow = TensorName.vector(
        "notation::v_arrow", print={"latex": r"\vec{v}", "typst": "arrow(v)"}
    )(lorentz)
    J_bar = TensorName(
        "notation::J_bar", print={"latex": r"\bar{J}", "typst": "macron(J)"}
    )(spinor)
    assert "<mover" in v_arrow("mu").to_html() and "<mover" in J_bar("a").to_html()
    mo.hstack([v_arrow("mu"), J_bar("a")], justify="start", gap=3)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    A **`Print` template** describes the complete layout once for every output
    format. `Print.arg(i)` stands for the call's arguments.
    """)
    return


@app.cell
def _(Print, S, mo):
    x, y, z = S("notation::x", "notation::y", "notation::z")
    W = S(
        "notation::W",
        print=Print.text("W", style="calligraphic").subscript(Print.arg(0)),
    )
    star = S("notation::star", print=Print.infix("⋆"))
    braket = S(
        "notation::braket",
        print=Print.fenced("⟨", Print.sequence([Print.arg(0), "|", Print.arg(1)]), "⟩"),
    )
    mo.hstack([W(3), star(x, y + z) ** 2, braket(x, y)], justify="start", gap=3)
    return x, y


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    A **callable** `(expr, ctx)` decides per occurrence and may return `None` for
    the ordinary notation. Here `ctx.has_role("spenso::trace")` drops the hat
    inside a trace, where the operator meaning is already clear.

    Two details keep this robust: `is_exact` declines for `format_plain()`, so
    the native text still parses; and `once` keeps the first printer when the cell
    re-runs, because a symbol's printer cannot be replaced within a kernel.
    """)
    return


@app.cell
def _(ModuleType, Print, PrintMode, TensorName, spinor, sys):
    _kept = sys.modules.setdefault("_spenso_notation_printers", ModuleType("kept"))

    def once(name, build):
        """Build a value once per kernel, also when this cell runs again."""
        if not hasattr(_kept, name):
            setattr(_kept, name, build())
        return getattr(_kept, name)

    def is_exact(ctx):
        """Whether the text is meant for a parser, as in `format_plain()`."""
        return ctx.mode == PrintMode.Symbolica and "spenso" not in ctx.custom_print_mode

    def operator_print(expr, ctx):
        if is_exact(ctx):
            return None
        name = Print.text("M")
        return name if ctx.has_role("spenso::trace") else name.hat()

    operator_M = once(
        "operator_M",
        lambda: TensorName("notation::operator_M", print=operator_print)(
            spinor, spinor
        ),
    )
    return (operator_M,)


@app.cell
def _(AUTO, chain, mo, operator_M, spinor, trace):
    alone = operator_M("a", "b")
    in_chain = chain(
        spinor("a"), spinor("b"), operator_M(AUTO, AUTO), operator_M(AUTO, AUTO)
    )
    in_trace = trace(spinor, operator_M(AUTO, AUTO), operator_M(AUTO, AUTO))
    mo.hstack([alone, in_chain, in_trace], justify="start", gap=3)
    return alone, in_chain, in_trace


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 9. Port order per occurrence, and paging

    Each occurrence keeps its own port order, so the two factors below show their
    Euclidean and Lorentz indices in opposite orders.
    """)
    return


@app.cell
def _(Representation, TensorName):
    euc = Representation.euc(3)
    mink = Representation.mink(4)
    mixed_M = TensorName("notation::mixed_M")
    mixed_M(euc("i"), mink("mu")) * mixed_M(mink("nu"), euc("j"))
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Large expressions need no special handling: evaluating a sum of 80 terms
    displays Symbolica's paged viewer automatically. Click `⋯` to expand an
    omitted part and use the arrows to change page.
    """)
    return


@app.cell
def _(P, S, lorentz):
    c = S("notation::c", is_scalar=True)
    long_sum = sum(c(i) * P(i, lorentz("mu")) for i in range(1, 81))
    long_sum
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 10. Playground: display settings and output formats

    Pick an example and change the settings. The rendered math follows every
    control. LaTeX, Typst and plain text are flat source formats with only the
    `ports` layout, so they ignore `tensor_layout`; `format_plain()` is the
    native, parseable text and never changes.
    """)
    return


@app.cell
def _(
    as_tensor,
    chain_compact,
    color_factor,
    component,
    generic_compact,
    graph_gamma,
    mo,
):
    examples = {
        "Contracted tensor": generic_compact,
        "Graph-indexed gamma": graph_gamma,
        "Dirac chain": chain_compact,
        "Color invariant": as_tensor(color_factor),
        "Concrete component": as_tensor(component),
    }
    example = mo.ui.dropdown(list(examples), value="Contracted tensor", label="Example")
    tensor_layout = mo.ui.dropdown(
        ["ports", "schoonschip", "call"], value="ports", label="tensor_layout"
    )
    index_style = mo.ui.dropdown(
        ["alphabet", "graph", "raw"], value="alphabet", label="index_style"
    )
    invariant_style = mo.ui.dropdown(
        ["compact", "explicit"], value="compact", label="invariant_style"
    )
    component_style = mo.ui.dropdown(
        ["superscript", "array"], value="superscript", label="component_style"
    )
    show_dimensions = mo.ui.switch(value=False, label="show_dimensions")
    parentheses = mo.ui.switch(value=True, label="parentheses")
    commas = mo.ui.dropdown(
        {"follow layout": None, "True": True, "False": False},
        value="follow layout",
        label="commas",
    )
    mo.hstack(
        [
            example,
            tensor_layout,
            index_style,
            invariant_style,
            component_style,
            commas,
            show_dimensions,
            parentheses,
        ],
        justify="start",
        wrap=True,
    )
    return (
        commas,
        component_style,
        example,
        examples,
        index_style,
        invariant_style,
        parentheses,
        show_dimensions,
        tensor_layout,
    )


@app.cell
def _(
    DisplaySettings,
    commas,
    component_style,
    index_style,
    invariant_style,
    parentheses,
    show_dimensions,
    tensor_layout,
):
    def display_settings(layout):
        return DisplaySettings(
            tensor_layout=layout,
            index_style=index_style.value,
            invariant_style=invariant_style.value,
            component_style=component_style.value,
            show_dimensions=show_dimensions.value,
            parentheses=parentheses.value,
            commas=commas.value,
        )

    settings = display_settings(tensor_layout.value)
    source_settings = display_settings("ports")
    return settings, source_settings


@app.cell
def _(example, examples, mo, settings, source_settings):
    selected = examples[example.value]
    mo.vstack(
        [
            selected.formatted(settings=settings),
            mo.md(
                f"""
    ```latex
    {selected.to_latex(settings=source_settings)}
    ```
    ```typst
    {selected.to_typst(settings=source_settings)}
    ```
    ```text
    {selected.format_tensor(settings=source_settings)}
    {selected.format_plain()}
    ```
    """
            ),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 11. FeynKit notation

    FeynKit is optional: the Spenso-only web build does not include it. When it
    is installed, its model parameters carry their own labels and render natively.
    """)
    return


@app.cell
def _(importlib, mo):
    # The combined Symbolica host installs FeynKit as `hepkit`.
    feynkit = None
    for _name in ("symbolica.community.hepkit", "symbolica.community.feynkit"):
        try:
            feynkit = importlib.import_module(_name)
            break
        except ModuleNotFoundError as _error:
            # An installed FeynKit that fails to import is an error, not an absence.
            if _error.name != _name:
                raise
    mo.md(
        f"Using `{feynkit.__name__}`."
        if feynkit
        else "*FeynKit is not installed here, so this section is skipped.*"
    )
    return (feynkit,)


@app.cell
def _(feynkit, mo):
    if feynkit:
        sm = feynkit.Model.standard_model()
        aS, MZ = sm.parameter("aS"), sm.parameter("MZ")
        _view = mo.vstack(
            [
                mo.hstack([aS, MZ], justify="start", gap=3, wrap=True),
                aS.symbol * MZ.symbol**2,
            ]
        )
    else:
        _view = None
    _view
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 12. Contraction changes notation, not components

    The final check evaluates the generic tensor and the Dirac chain before and
    after `contract()`: every component agrees. It also confirms that scalar
    multiplication keeps the `TensorExpression` type in both orders, that native
    text round-trips through the parser, and where the custom printer draws hats.
    """)
    return


@app.cell
def _(
    Expression,
    Symbol,
    TensorExpression,
    TensorLibrary,
    alone,
    chain_compact,
    chain_source,
    gamma,
    generic_compact,
    generic_source,
    in_chain,
    in_trace,
    mo,
    x,
    y,
):
    _library = TensorLibrary.hep_lib_atom()
    for _source, _compact in (
        (generic_source, generic_compact),
        (chain_source, chain_compact),
    ):
        _before = _source.to_tensor(library=_library)
        _after = _compact.to_tensor(library=_library)
        assert _before.shape == _after.shape
        for _a, _b in zip(_before, _after, strict=True):
            assert isinstance(_a, Expression) and isinstance(_b, Expression)
            assert (_a - _b).expand() == 0
    assert isinstance(Symbol.I * gamma, TensorExpression)
    assert isinstance(gamma * Symbol.I, TensorExpression)
    for _value in (generic_compact, chain_compact, alone, (x + y) ** 2):
        _expression = (
            _value.to_expression() if isinstance(_value, TensorExpression) else _value
        )
        assert Expression.parse(_expression.to_canonical_string()) == _expression
    assert Expression.parse(alone.format_plain()) == alone.to_expression()
    for _value, _hats in ((alone, 1), (in_chain, 2), (in_trace, 0)):
        assert _value.to_latex().count(r"\hat{M}") == _hats
    notation_verified = True
    mo.md(
        "**Verified:** matching components, tensor types, round-trips and printer roles."
    )
    return (notation_verified,)


@app.cell(hide_code=True)
def _(mo, notation_verified):
    assert notation_verified
    mo.Html(
        '<span data-notebook-ready="spenso_notation">Example computations completed.</span>'
    )
    return


if __name__ == "__main__":
    app.run()
