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
app = marimo.App(
    width="medium",
    app_title="FeynKit: Amplitudes and squared matrix elements",
)


@app.cell(hide_code=True)
def _():
    # documentation: setup-only
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Amplitudes and squared matrix elements

    This notebook follows one calculation past the point where most examples
    stop. Tree-level QED $e^-e^+ \to \mu^-\mu^+$ goes from a one-call
    amplitude to the unpolarized squared matrix element with full lepton masses, its
    massless limit, the angular distribution and the total cross section.
    A one-loop QCD gluon self-energy then shows how Python predicates select
    the gauge-boson and quark-loop contributions while they are generated.
    """)
    return


@app.cell
def _():
    import symbolica.community.hepkit as hep
    from symbolica import E, Expression, S
    from symbolica.community.tensor import TensorExpression

    return E, Expression, S, TensorExpression, hep


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## The tree-level amplitude in one call

    `Model.qed(fermions=["e-", "mu-"])` keeps the photon, the electron and the
    muon of the Standard Model with their parameters. Lepton masses stay
    symbolic. Without a $Z$ boson the process has a single $s$-channel photon
    exchange.
    """)
    return


@app.cell
def _(hep):
    qed = hep.Model.qed(fermions=["e-", "mu-"])
    annihilation = qed.process(["e-", "e+"], ["mu-", "mu+"])
    annihilation
    return annihilation, qed


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Each `Process` method is named after what it returns.
    `process.amplitude(loops=0)` generates the diagrams and adds them
    coherently into an `Amplitude`, including each diagram's overall factor and
    propagators. The external spinors remain open spin ports, one per leg, and
    named couplings are expanded into the elementary charge. Use
    `process.generate_diagrams(loops=0)` instead to keep the individual
    diagrams.
    """)
    return


@app.cell
def _(annihilation):
    amplitude = annihilation.amplitude(loops=0)
    amplitude
    return (amplitude,)


@app.cell
def _(amplitude):
    amplitude.expression()
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Square, sum and average the spins

    `squared()` multiplies the amplitude by its conjugate with separate ket and
    bra indices. `sum_spins(average_initial=True)` closes every spin port with
    its completeness relation and divides by the four incoming spin states;
    `sum_colors()` closes the (trivial) lepton color slots. No flux, phase
    space or identical-particle factor is implied.
    """)
    return


@app.cell
def _(amplitude):
    unpolarized = amplitude.squared().sum_spins(average_initial=True).sum_colors()
    unpolarized
    return (unpolarized,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Dirac traces and Lorentz contractions

    Idenso evaluates the two Dirac traces and Spenso contracts the Lorentz
    indices, leaving scalar products of the external momenta $P_i$.
    """)
    return


@app.cell
def _(unpolarized):
    dots = (
        unpolarized.expression()
        .simplify_algebra(gamma=True, epsilon=True)
        .contract(collect_chains=False, collect_traces=False)
        .to_dots()
    )
    dots
    return (dots,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Mandelstam invariants

    `Kinematics.mandelstam` maps every scalar product of the four external
    momenta to $s=(p_1+p_2)^2$, $t=(p_1-p_3)^2$ and $u=(p_1-p_4)^2$, with the
    on-shell masses $m_e$ and $m_\mu$. Each `AmplitudeLeg` supplies its
    momentum and particle, so the same lines work for any $2\to2$ process.
    """)
    return


@app.cell
def _(S, amplitude, dots, hep):
    s = S("s", is_positive=True)
    t, u = S("t", "u")
    momenta = [leg.momentum for leg in amplitude.legs]
    kinematics = hep.Kinematics.mandelstam(
        momenta, [leg.particle.mass**2 for leg in amplitude.legs], [s, t, u]
    )
    matrix_element = kinematics.apply(dots.to_expression())
    matrix_element
    return matrix_element, momenta, s, t, u


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Compare with the textbook result

    The generated result agrees with the unpolarized
    $\overline{|\mathcal{M}|^2}$ for massive leptons, checked exactly after
    eliminating $u = 2m_e^2 + 2m_\mu^2 - s - t$:
    """)
    return


@app.cell
def _(matrix_element, qed, s, t, u):
    e = -qed.particle("e-").electric_charge
    m_e = qed.particle("e-").mass
    m_mu = qed.particle("mu-").mass
    textbook = (
        2
        * e**4
        / s**2
        * (
            (t - m_e**2 - m_mu**2) ** 2
            + (u - m_e**2 - m_mu**2) ** 2
            + 2 * s * (m_e**2 + m_mu**2)
        )
    )
    _difference = (matrix_element - textbook).replace(
        u, 2 * m_e**2 + 2 * m_mu**2 - s - t
    )
    assert _difference.together() == 0
    textbook
    return e, m_e, m_mu


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    At high energy the masses drop out and the familiar
    $2e^4(t^2+u^2)/s^2$ remains. Dividing by $e^4$ leaves a rational
    function of the invariants alone.
    """)
    return


@app.cell
def _(E, e, m_e, m_mu, matrix_element):
    massless = (
        matrix_element.replace(m_e, E("0")).replace(m_mu, E("0")) / e**4
    ).together()
    massless
    return (massless,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Angular distribution

    In the centre-of-mass frame $t = -s(1-\cos\theta)/2$ and
    $u = -s(1+\cos\theta)/2$. The flux $2s$ and the two-body phase-space
    measure $1/(32\pi^2)$ per unit solid angle come from the same massless
    kinematics. With $e^2 = 4\pi\alpha$ this gives
    $d\sigma/d\Omega = \alpha^2(1+\cos^2\theta)/(4s)$.
    """)
    return


@app.cell
def _(E, Expression, S, hep, massless, momenta, s, t, u):
    alpha, cos_theta = S("alpha", "cos_theta")
    pi = Expression.PI
    _massless_kinematics = hep.Kinematics.mandelstam(momenta, [E("0")] * 4, [s, t, u])
    _flux = _massless_kinematics.flux(momenta[0], momenta[1])
    _measure = _massless_kinematics.two_body_phase_space(momenta[2], momenta[3])
    _angular = (
        massless.replace(t, -s * (1 - cos_theta) / 2).replace(
            u, -s * (1 + cos_theta) / 2
        )
        * (4 * pi * alpha) ** 2
    )
    differential = (_angular * _measure / _flux).expand()
    assert (differential - alpha**2 * (1 + cos_theta**2) / (4 * s)).together() == 0
    differential
    return cos_theta, differential, pi


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Total cross section

    Integrating over $\cos\theta \in [-1, 1]$ and the azimuth gives the
    point-like QED cross section $\sigma = 4\pi\alpha^2/(3s)$. Symbolica
    performs the polynomial integral.
    """)
    return


@app.cell
def _(E, cos_theta, differential, pi):
    _primitive = differential.to_polynomial().integrate(cos_theta).to_expression()
    total_cross_section = (
        2
        * pi
        * (
            _primitive.replace(cos_theta, E("1"))
            - _primitive.replace(cos_theta, E("-1"))
        )
    ).together()
    total_cross_section
    return (total_cross_section,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # One loop: filter contributions while generating

    The one-loop gluon self-energy in QCD with one massless quark flavor has
    gluon, ghost and quark loops. `Model.qcd(quarks=["d"], massless=["d"])`
    keeps the down quark as the only, massless, flavor; `one_pi=True` keeps the
    one-particle-irreducible diagrams, and `snails="massless"` also drops the
    scaleless four-gluon snail.
    """)
    return


@app.cell
def _(hep):
    qcd = hep.Model.qcd(quarks=["d"], massless=["d"])
    gluon_propagator = qcd.process(["g"], ["g"])
    all_contributions = gluon_propagator.generate_diagrams(
        loops=1, one_pi=True, snails="massless", name_prefix="D"
    )
    all_contributions
    return all_contributions, gluon_propagator, qcd


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Prune the gauge sector

    To filter while generating, describe the same selection as a lazy request.
    `process.amplitude_request(loops=1)` does no work; each fluent refinement
    such as `.one_pi()` or `.snails("massless")` returns a new request. On
    it, `@request.prune_dressings` registers a predicate on partial particle
    assignments. It must stay `False` for every refinement of a rejected
    state, so it suits conditions of the form "contains no quark": once a quark
    is assigned, every completion still contains it. Rejected states are
    dropped before any numerator is built. `request.generate_diagrams(...)`
    then returns the filtered `FeynmanDiagramSet`.
    """)
    return


@app.cell
def _(gluon_propagator):
    gauge_request = (
        gluon_propagator.amplitude_request(loops=1).one_pi().snails("massless")
    )

    @gauge_request.prune_dressings
    def no_quarks(view):
        return all(
            not 1 <= abs(stub.data.pdg_code) <= 6
            for _, _, stub in view.edges()
            if stub is not None
        )

    gauge_loops = gauge_request.generate_diagrams(name_prefix="D")
    gauge_loops
    return (gauge_loops,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Select the quark loop

    "Contains a quark" is not hereditary: a partial assignment without a quark
    can still acquire one. Such conditions belong in `@request.select`, which
    sees only complete diagrams. Together the two filters partition the
    unfiltered set.
    """)
    return


@app.cell
def _(gluon_propagator):
    quark_request = (
        gluon_propagator.amplitude_request(loops=1).one_pi().snails("massless")
    )

    @quark_request.select
    def has_quark(view):
        return any(
            stub is not None and 1 <= abs(stub.data.pdg_code) <= 6
            for _, _, stub in view.edges()
        )

    quark_loops = quark_request.generate_diagrams(name_prefix="D")
    quark_loops
    return (quark_loops,)


@app.cell
def _(all_contributions, gauge_loops, quark_loops):
    assert len(gauge_loops) + len(quark_loops) == len(all_contributions)
    {
        "all contributions": len(all_contributions),
        "gluon and ghost loops": len(gauge_loops),
        "quark loops": len(quark_loops),
    }
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Project and reduce the numerators

    Contract the open gluon ports with $g_{\mu\nu}\delta_{ab}/8$, promote the
    Lorentz slots to dimension $D$, and let Idenso evaluate the color algebra,
    the Dirac trace and the Lorentz contractions. The function keeps each
    diagram's overall factor and expands its couplings.
    """)
    return


@app.cell
def _(S, TensorExpression, qcd):
    def project_and_reduce(diagram):
        _weighted = qcd.expand_couplings(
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

    return (project_and_reduce,)


@app.cell
def _(project_and_reduce, quark_loops):
    project_and_reduce(quark_loops[0])
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Select a gluon or ghost loop in the explorer to reduce its numerator in
    the same way.
    """)
    return


@app.cell
def _(gauge_loops):
    gauge_explorer = gauge_loops.widget(selected=0)
    gauge_explorer
    return (gauge_explorer,)


@app.cell
def _(gauge_explorer, mo, project_and_reduce):
    mo.stop(
        gauge_explorer.value is None,
        mo.md("Select a diagram in the explorer above to reduce its numerator."),
    )
    project_and_reduce(gauge_explorer.value)
    return


@app.cell(hide_code=True)
def _(gauge_loops, mo, quark_loops, total_cross_section):
    mo.Html(
        f'<p data-notebook-ready="06_amplitudes_and_squared_matrix_elements_marimo">'
        f"Derived the QED total cross section ({total_cross_section}) and split the one-loop "
        f"gluon self-energy into {len(gauge_loops)} gauge-sector and {len(quark_loops)} quark-loop diagrams.</p>"
    )
    return


if __name__ == "__main__":
    app.run()
