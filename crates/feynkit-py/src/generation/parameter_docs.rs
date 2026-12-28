//! Shared numpydoc `Parameters` entries of the diagram-generation methods.
//!
//! `Process.amplitude_request`, `Process.generate_diagrams`, `Process.amplitude`, their
//! cross-section counterparts and the request methods that apply the Feynman rules accept the
//! same keywords. Every keyword is documented once here, and each docstring composes the
//! entries with `concat!`, so the runtime docstrings and the typed stubs cannot drift apart.
//!
//! Each entry is a `name : type` line followed by its indented description, without a trailing
//! newline; the composing macros join entries with `"\n"`. `pyo3-stub-gen` reads only literal
//! `#[doc]` attributes, so a method documented by these macros skips the derived stub and
//! registers its typed stub, with the same docstring, through the macros of `overloads.rs`.

// Request keywords.

macro_rules! amplitude_loops_parameter_doc {
    () => {
        r#"loops : Loops | int | tuple[int, int]
    Loop order of the amplitude diagrams: an int such as ``1`` asks for exactly that many
    loops, and an inclusive ``(minimum, maximum)`` pair such as ``(0, 1)`` for trees and
    one-loop diagrams together. Both mean ``Loops.total(...)``; an explicit ``Loops`` must
    count total loops."#
    };
}

macro_rules! forward_loops_parameter_doc {
    () => {
        r#"loops : Loops | int | tuple[int, int]
    Loop order of the forward-scattering graphs, which glue each amplitude to a complex
    conjugate amplitude along the cut: a tree-level two-particle final state already gives
    a one-loop forward graph. An int asks for exactly that many loops and an inclusive
    ``(minimum, maximum)`` pair for a range; both mean ``Loops.forward(...)``, and an
    explicit ``Loops`` must be forward."#
    };
}

macro_rules! amplitude_orders_parameter_doc {
    () => {
        r#"orders : Orders | Mapping[str, Range | int | tuple[int, int | None]] or None, optional
    Coupling-order constraints on each diagram, keyed by the coupling-order names of the
    model such as ``"QCD"`` or ``"QED"``: the powers of the vertex couplings of a diagram
    add up and must lie in the given range. In a mapping such as ``{"QED": 2}``, an int is
    an exact power and a pair an inclusive ``(minimum, maximum)`` range, with None for no
    maximum; a mapping constrains plain orders exactly as ``Orders(plain=...)``. Pass an
    ``Orders`` to constrain squared orders of interfering amplitude pairs as well. None
    imposes no constraint."#
    };
}

macro_rules! cross_section_orders_parameter_doc {
    () => {
        r#"orders : Orders | Mapping[str, Range | int | tuple[int, int | None]] or None, optional
    Coupling-order constraints, keyed by the coupling-order names of the model such as
    ``"QCD"`` or ``"QED"``. In a mapping such as ``{"QED": 2}``, an int is an exact power
    and a pair an inclusive ``(minimum, maximum)`` range, with None for no maximum; a
    mapping constrains plain orders exactly as ``Orders(plain=...)``. Pass an ``Orders``
    for squared orders of the interfering amplitude pairs and for the perturbative
    expansion powers that resolve the content of each cut. None imposes no constraint."#
    };
}

macro_rules! restrict_parameters_doc {
    () => {
        r#"restrict : Restrict or None, optional
    Particle and vertex restrictions, ``Restrict(...)`` with the four clauses below,
    checked against the model. None restricts nothing. Mutually exclusive with the four
    restriction keywords below, which build the same ``Restrict`` inline.
only_particles : sequence[Particle | ParticleSelector | str | int] or None, optional
    Inline ``Restrict`` clause: the particle species, given as particles, selectors,
    names or PDG codes, that the diagrams may contain; antiparticles are included. Only
    vertex rules whose particles all belong to this set are used, so the external
    particles must be listed too. An empty list allows no particle.
exclude_particles : sequence[Particle | ParticleSelector | str | int] or None, optional
    Inline ``Restrict`` clause: particle species, with their antiparticles, that no
    diagram may contain. Every vertex rule involving one is dropped, so the species
    appears neither as a propagator nor at a vertex; excluding an external particle leaves
    no diagram.
only_vertices : sequence[VertexRule | str] or None, optional
    Inline ``Restrict`` clause: the vertex rules, given as ``VertexRule`` records or model
    rule names, that the diagrams may use; every other interaction is dropped. An empty
    list allows no vertex.
exclude_vertices : sequence[VertexRule | str] or None, optional
    Inline ``Restrict`` clause: vertex rules, given as ``VertexRule`` records or model
    rule names, that no diagram may use."#
    };
}

macro_rules! inline_topology_start_doc {
    () => {
        r#"None, the default, uses ``TopologyRules()`` unless the inline topology keywords
    below are given: it vetoes no insertion, but its ``zero_flow_edges=False`` excludes
    zero-momentum bridges such as tadpole stems, and with them the tadpoles hanging from
    them, unless enabled. Mutually exclusive with those keywords, which build the rules inline: they start from
    ``TopologyRules.qgraf(qgraf)``, from ``TopologyRules.amputated()`` for
    ``amputated=True``, or from ``TopologyRules()``, and each given field keyword
    overrides its field of that start."#
    };
}

macro_rules! amplitude_topology_parameter_doc {
    () => {
        concat!(
            r#"topology : TopologyRules or None, optional
    Complete topology rules, such as ``TopologyRules.one_pi()`` or
    ``TopologyRules.amputated()``. "#,
            inline_topology_start_doc!()
        )
    };
}

macro_rules! cross_section_topology_parameter_doc {
    () => {
        concat!(
            r#"topology : TopologyRules or None, optional
    Complete topology rules for the forward-scattering graphs, such as
    ``TopologyRules.amputated()``. "#,
            inline_topology_start_doc!()
        )
    };
}

macro_rules! one_pi_parameter_doc {
    () => {
        r#"one_pi : bool | 'loops' or None, optional
    Inline topology field for one-particle irreducibility (1PI): a 1PI diagram has no
    bridge, an internal propagator whose removal disconnects it. True keeps only 1PI
    diagrams at every loop order, which removes tree-level exchanges, self-energy and other
    loop insertions on external legs and tadpoles hanging from a bridge. ``"loops"`` keeps
    every tree diagram and requires 1PI from one loop on, for intervals such as
    ``loops=(0, 1)``. False imposes no 1PI cut, keeping any number of bridges. Equivalent to
    ``bridges="one_pi"`` or ``bridges="one_pi_in_loops"``; mutually exclusive with bridges
    and qgraf."#
    };
}

macro_rules! amputated_parameter_doc {
    () => {
        r#"amputated : bool or None, optional
    Inline topology preset for amputated Green's functions: True starts from
    ``TopologyRules.amputated()``, which vetoes self-energy insertions on external legs,
    tadpoles and snails of every mass (``"all"``) but keeps one-particle-reducible
    diagrams such as tree-level exchanges; False starts from ``TopologyRules()`` (where
    ``zero_flow_edges=False`` still drops tadpole stems unless enabled). Field keywords
    such as ``snails="massive"`` override the preset;
    mutually exclusive with qgraf."#
    };
}

macro_rules! qgraf_option_values_doc {
    () => {
        r#"QGRAF ``options`` keywords, one string or a sequence, as in
    ``TopologyRules.qgraf``: ``"onepi"`` requires one-particle-irreducible diagrams,
    ``"onshell"`` vetoes every loop insertion on an external leg (``leg_insertions``),
    ``"notadpole"`` vetoes tadpoles, and ``"nosnail"`` vetoes snails and, since QGRAF
    counts a tadpole as a snail at the end of its stem, tadpoles too. The options commute.
    Other QGRAF options, such as ``"nosigma"``, ``"floop"`` or ``"topol"``, raise
    ValueError. Field keywords such as ``self_loops=`` override the preset"#
    };
}

macro_rules! amplitude_qgraf_parameter_doc {
    () => {
        concat!(
            r#"qgraf : str | sequence[str] or None, optional
    Inline topology preset: "#,
            qgraf_option_values_doc!(),
            "; mutually exclusive with one_pi, amputated and bridges."
        )
    };
}

macro_rules! cross_section_qgraf_parameter_doc {
    () => {
        concat!(
            r#"qgraf : str | sequence[str] or None, optional
    Inline topology preset: "#,
            qgraf_option_values_doc!(),
            "; mutually exclusive with amputated and bridges."
        )
    };
}

macro_rules! bridges_values_doc {
    () => {
        r#"how many bridges a diagram may contain, a bridge being
    an internal propagator whose removal disconnects the diagram; dangling external legs
    never count. ``"any"`` allows any number, ``"one_pi"`` none, giving 1PI diagrams,
    ``"one_pi_in_loops"`` none from one loop on while tree diagrams stay unrestricted, and
    an int ``n`` at most ``n``, as ``Bridges.at_most(n)``. None keeps the policy of the
    start, any number by default"#
    };
}

macro_rules! amplitude_bridges_parameter_doc {
    () => {
        concat!(
            r#"bridges : Bridges | 'any' | 'one_pi' | 'one_pi_in_loops' | int or None, optional
    Inline topology field: "#,
            bridges_values_doc!(),
            ". Mutually exclusive with one_pi and qgraf."
        )
    };
}

macro_rules! cross_section_bridges_parameter_doc {
    () => {
        concat!(
            r#"bridges : Bridges | 'any' | 'one_pi' | 'one_pi_in_loops' | int or None, optional
    Inline topology field for the forward-scattering graphs: "#,
            bridges_values_doc!(),
            r#". The forward graph of a two-particle final state has physical s-channel
    bridges, which ``"one_pi_in_loops"`` can remove too; keep ``"any"`` or an explicit
    bound for unrestricted cross sections. Mutually exclusive with qgraf."#
        )
    };
}

macro_rules! veto_values_doc {
    ($subject:literal) => {
        concat!(
            r#"``"massless"`` vetoes "#,
            $subject,
            r#" on massless lines, ``"massive"`` those on massive lines, ``"all"``
    both, and ``"none"`` neither"#
        )
    };
}

macro_rules! topology_field_parameters_doc {
    () => {
        concat!(
            r#"self_loops : bool or None, optional
    Inline topology field: whether a propagator may start and end at the same vertex, a
    one-edge loop such as the snail of a quartic vertex. None keeps the value of the
    start, True by default.
zero_flow_edges : bool or None, optional
    Inline topology field: whether a diagram may contain bridges that carry identically
    zero momentum because no external leg lies beyond them, such as the stem of a tadpole
    or a bridge of a vacuum diagram. None keeps the value of the start, False by default,
    so these bridges and the tadpoles hanging from them are absent unless enabled; QGRAF
    keeps them.
max_vertices : int or None, optional
    Inline topology field: the largest number of internal interaction vertices a diagram
    may have. Models with one- or two-point vertex rules, such as mass insertions, need a
    bound to keep the search finite. None keeps the bound of the start, none by default.
self_energies : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    Inline topology field: veto of self-energy insertions on external legs, as GammaLoop's
    ``--filter-selfenergies``: a loop correction that an internal bridge cuts off together
    with exactly one external leg and whose loop carries that leg's momentum. An insertion
    has the mass of its leg: "#,
            veto_values_doc!("insertions"),
            r#". In a two-point function both legs need the vetoed mass. Snails and
    tadpoles on a leg carry no leg momentum and are left to snails and tadpoles. None
    keeps the veto of the start.
leg_insertions : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    Inline topology field: veto of every loop insertion on an external leg, as QGRAF's
    ``onshell``: an internal bridge that cuts off exactly one external leg together with
    at least one loop of any kind. Besides the self-energy insertions this covers the
    snails and tadpoles cut off with that leg, but not a snail at a vertex holding two
    legs or a tadpole on a propagator between legs. An insertion has the mass of its leg:
    "#,
            veto_values_doc!("insertions"),
            r#". None keeps the veto of the start.
tadpoles : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    Inline topology field: veto of tadpoles, loops that carry no external momentum and
    hang from the momentum-carrying rest of the diagram through bridges. A tadpole has
    the mass of the lines it is attached to, massive if any of them is massive: "#,
            veto_values_doc!("tadpoles"),
            r#". Tadpoles hanging from a zero-momentum bridge exist only with
    ``zero_flow_edges=True``, and the loops of a vacuum diagram count as a tadpole on a
    massive line. None keeps the veto of the start.
snails : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    Inline topology field: veto of snails, loops that carry no external momentum and
    touch the momentum-carrying rest of the diagram, or another such loop, at a single
    vertex, such as a self-loop at a quartic vertex. A snail has the mass of the lines at
    that vertex, massive if any of them is massive: "#,
            veto_values_doc!("snails"),
            r#". None keeps the veto of the start.
fermion_loops : Range | int | tuple[int, int | None] or None, optional
    Inline topology field: the allowed number of closed fermion loops, fermion lines that
    close on themselves and each contribute a factor of -1 and a spinor trace; ghost loops
    do not count. An int is an exact count and a pair an inclusive ``(minimum, maximum)``
    range, with None for no maximum, so ``fermion_loops=0`` keeps only diagrams without
    closed fermion loops. None keeps the range of the start, unrestricted by default.
factorized_loops : Range | int | tuple[int, int | None] or None, optional
    Inline topology field: the allowed number of factorized loops, the loop blocks
    (biconnected components containing a cycle) through which the momentum of at most one
    external leg flows: vacuum bubbles, snails, tadpoles and self-energy insertions on
    external legs, but not a propagator correction between two groups of legs. An int is
    an exact count and a pair an inclusive ``(minimum, maximum)`` range, with None for no
    maximum. None keeps the range of the start, unrestricted by default."#
        )
    };
}

macro_rules! cuts_parameter_doc {
    () => {
        r#"cuts : Cuts or None, optional
    Constraints on the physical cuts that split each forward-scattering graph into an
    amplitude and a complex conjugate amplitude: the loops and coupling orders of each cut
    amplitude, the numbers of blobs and spectators, sewn tadpoles and left-right
    symmetrization. None keeps every physical cut, as ``Cuts()`` with unrestricted blobs
    and no spectator cuts."#
    };
}

macro_rules! amplitude_symmetrize_parameter_doc {
    () => {
        r#"symmetrize : Symmetrize or None, optional
    External-leg symmetrization, such as ``Symmetrize.INITIAL | Symmetrize.FINAL``:
    external legs of one species in a symmetrized state become interchangeable, so
    diagrams that differ only by permuting them are generated once instead of once per
    labelling. Fermion and ghost legs join only with ``Symmetrize.EXTERNAL_FERMIONS``,
    and ``Symmetrize.LEFT_RIGHT`` also permutes legs across the two states when both are
    symmetrized. None, the default, keeps every external leg distinguishable."#
    };
}

macro_rules! cross_section_symmetrize_parameter_doc {
    () => {
        r#"symmetrize : Symmetrize or None, optional
    Beam symmetrization, the only symmetrization cross sections accept:
    ``Symmetrize.INITIAL`` exchanges the two identical beams of a ``2 -> X`` process,
    such as the gluons of ``g g -> H``, so forward-scattering graphs related by the
    exchange are generated once; a repeated species among more than two incoming
    particles raises GenerationError. ``Symmetrize.FINAL`` raises GenerationError, since
    identical final-state particles are cut edges already counted by the graph
    automorphisms, and so does ``Symmetrize.LEFT_RIGHT``; identify mirror-image graphs
    with ``Cuts(symmetrize_left_right=True)`` instead. ``Symmetrize.EXTERNAL_FERMIONS``
    has no effect. None, the default, keeps the beams distinguishable."#
    };
}

macro_rules! hook_parameters_doc {
    () => {
        r#"prune_skeletons : Callable[[SkeletonView], bool] or None, optional
    Hereditary topology predicate, called with a ``SkeletonView`` of every partial,
    particle-agnostic topology while the search grows it. Returning False prunes that
    topology and every diagram grown from it, so a rejection must hold for all extensions.
    Equivalent to registering it with the request's ``prune_skeletons`` decorator.
prune_dressings : Callable[[DressingView], bool] or None, optional
    Hereditary particle-assignment predicate, called with a ``DressingView`` of every
    partial assignment of particles to a topology. Returning False prunes that assignment
    and every refinement of it. Equivalent to registering it with the request's
    ``prune_dressings`` decorator.
select : Callable[[GenerationDiagramView], bool] or None, optional
    Terminal predicate, called once with a ``GenerationDiagramView`` of every complete
    diagram; returning False drops that diagram. Unlike the pruning hooks it need not be
    hereditary. Equivalent to registering it with the request's ``select`` decorator."#
    };
}

macro_rules! amplitude_request_parameters_doc {
    () => {
        concat!(
            amplitude_loops_parameter_doc!(),
            "\n",
            amplitude_orders_parameter_doc!(),
            "\n",
            restrict_parameters_doc!(),
            "\n",
            amplitude_topology_parameter_doc!(),
            "\n",
            one_pi_parameter_doc!(),
            "\n",
            amputated_parameter_doc!(),
            "\n",
            amplitude_qgraf_parameter_doc!(),
            "\n",
            amplitude_bridges_parameter_doc!(),
            "\n",
            topology_field_parameters_doc!(),
            "\n",
            amplitude_symmetrize_parameter_doc!(),
            "\n",
            hook_parameters_doc!()
        )
    };
}

macro_rules! cross_section_request_parameters_doc {
    () => {
        concat!(
            forward_loops_parameter_doc!(),
            "\n",
            cross_section_orders_parameter_doc!(),
            "\n",
            restrict_parameters_doc!(),
            "\n",
            cross_section_topology_parameter_doc!(),
            "\n",
            amputated_parameter_doc!(),
            "\n",
            cross_section_qgraf_parameter_doc!(),
            "\n",
            cross_section_bridges_parameter_doc!(),
            "\n",
            topology_field_parameters_doc!(),
            "\n",
            cuts_parameter_doc!(),
            "\n",
            cross_section_symmetrize_parameter_doc!(),
            "\n",
            hook_parameters_doc!()
        )
    };
}

// Construction keywords.

macro_rules! numerators_parameter_doc {
    () => {
        r#"numerators : bool
    True, the default, applies the Feynman rules and returns a ``FeynmanDiagramSet`` with
    numerators. False returns the compact ``DiagramSet`` of topologies with their particle
    assignments, cheap to count, render and select before
    ``DiagramSet.apply_feynman_rules()``; the numerator keywords below then stay unset."#
    };
}

/// The `NumeratorOptions` keywords; `$requirement` ends every entry, such as
/// `" Requires numerators=True."` where compact generation is also possible.
macro_rules! numerator_option_parameters_doc {
    ($requirement:literal) => {
        concat!(
            r#"prefactor : Expression | None
    NumeratorOptions field: overall factor multiplied into the numerator of every
    diagram, such as a coupling or normalization convention; None uses 1."#,
            $requirement,
            r#"
projector : Expression | None
    NumeratorOptions field: replacement for the automatically generated external-state
    projector, the product of the external spinors and polarization vectors in each
    numerator; ``E("1")`` disables the external wavefunctions. None generates the
    physical wavefunction of every external leg."#,
            $requirement,
            r#"
name_prefix : Naming | str | None
    NumeratorOptions field: diagram names. A prefix such as ``"D"`` names the diagrams
    ``D0``, ``D1``, ..., zero-padded to equal width, exactly as ``Naming.named("D")``; a
    ``Naming`` sets the policy directly, and None leaves the diagrams unnamed."#,
            $requirement,
            r#"
filter_zero_color : bool
    NumeratorOptions field: True removes every diagram whose color factor vanishes
    exactly, such as one with a single gluon attached to a closed quark loop, where the
    trace of one generator is zero. False, the default, keeps them."#,
            $requirement,
            r#"
loop_momentum_bases : sequence[tuple[FeynmanDiagram | str, sequence[int]]] | None
    NumeratorOptions field: explicit loop-momentum bases, as pairs of a diagram (a
    ``FeynmanDiagram``, its stable ID string or its name) and the indices of the edges
    whose momenta become its independent loop momenta, one edge per loop. Unlisted
    diagrams keep their automatically chosen basis."#,
            $requirement
        )
    };
}

macro_rules! amplitude_option_parameters_doc {
    () => {
        r#"dimension : Expression | int | None
    AmplitudeOptions field: spacetime dimension of the Lorentz indices of the amplitude: a
    non-negative integer such as ``4``, a symbol such as ``D`` for dimensional
    regularization, or a composite symbolic dimension such as ``4 - 2*ep``; None uses 4.
real : sequence[Expression] | None
    AmplitudeOptions field: further expressions, such as masses or couplings, that complex
    conjugation treats as real, for example when ``Amplitude.squared()`` multiplies the
    amplitude by its conjugate."#
    };
}

macro_rules! execution_parameters_doc {
    () => {
        r#"run : Run | None
    Execution settings: the native worker threads, flavour-class search, cancellation and
    progress display of ``Run(...)``; None uses the defaults of ``Run()``. Mutually
    exclusive with threads.
threads : int | None
    Shorthand for ``run=Run(threads=threads)``: a positive cap on the concurrent native
    worker threads, so ``1`` runs the stages serially; None uses the native default.
    Mutually exclusive with run."#
    };
}
