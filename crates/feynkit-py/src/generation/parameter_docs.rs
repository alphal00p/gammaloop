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
    Loop order to generate: pass an integer such as ``1`` for an exact loop order, an
    inclusive ``(minimum, maximum)`` pair such as ``(0, 1)`` for a range of loop orders,
    or a total-loop ``Loops`` specification."#
    };
}

macro_rules! forward_loops_parameter_doc {
    () => {
        r#"loops : Loops | int | tuple[int, int]
    Loop order of the forward-scattering graphs formed by gluing each amplitude to a
    conjugate amplitude along the cut (for a two-particle final state, tree level already
    gives ``loops=1``). Pass an integer for an exact loop order, an inclusive
    ``(minimum, maximum)`` pair for a range, or a forward ``Loops`` specification."#
    };
}

macro_rules! amplitude_orders_parameter_doc {
    () => {
        r#"orders : Orders | Mapping[str, Range | int | tuple[int, int | None]] or None, optional
    Coupling-order constraints keyed by model coupling names such as ``"QCD"`` or
    ``"QED"``: the vertex coupling powers of each diagram are summed and checked against
    these bounds. In a mapping such as ``{"QED": 2}``, an integer selects an exact power
    and a ``(minimum, maximum)`` pair selects an inclusive range (``None`` leaves the
    upper bound open). Pass an ``Orders`` object to also constrain squared interference
    orders. The order that counts the loops of counterterms is 0 unless it is named.
    Defaults to ``None`` (no other constraint)."#
    };
}

macro_rules! cross_section_orders_parameter_doc {
    () => {
        r#"orders : Orders | Mapping[str, Range | int | tuple[int, int | None]] or None, optional
    Coupling-order constraints of the whole forward graph, keyed by model coupling names
    such as ``"QCD"`` or ``"QED"``; ``CutAmplitude`` has those of each side of a cut. In a
    mapping such as ``{"QED": 2}``, an integer selects an exact power and a
    ``(minimum, maximum)`` pair selects an inclusive range (``None`` leaves the upper
    bound open). Pass an ``Orders`` object to also constrain squared interference orders
    and perturbative expansion powers for cut resolution. The order that counts the loops
    of counterterms is 0 unless one of the two names it. Defaults to ``None`` (no
    other constraint)."#
    };
}

macro_rules! restrict_parameters_doc {
    () => {
        r#"restrict : Restrict or None, optional
    Pre-built particle and vertex restrictions, validated against the model. Defaults to
    ``None`` (no restrictions). Cannot be combined with ``only_particles``,
    ``exclude_particles``, ``only_vertices``, or ``exclude_vertices``.
only_particles : sequence[Particle | ParticleSelector | str | int] or None, optional
    Allow only these particle species (and their antiparticles), specified as
    ``Particle`` objects, ``ParticleSelector`` values, names, or PDG codes. Only vertices
    whose legs all belong to this set are used, so external particles must be included;
    an empty list produces no diagrams. Defaults to ``None`` (all model particles
    allowed). Cannot be combined with ``restrict``.
exclude_particles : sequence[Particle | ParticleSelector | str | int] or None, optional
    Forbid these particle species (and their antiparticles). Every vertex involving a
    forbidden species is dropped, so it appears neither as a propagator nor at a vertex;
    excluding an external particle produces no diagrams. Defaults to ``None`` (none
    excluded). Cannot be combined with ``restrict``.
only_vertices : sequence[VertexRule | str] or None, optional
    Allow only these interaction vertices, specified as ``VertexRule`` objects or model
    rule names; all other interactions are dropped. An empty list produces no diagrams.
    Defaults to ``None`` (all model vertices allowed). Cannot be combined with
    ``restrict``.
exclude_vertices : sequence[VertexRule | str] or None, optional
    Forbid these interaction vertices, specified as ``VertexRule`` objects or model rule
    names. Defaults to ``None`` (none excluded). Cannot be combined with ``restrict``."#
    };
}

macro_rules! topology_default_doc {
    () => {
        r#"Defaults to ``None``, which allows all topologies except diagrams containing
    zero-momentum bridges such as tadpole stems (controlled by ``zero_flow_edges``).
    Cannot be combined with the individual topology options below."#
    };
}

macro_rules! amplitude_topology_parameter_doc {
    () => {
        concat!(
            r#"topology : TopologyRules or None, optional
    Pre-built topology filtering rules. "#,
            topology_default_doc!()
        )
    };
}

macro_rules! cross_section_topology_parameter_doc {
    () => {
        concat!(
            r#"topology : TopologyRules or None, optional
    Pre-built topology filtering rules for the forward-scattering graphs. "#,
            topology_default_doc!()
        )
    };
}

macro_rules! one_pi_parameter_doc {
    () => {
        r#"one_pi : bool | 'loops' or None, optional
    Require one-particle-irreducible (1PI) diagrams — diagrams that cannot be
    disconnected by cutting any single internal propagator. Pass ``True`` to require 1PI
    at all loop orders (removing tree-level exchanges, external-leg self-energies, and
    bridge-attached tadpoles), ``"loops"`` to keep tree diagrams while requiring 1PI from
    one loop onward (useful for ranges such as ``loops=(0, 1)``), or ``False`` for no 1PI
    restriction. Defaults to ``None`` (no 1PI restriction). Cannot be combined with
    ``topology``, ``bridges``, or ``qgraf``."#
    };
}

macro_rules! amputated_parameter_doc {
    () => {
        r#"amputated : bool or None, optional
    If ``True``, generate amputated Green's functions by removing external-leg
    self-energy insertions, tadpoles, and snails of all masses while keeping
    one-particle-reducible diagrams such as tree-level exchanges. Individual filters
    such as ``snails="massive"`` override parts of this selection. Defaults to ``None``
    (no amputated filter). Cannot be combined with ``topology`` or ``qgraf``."#
    };
}

macro_rules! qgraf_option_values_doc {
    () => {
        r#"Apply QGRAF-style topology filters by name (a single string or a sequence of
    strings): ``"onepi"`` keeps only 1PI diagrams, ``"onshell"`` removes every loop
    insertion on an external leg, ``"notadpole"`` removes tadpoles, and ``"nosnail"``
    removes snails as well as tadpoles (since QGRAF counts a tadpole as a snail at the
    end of its stem). Order does not matter; unsupported QGRAF options such as
    ``"nosigma"``, ``"floop"``, or ``"topol"`` raise ``ValueError``. Individual filters
    such as ``self_loops`` or ``snails`` override parts of this selection. Note that
    QGRAF keeps zero-momentum bridges, so pass ``zero_flow_edges=True`` when matching
    QGRAF counts. Defaults to ``None``"#
    };
}

macro_rules! amplitude_qgraf_parameter_doc {
    () => {
        concat!(
            r#"qgraf : str | sequence[str] or None, optional
    "#,
            qgraf_option_values_doc!(),
            ". Cannot be combined with ``topology``, ``one_pi``, ``amputated``, or ``bridges``."
        )
    };
}

macro_rules! cross_section_qgraf_parameter_doc {
    () => {
        concat!(
            r#"qgraf : str | sequence[str] or None, optional
    "#,
            qgraf_option_values_doc!(),
            ". Cannot be combined with ``topology``, ``amputated``, or ``bridges``."
        )
    };
}

macro_rules! bridges_values_doc {
    () => {
        r#"Maximum number of bridges (internal propagators whose removal disconnects the
    diagram; external legs never count). Pass ``"any"`` for no limit, ``"one_pi"`` for
    zero bridges (1PI diagrams), ``"one_pi_in_loops"`` for zero bridges from one loop
    onward while leaving tree diagrams unrestricted, a non-negative integer ``n`` for at
    most ``n`` bridges, or a ``Bridges`` value. Defaults to ``None`` (any number of
    bridges)"#
    };
}

macro_rules! amplitude_bridges_parameter_doc {
    () => {
        concat!(
            r#"bridges : Bridges | 'any' | 'one_pi' | 'one_pi_in_loops' | int or None, optional
    "#,
            bridges_values_doc!(),
            ". Cannot be combined with ``topology``, ``one_pi``, or ``qgraf``."
        )
    };
}

macro_rules! cross_section_bridges_parameter_doc {
    () => {
        concat!(
            r#"bridges : Bridges | 'any' | 'one_pi' | 'one_pi_in_loops' | int or None, optional
    "#,
            bridges_values_doc!(),
            r#". Note that forward graphs for a two-particle final state contain physical
    s-channel bridges, which ``"one_pi_in_loops"`` can also remove; leave this as
    ``"any"`` or set an explicit bound for unrestricted cross sections. Cannot be
    combined with ``topology`` or ``qgraf``."#
        )
    };
}

macro_rules! veto_values_doc {
    ($subject:literal) => {
        concat!(
            r#"``"massless"`` removes "#,
            $subject,
            r#" on massless lines, ``"massive"`` removes those on massive lines,
    ``"all"`` removes both, and ``"none"`` keeps all"#
        )
    };
}

macro_rules! topology_field_parameters_doc {
    () => {
        concat!(
            r#"self_loops : bool or None, optional
    Whether a propagator may start and end at the same vertex (a one-edge loop such as
    the snail of a quartic vertex). Pass ``False`` to forbid self-loops. Defaults to
    ``None`` (allowed). Cannot be combined with ``topology``.
zero_flow_edges : bool or None, optional
    Whether to allow bridges that carry identically zero momentum because no external leg
    lies beyond them (such as tadpole stems or bridges in vacuum diagrams). Pass ``True``
    to keep them, as QGRAF does. Defaults to ``None`` (excluded, which also excludes
    tadpoles hanging from such stems). Cannot be combined with ``topology``.
max_vertices : int or None, optional
    Upper bound on the number of internal interaction vertices in a diagram. Required to
    keep generation finite in models with one- or two-point vertices such as mass
    insertions, unless the maximum of a coupling order limits how often each of these
    rules occurs. Defaults to ``None`` (unbounded). Cannot be combined with ``topology``.
self_energies : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    Filter out self-energy insertions on external legs — loop corrections cut off
    together with a single external leg by an internal bridge and carrying that leg's
    momentum (matching GammaLoop's ``--filter-selfenergies``). Classified by the leg's
    mass: "#,
            veto_values_doc!("insertions"),
            r#". In a two-point function both legs must match the filtered mass. Snails
    and tadpoles on a leg carry no leg momentum and are controlled by ``snails`` and
    ``tadpoles`` instead. Defaults to ``None`` (keep all, unless removed by
    ``amputated=True``). Cannot be combined with ``topology``.
leg_insertions : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    Filter out all loop insertions on an external leg — any internal bridge cutting off a
    single external leg together with at least one loop (matching QGRAF's ``onshell``).
    In addition to self-energies, this covers snails and tadpoles cut off with that leg,
    but not a snail at a vertex holding two legs or a tadpole on a propagator between
    legs. Classified by the leg's mass: "#,
            veto_values_doc!("insertions"),
            r#". Defaults to ``None`` (keep all, unless ``qgraf`` includes ``"onshell"``).
    Cannot be combined with ``topology``.
tadpoles : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    Filter out tadpoles — loops carrying no external momentum that hang from the rest of
    the diagram through bridges. Classified by the mass of the lines they attach to
    (massive if any attached line is massive): "#,
            veto_values_doc!("tadpoles"),
            r#". Tadpoles on a zero-momentum bridge only appear when
    ``zero_flow_edges=True``; loops of a vacuum diagram count as tadpoles on a massive
    line. Defaults to ``None`` (keep all, unless removed by ``amputated=True`` or
    ``qgraf`` with ``"notadpole"`` or ``"nosnail"``). Cannot be combined with
    ``topology``.
snails : Veto | 'all' | 'massless' | 'massive' | 'none' or None, optional
    Filter out snails — loops carrying no external momentum that touch the rest of the
    diagram (or another such loop) at a single vertex, such as a self-loop at a quartic
    vertex. Classified by the mass of the lines at that vertex (massive if any is
    massive): "#,
            veto_values_doc!("snails"),
            r#". Defaults to ``None`` (keep all, unless removed by ``amputated=True`` or
    ``qgraf`` with ``"nosnail"``). Cannot be combined with ``topology``.
fermion_loops : Range | int | tuple[int, int | None] or None, optional
    Allowed number of closed fermion loops (each contributing a factor of -1 and a spinor
    trace; ghost loops do not count). Pass an integer for an exact count (for example
    ``0`` to forbid closed fermion loops) or an inclusive ``(minimum, maximum)`` pair
    with ``None`` for no upper bound. Defaults to ``None`` (unrestricted). Cannot be
    combined with ``topology``.
factorized_loops : Range | int | tuple[int, int | None] or None, optional
    Allowed number of factorized loops — biconnected loop components carrying the
    momentum of at most one external leg (vacuum bubbles, snails, tadpoles, and
    external-leg self-energies, but not propagator corrections between two groups of
    legs). Pass an integer for an exact count or an inclusive ``(minimum, maximum)`` pair
    with ``None`` for no upper bound. Defaults to ``None`` (unrestricted). Cannot be
    combined with ``topology``."#
        )
    };
}

macro_rules! cuts_parameter_doc {
    () => {
        r#"cuts : Cuts or None, optional
    Constraints on the physical cuts that split each forward-scattering graph into an
    amplitude and a conjugate amplitude: per-cut loops and coupling orders, blob and
    spectator counts, sewn tadpoles, and left-right symmetrization. Defaults to ``None``
    (keep all physical cuts, with unrestricted blobs and no spectator cuts)."#
    };
}

macro_rules! amplitude_symmetrize_parameter_doc {
    () => {
        r#"symmetrize : Symmetrize or None, optional
    External-leg symmetrization, such as ``Symmetrize.INITIAL | Symmetrize.FINAL``.
    Identical external legs in a symmetrized state become interchangeable, so diagrams
    differing only by permuting them are generated once instead of once per labelling.
    Fermion and ghost legs are included only with ``Symmetrize.EXTERNAL_FERMIONS``, and
    ``Symmetrize.LEFT_RIGHT`` also exchanges legs across initial and final states when
    both are symmetrized. Defaults to ``None`` (all external legs distinguishable)."#
    };
}

macro_rules! cross_section_symmetrize_parameter_doc {
    () => {
        r#"symmetrize : Symmetrize or None, optional
    Initial-state beam symmetrization. ``Symmetrize.INITIAL`` exchanges two identical
    incoming beams (such as the gluons in ``g g -> H``) so mirror graphs are generated
    once; repeating a species among more than two incoming particles raises
    ``GenerationError``. ``Symmetrize.FINAL`` and ``Symmetrize.LEFT_RIGHT`` raise
    ``GenerationError`` (identical final-state legs are cut edges already accounted for
    by graph automorphisms; use ``Cuts(symmetrize_left_right=True)`` to identify
    mirror-image graphs). ``Symmetrize.EXTERNAL_FERMIONS`` has no effect. Defaults to
    ``None`` (beams distinguishable)."#
    };
}

macro_rules! hook_parameters_doc {
    () => {
        r#"prune_skeletons : Callable[[SkeletonView], bool] or None, optional
    Hereditary predicate called with a ``SkeletonView`` of each partial, particle-free
    topology during generation. Returning ``False`` discards that topology and all
    diagrams grown from it, so any rejection must hold for all extensions.
prune_dressings : Callable[[DressingView], bool] or None, optional
    Hereditary predicate called with a ``DressingView`` of each partial particle
    assignment on a topology. Returning ``False`` discards that assignment and all of its
    refinements.
select : Callable[[GenerationDiagramView], bool] or None, optional
    Predicate called once with a ``GenerationDiagramView`` of each completed diagram;
    returning ``False`` drops that diagram. Unlike the pruning hooks, this predicate need
    not be hereditary."#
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
    If ``True`` (the default), apply the Feynman rules and return a ``FeynmanDiagramSet``
    with numerators. If ``False``, return a compact ``DiagramSet`` containing only
    topologies and particle assignments (cheap to count, render, and filter before
    calling ``apply_feynman_rules()``); the numerator options below must then be omitted."#
    };
}

/// The numerator keywords of every method that applies the Feynman rules; `$requirement` ends
/// every entry, such as `" Requires ``numerators=True``."` where compact generation is also
/// possible or `" Cannot be combined with ``options``."` where an options object is accepted.
macro_rules! numerator_option_parameters_doc {
    ($requirement:literal) => {
        concat!(
            r#"prefactor : Expression | None
    Overall factor multiplied into every diagram's numerator (for example, a coupling or
    normalization convention). Defaults to ``None`` (factor of 1)."#,
            $requirement,
            r#"
projector : Expression | None
    Expression replacing the automatically generated external-state wavefunctions
    (spinors and polarization vectors) in every numerator; pass ``E("1")`` to omit
    external wavefunctions altogether. Defaults to ``None`` (use the physical
    wavefunction for every external leg)."#,
            $requirement,
            r#"
name_prefix : Naming | str | None
    Naming scheme for the generated diagrams. Pass a string prefix such as ``"D"`` to
    name them ``D0``, ``D1``, ... (zero-padded to equal width), or a ``Naming`` policy.
    Defaults to ``None`` (leave diagrams unnamed)."#,
            $requirement,
            r#"
filter_zero_color : bool
    If ``True``, discard diagrams whose color factor vanishes identically (such as a
    single gluon attached to a closed quark loop). Defaults to ``False`` (keep all
    diagrams)."#,
            $requirement,
            r#"
loop_momentum_bases : sequence[tuple[FeynmanDiagram | str, sequence[int]]] | None
    Explicit loop-momentum bases for selected diagrams, given as
    ``(diagram, edge_indices)`` pairs identifying each diagram (by ``FeynmanDiagram``,
    stable ID string, or name) and the indices of the edges to use as its independent
    loop momenta (one edge per loop). Unlisted diagrams use an automatically chosen
    basis. Defaults to ``None``."#,
            $requirement
        )
    };
}

/// The amplitude keywords; `$requirement` ends every entry, such as
/// `" Cannot be combined with ``options``."` where an options object is accepted.
macro_rules! amplitude_option_parameters_doc {
    ($requirement:literal) => {
        concat!(
            r#"dimension : Expression | int | None
    Spacetime dimension for Lorentz indices: a non-negative integer such as ``4``, a
    symbol such as ``D`` for dimensional regularization, or an expression such as
    ``4 - 2*ep``. Defaults to ``None`` (uses ``4``)."#,
            $requirement,
            r#"
real : sequence[Expression] | None
    Additional expressions (such as masses or couplings) treated as real under complex
    conjugation, for example in ``Amplitude.squared()``. Physical momenta and parameters
    declared real in the model are always real. Defaults to ``None``."#,
            $requirement
        )
    };
}

macro_rules! run_parameter_doc {
    () => {
        r#"run : Run | None
    Execution settings (worker threads, flavour-class search, cancellation, and progress
    reporting). Defaults to ``None``. Cannot be combined with ``threads``."#
    };
}

macro_rules! threads_parameter_doc {
    () => {
        r#"threads : int | None
    Maximum number of worker threads to use; pass ``1`` to run serially. Defaults to
    ``None`` (uses the default thread pool size, honoring ``RAYON_NUM_THREADS``). Cannot
    be combined with ``run``."#
    };
}

macro_rules! execution_parameters_doc {
    () => {
        concat!(run_parameter_doc!(), "\n", threads_parameter_doc!())
    };
}
