"""Native contract for plain Python shorthands of the typed staged-generation inputs."""

import inspect
from collections import UserDict


class Count(int):
    pass


def expect(error, make, *args, **kwargs):
    try:
        make(*args, **kwargs)
    except error:
        pass
    else:
        raise AssertionError(f"{error.__name__} not raised for {args!r} {kwargs!r}")


def check_range_and_order_shorthands(fk):
    constructors = (
        lambda value: fk.diagram.TopologyRules(fermion_loops=value).fermion_loops,
        lambda value: fk.diagram.TopologyRules(factorized_loops=value).factorized_loops,
        lambda value: (
            fk.diagram.TopologyRules.amputated(fermion_loops=value).fermion_loops
        ),
        lambda value: fk.diagram.Cuts(blobs=value).blobs,
        lambda value: fk.diagram.Cuts(spectators=value).spectators,
        lambda value: fk.diagram.CutAmplitude(loops=value).loops,
    )
    # Each shorthand is exactly the typed Range it abbreviates, including empty intervals.
    for shorthand, typed in (
        (0, fk.diagram.Range.exact(0)),
        (Count(2), fk.diagram.Range.exact(2)),
        ((1, 3), fk.diagram.Range.between(1, 3)),
        ((Count(1), Count(3)), fk.diagram.Range.between(1, 3)),
        ((2, None), fk.diagram.Range.at_least(2)),
        ((0, 0), fk.diagram.Range.exact(0)),
        ((3, 1), fk.diagram.Range.between(3, 1)),
        (fk.diagram.Range.at_most(4), fk.diagram.Range.at_most(4)),
    ):
        for construct in constructors:
            assert repr(construct(shorthand)) == repr(typed), (shorthand, typed)
        assert repr(
            fk.diagram.Orders(plain={"QED": shorthand}, squared={"QCD": shorthand})
        ) == repr(fk.diagram.Orders(plain={"QED": typed}, squared={"QCD": typed}))
    assert all(construct((3, 1)).is_empty() for construct in constructors)

    rejected = (
        (
            TypeError,
            (False, True, (True, 1), (0, False), (False, None), "1", 1.0, (1, 2, 3)),
        ),
        (OverflowError, (-1, (-1, 2), (0, -2))),
    )
    for error, values in rejected:
        for value in values:
            for make in (
                *constructors,
                lambda value: fk.diagram.TopologyRules.amputated(
                    factorized_loops=value
                ),
                lambda value: fk.diagram.Orders(plain={"QED": value}),
                lambda value: fk.diagram.Orders(squared={"QED": value}),
                lambda value: fk.diagram.CutAmplitude(orders={"QED": value}),
            ):
                expect(error, make, value)

    # A bare mapping is unambiguously plain orders; squared bounds need an explicit Orders.
    plain = {"QED": 2, "QCD": (1, None)}
    typed = fk.diagram.Orders(
        plain={"QED": fk.diagram.Range.exact(2), "QCD": fk.diagram.Range.at_least(1)}
    )
    assert repr(fk.diagram.CutAmplitude(orders=plain).orders) == repr(typed)
    assert repr(fk.diagram.CutAmplitude(orders=UserDict(plain)).orders) == repr(typed)
    assert repr(fk.diagram.CutAmplitude(orders=typed).orders) == repr(typed)
    assert repr(fk.diagram.CutAmplitude(orders={}).orders) == repr(fk.diagram.Orders())
    assert repr(
        fk.diagram.Orders(
            plain=UserDict({"QED": 2}),
            squared=UserDict({"QCD": (0, 2)}),
            perturbative=UserDict({"QCD": 1}),
        )
    ) == repr(
        fk.diagram.Orders(
            plain={"QED": 2}, squared={"QCD": (0, 2)}, perturbative={"QCD": 1}
        )
    )
    for value in (3, ["QED"], "QED", {"QED": True}, UserDict({"QED": True}), {1: 2}):
        expect(TypeError, fk.diagram.CutAmplitude, orders=value)
    expect(TypeError, fk.diagram.Orders, perturbative=UserDict({"QCD": True}))
    expect(OverflowError, fk.diagram.Orders, perturbative=UserDict({"QCD": -1}))


def check_topology_presets(fk):
    default = fk.diagram.TopologyRules()
    assert not default.self_energies.enabled()
    assert not default.tadpoles.enabled() and not default.snails.enabled()
    amputated = fk.diagram.TopologyRules.amputated()
    typed = fk.diagram.TopologyRules(
        self_energies=fk.diagram.Veto.all(),
        tadpoles=fk.diagram.Veto.all(),
        snails=fk.diagram.Veto.all(),
    )
    assert repr(amputated) == repr(typed)
    assert amputated.self_loops and not amputated.zero_flow_edges
    assert amputated.max_vertices is None and 7 in amputated.fermion_loops
    # None keeps the preset's veto; an explicit Veto replaces it.
    assert repr(fk.diagram.TopologyRules.amputated(snails=None)) == repr(amputated)
    relaxed = fk.diagram.TopologyRules.amputated(
        tadpoles=fk.diagram.Veto(),
        snails=fk.diagram.Veto.massless(),
        self_loops=False,
        max_vertices=3,
    )
    assert repr(relaxed) == repr(
        fk.diagram.TopologyRules(
            self_energies=fk.diagram.Veto.all(),
            tadpoles=fk.diagram.Veto(),
            snails=fk.diagram.Veto.massless(),
            self_loops=False,
            max_vertices=3,
        )
    )
    for value in (True, False):
        expect(TypeError, fk.diagram.TopologyRules, max_vertices=value)
        expect(TypeError, fk.diagram.TopologyRules.amputated, max_vertices=value)
    expect(OverflowError, fk.diagram.TopologyRules, max_vertices=-1)
    expect(OverflowError, fk.diagram.TopologyRules.amputated, max_vertices=-1)


def check_name_prefix_shorthand(fk):
    assert repr(fk.diagram.NumeratorOptions(name_prefix="D").name_prefix) == repr(
        fk.diagram.Naming.named("D")
    )
    assert repr(
        fk.diagram.NumeratorOptions(
            name_prefix=fk.diagram.Naming.named("D")
        ).name_prefix
    ) == repr(fk.diagram.Naming.named("D"))
    assert repr(fk.diagram.NumeratorOptions(name_prefix=None).name_prefix) == repr(
        fk.diagram.Naming.none()
    )
    assert repr(fk.diagram.NumeratorOptions().name_prefix) == repr(
        fk.diagram.Naming.none()
    )
    for value in (1, True, ["D"]):
        expect(TypeError, fk.diagram.NumeratorOptions, name_prefix=value)


def check_request_shorthands(fk, model_json):
    model = fk.Model.from_json(model_json)
    process = model.process(["scalar_0", "scalar_0"], ["scalar_0", "scalar_0"])
    restrict = fk.diagram.Restrict().only_vertices(["V_3_SCALAR_000"])

    def amplitude(**criteria):
        return process.amplitude_request(restrict=restrict, **criteria)

    # Loop shorthands take the request's own domain; explicit Loops keep and validate theirs.
    for shorthand, low, high in ((0, 0, 0), (Count(1), 1, 1), ((0, 1), 0, 1)):
        assert repr(amplitude(loops=shorthand).loops) == repr(
            fk.diagram.Loops.total((low, high))
        )
        forward = process.cross_section_request(loops=shorthand)
        assert repr(forward.loops) == repr(fk.diagram.Loops.forward((low, high)))
    assert repr(amplitude(loops=fk.diagram.Loops.total(0)).loops) == repr(
        fk.diagram.Loops.total(0)
    )
    expect(fk.diagram.GenerationError, amplitude, loops=fk.diagram.Loops.forward(0))
    expect(
        fk.diagram.GenerationError,
        process.cross_section_request,
        loops=fk.diagram.Loops.total(1),
    )
    for value in (False, True, (False, 1), (0, True), "1", None):
        expect(TypeError, amplitude, loops=value)
        expect(TypeError, process.cross_section_request, loops=value)
    for value in ((1, 0), (0, None)):
        expect(ValueError, amplitude, loops=value)
        expect(ValueError, process.cross_section_request, loops=value)
    # The loop domain stays explicit: loops is required.
    for make in (
        process.amplitude_request,
        process.amplitude,
        process.generate_diagrams,
        process.cross_section_request,
        process.cross_section,
    ):
        expect(TypeError, make)

    # A bare order mapping is Orders(plain=...); explicit Orders keep squared/perturbative bounds.
    short = amplitude(loops=0, orders={"QCD": (0, 4)})
    short_mapping = amplitude(loops=0, orders=UserDict({"QCD": (0, 4)}))
    typed = amplitude(
        loops=fk.diagram.Loops.total(0),
        orders=fk.diagram.Orders(plain={"QCD": fk.diagram.Range.at_most(4)}),
    )
    assert repr(short) == repr(short_mapping) == repr(typed)
    assert short.count().diagrams == typed.count().diagrams == 3
    squared = fk.diagram.Orders().squared_exact("QCD", 4)
    assert repr(amplitude(loops=0, orders=squared).orders()) == repr(squared)
    perturbative = fk.diagram.Orders().perturbative("QCD", 1)
    assert repr(
        process.cross_section_request(loops=1, orders=perturbative).orders()
    ) == repr(perturbative)
    for value in ({"QCD": False}, {"QCD": (True, 2)}, 3):
        expect(TypeError, amplitude, loops=0, orders=value)
    expect(fk.diagram.GenerationError, amplitude, loops=0, orders=perturbative)


def check_inline_numerator_options(fk):
    model = fk.Model.qed()
    request = model.process(["e-", "e+"], ["a", "a"]).amplitude_request(loops=0)
    discovered = request.generate()
    typed = discovered.apply_feynman_rules(
        fk.diagram.NumeratorOptions(name_prefix=fk.diagram.Naming.named("D"))
    )

    def summary(built):
        return [(diagram.name, diagram.id) for diagram in built]

    assert len(typed) == 2 and all(diagram.name.startswith("D") for diagram in typed)
    assert summary(discovered.apply_feynman_rules(name_prefix="D")) == summary(typed)
    assert summary(
        discovered.apply_feynman_rules(name_prefix=fk.diagram.Naming.named("D"))
    ) == summary(typed)
    assert summary(request.generate_diagrams(name_prefix="D")) == summary(typed)
    # Shorthand methods take only the inline fields; complete NumeratorOptions objects go
    # through the staged DiagramSet.apply_feynman_rules or route.
    for shorthand in (request.generate_diagrams, request.generate, request.amplitude):
        expect(
            TypeError, shorthand, options=fk.diagram.NumeratorOptions(name_prefix="D")
        )
    expect(
        TypeError,
        request.amplitude,
        amplitude_options=fk.amplitude.AmplitudeOptions(dimension=4),
    )
    routed = discovered.route(name_prefix="D").apply_feynman_rules()
    assert summary(routed) == summary(typed)
    # Inline route() forwards numerator fields such as prefactor observably to construction.
    scaled_factor = (
        fk.diagram.NumeratorOptions().prefactor
        + fk.diagram.NumeratorOptions().prefactor
    )
    routed_scaled = discovered.route(
        prefactor=scaled_factor, name_prefix="D"
    ).apply_feynman_rules()
    typed_scaled = discovered.apply_feynman_rules(
        fk.diagram.NumeratorOptions(prefactor=scaled_factor, name_prefix="D")
    )
    scaled_expr = routed_scaled.to_amplitude().expression().to_expression()
    typed_scaled_expr = typed_scaled.to_amplitude().expression().to_expression()
    unit_expr = typed.to_amplitude().expression().to_expression()
    assert scaled_expr == typed_scaled_expr and scaled_expr != unit_expr
    # Names stay an explicit demand.
    assert all(diagram.name is None for diagram in discovered.apply_feynman_rules())
    assert all(
        diagram.name is None
        for diagram in request.generate_diagrams(filter_zero_color=False)
    )
    # Boolean edge indices are rejected in loop_momentum_bases both on NumeratorOptions and inline.
    for bad_edge in (True, False):
        bad_bases = [("D0", [bad_edge])]
        expect(TypeError, fk.diagram.NumeratorOptions, loop_momentum_bases=bad_bases)
        expect(TypeError, discovered.route, loop_momentum_bases=bad_bases)
        expect(TypeError, discovered.apply_feynman_rules, loop_momentum_bases=bad_bases)
        expect(TypeError, request.generate_diagrams, loop_momentum_bases=bad_bases)

    options = fk.diagram.NumeratorOptions(name_prefix="D")
    inline = (
        {"name_prefix": "D"},
        {"name_prefix": None, "filter_zero_color": False},
        {"filter_zero_color": False},
        {"prefactor": options.prefactor},
        {"projector": options.prefactor},
        {"loop_momentum_bases": []},
    )
    for fields in inline:
        for build in (
            discovered.apply_feynman_rules,
            discovered.route,
        ):
            try:
                build(options=options, **fields)
            except TypeError as error:
                assert "not both" in str(error), error
            else:
                raise AssertionError(f"options combined with inline fields: {fields}")
    # Unset inline fields do not conflict with options=.
    assert summary(
        discovered.apply_feynman_rules(options, name_prefix=None)
    ) == summary(typed)
    assert summary(
        discovered.route(options, run=fk.diagram.Run(threads=1)).apply_feynman_rules()
    ) == summary(typed)
    # filter_zero_color is a plain bool on the shorthand methods; None is not a bool.
    assert summary(
        request.generate_diagrams(name_prefix="D", filter_zero_color=True)
    ) == summary(
        discovered.apply_feynman_rules(name_prefix="D", filter_zero_color=True)
    )
    expect(TypeError, request.generate_diagrams, filter_zero_color=None)


def check_request_build_execution(fk):
    model = fk.Model.qed()
    process = model.process(["e-", "e+"], ["a", "a"])

    # Progress sees discovery and construction with one terminal Done.
    stages = []
    built = process.amplitude_request(loops=0).generate_diagrams(
        name_prefix="D",
        run=fk.diagram.Run(
            threads=1, progress=lambda update: stages.append(update.stage)
        ),
    )
    assert len(built) == 2 and built.report.completed
    assert (
        stages.count(fk.diagram.Stage.Done) == 1 and stages[-1] == fk.diagram.Stage.Done
    )
    assert fk.diagram.Stage.Numerators in stages
    built.to_amplitude()

    # Discovery hooks and request preferences apply inside the composed build.
    request = process.amplitude_request(loops=0)
    seen = []

    @request.select
    def reject(view):
        seen.append(view.n_vertices)
        return False

    request.check_heredity = True
    request.class_dressings = True
    empty = request.generate_diagrams(name_prefix="D")
    assert len(empty) == 0 and empty.report.completed and seen

    # Cancellation reports an incomplete build that cannot become an amplitude.
    token = fk.diagram.CancellationToken()
    token.cancel()
    cancelled = process.generate_diagrams(
        loops=0, run=fk.diagram.Run(cancellation=token)
    )
    assert len(cancelled) == 0 and not cancelled.report.completed
    expect(fk.diagram.GenerationError, cancelled.to_amplitude)
    stopped = process.amplitude_request(loops=0).generate_diagrams(
        run=fk.diagram.Run(progress=lambda _: False)
    )
    assert not stopped.report.completed


def check_standard_model_snippet(fk):
    model = fk.Model.standard_model()
    process = model.process(["g", "g"], ["H", "g"])
    short = process.amplitude_request(
        loops=1, orders={"QCD": 3}, topology=fk.diagram.TopologyRules.amputated()
    )
    typed = process.amplitude_request(
        loops=fk.diagram.Loops.total(1),
        orders=fk.diagram.Orders(plain={"QCD": fk.diagram.Range.exact(3)}),
        topology=fk.diagram.TopologyRules(
            self_energies=fk.diagram.Veto.all(),
            tadpoles=fk.diagram.Veto.all(),
            snails=fk.diagram.Veto.all(),
        ),
    )
    assert repr(short) == repr(typed)
    composed = short.generate_diagrams(name_prefix="D").to_amplitude()
    staged = short.generate_diagrams(name_prefix="D").to_amplitude()
    reference = typed.generate().apply_feynman_rules(
        fk.diagram.NumeratorOptions(name_prefix=fk.diagram.Naming.named("D"))
    )
    reference = reference.to_amplitude()

    def summary(amplitude):
        return [(diagram.name, diagram.id) for diagram in amplitude.diagrams]

    assert summary(reference) and summary(composed) == summary(staged) == summary(
        reference
    )
    expression = reference.expression().to_expression()
    assert composed.expression().to_expression() == expression
    assert staged.expression().to_expression() == expression
    # The preset removes external-leg insertions that the unrestricted default keeps.
    unrestricted = (
        process.amplitude_request(loops=1, orders={"QCD": 3}).count().diagrams
    )
    assert len(reference.diagrams) < unrestricted

    # Every stage exposes a notebook-ready display without breaking lazy boundaries.
    assert (
        "Amplitude request" in short._repr_html_()
        and "amputated" in short._repr_html_()
    )
    counts = short.count()
    assert "Diagram counts" in counts._repr_html_() and "Counts(" in repr(counts)
    assert "Loop counts" in counts.per_loop[1]._repr_html_()
    discovered = short.generate()
    assert (
        "DiagramSet" in discovered._repr_html_()
        and "retained diagrams" in discovered._repr_html_()
    )
    assert "PreparedDiagram" in discovered[0]._repr_html_()
    assert "Skeleton" in discovered[0].skeleton._repr_html_()
    routed = discovered.route(name_prefix="D")
    assert "RoutedSet" in routed._repr_html_() and "RoutedSet(" in repr(routed)
    assert "SignedRoutedDiagram" in routed[0]._repr_html_()
    built = routed.apply_feynman_rules()
    assert callable(getattr(built, "_mime_", None))
    assert built._repr_mimebundle_(include=["text/html"])["text/html"]
    amp = built.to_amplitude()
    assert callable(getattr(amp, "_mime_", None))
    assert amp._repr_mimebundle_(include=["text/html"])["text/html"]


def expect_message(error, fragments, make, *args, **kwargs):
    try:
        make(*args, **kwargs)
    except error as raised:
        message = str(raised)
        assert all(fragment in message for fragment in fragments), (fragments, message)
    else:
        raise AssertionError(f"{error.__name__} not raised for {args!r} {kwargs!r}")


def check_grouping_shorthand(fk):
    built = (
        fk.Model.qed()
        .process(["e-", "e+"], ["a", "a"])
        .generate_diagrams(loops=0, name_prefix="D")
    )

    def groups(grouped):
        grouped.validate_groups()
        return [
            (
                group.master,
                [
                    (
                        member.source_diagram,
                        member.diagram,
                        member.source_name,
                        member.ratio,
                    )
                    for member in group.members
                ],
            )
            for group in grouped.groups
        ]

    # A mode string means Grouping(mode) with the default comparison settings.
    modes = ("none", "identical", "up_to_sign", "up_to_scalar")
    for mode in modes:
        typed = fk.diagram.Grouping(mode)
        assert repr(typed) == repr(fk.diagram.Grouping(mode=mode))
        assert groups(built.group(mode)) == groups(built.group(typed))
        assert groups(built.group(mode, threads=1)) == groups(built.group(typed))
    assert repr(fk.diagram.Grouping()) == repr(fk.diagram.Grouping("none"))
    grouping_sig = inspect.signature(fk.diagram.Grouping)
    assert grouping_sig.parameters["mode"].default == "none"
    assert grouping_sig.bind().arguments == {}
    assert grouping_sig.bind("identical").arguments == {"mode": "identical"}
    message = (
        "grouping mode must be 'none', 'identical', 'up_to_sign', or 'up_to_scalar'"
    )
    for bad_mode in ("zeroes", "Identical", "up-to-sign", ""):
        expect_message(ValueError, [message], built.group, bad_mode)
        expect_message(ValueError, [message], fk.diagram.Grouping, bad_mode)
    for bad_type in (None, True, 1, ["identical"], fk.diagram.Selection()):
        expect_message(
            TypeError, ["grouping must be a Grouping"], built.group, bad_type
        )
    for bad_type in (None, True, 1, ["identical"]):
        expect_message(
            TypeError, ["grouping mode must be"], fk.diagram.Grouping, bad_type
        )


def check_restrict_keywords(fk, model_json):
    restrict = fk.diagram.Restrict
    assert repr(restrict()) == repr(restrict(only_particles=None, only_vertices=None))
    clauses = {
        "only_particles": ["e-", 22],
        "exclude_particles": [fk.diagram.ParticleSelector.by_name("mu-")],
        "only_vertices": ["V_1"],
        "exclude_vertices": [],
    }
    chained = restrict()
    for name, items in clauses.items():
        # Each keyword clause is exactly the chained method it abbreviates.
        assert repr(restrict(**{name: items})) == repr(getattr(restrict(), name)(items))
        chained = getattr(chained, name)(items)
    assert repr(restrict(**clauses)) == repr(chained)
    # The methods still extend a keyword-built restriction.
    extended = restrict(only_particles=["e-", 22]).only_particles([22])
    assert repr(extended) == repr(
        restrict().only_particles(["e-", 22]).only_particles([22])
    )
    expect(TypeError, restrict, ["e-"])
    for name in clauses:
        expect(TypeError, restrict, **{name: "e-"})
        expect(TypeError, restrict, **{name: 3})

    model = fk.Model.from_json(model_json)
    process = model.process(["scalar_0", "scalar_0"], ["scalar_0", "scalar_0"])
    vertices = ["V_3_SCALAR_000"]
    typed = process.amplitude_request(
        loops=0, restrict=restrict().only_vertices(vertices)
    )
    inline = process.amplitude_request(loops=0, only_vertices=vertices)
    assert repr(inline) == repr(typed)
    assert inline.count().diagrams == typed.count().diagrams > 0
    assert repr(
        process.amplitude_request(loops=0, only_vertices=[]).restrict()
    ) == repr(restrict(only_vertices=[]))
    assert process.amplitude_request(loops=0, only_vertices=[]).count().diagrams == 0
    forward = process.cross_section_request(loops=1, exclude_vertices=vertices)
    assert repr(forward.restrict()) == repr(restrict(exclude_vertices=vertices))
    # Unknown names are still checked against the request model.
    expect(
        fk.diagram.GenerationError,
        process.amplitude_request,
        loops=0,
        only_vertices=["X"],
    )

    # restrict= and the inline clauses are alternative spellings of one Restrict.
    for make in (process.amplitude_request, process.cross_section_request):
        for name in clauses:
            expect_message(
                TypeError,
                ["restrict=", "not both"],
                make,
                loops=1,
                restrict=restrict(),
                **{name: []},
            )
        assert repr(
            make(loops=1, restrict=typed.restrict(), only_particles=None)
        ) == repr(make(loops=1, restrict=typed.restrict()))


def check_topology_shorthands(fk):
    rules = fk.diagram.TopologyRules
    veto = fk.diagram.Veto
    bridges = fk.diagram.Bridges
    constructors = (rules, rules.amputated, rules.one_pi)
    for field in ("self_energies", "leg_insertions", "tadpoles", "snails"):
        for shorthand, typed in (
            ("all", veto.all()),
            ("massless", veto.massless()),
            ("massive", veto.massive()),
            ("none", veto()),
        ):
            for construct in constructors:
                assert repr(construct(**{field: shorthand})) == repr(
                    construct(**{field: typed})
                ), (construct, field, shorthand)
            assert repr(rules.qgraf([], **{field: shorthand})) == repr(
                rules(**{field: typed})
            )
        for construct in (*constructors, lambda **kw: rules.qgraf([], **kw)):
            for flag in (True, False):
                expect_message(
                    TypeError, ["bool", "ambiguous"], construct, **{field: flag}
                )
            expect_message(
                ValueError,
                ["'all'", "'massless'", "'massive'", "'none'"],
                construct,
                **{field: "both"},
            )
            for value in (1, object(), ["all"]):
                expect(TypeError, construct, **{field: value})

    for shorthand, typed in (
        ("any", bridges.any()),
        ("one_pi", bridges.one_pi()),
        ("one_pi_in_loops", bridges.one_pi_in_loops()),
        (0, bridges.at_most(0)),
        (2, bridges.at_most(2)),
        (Count(3), bridges.at_most(3)),
    ):
        for construct in (rules, rules.amputated):
            assert repr(construct(bridges=shorthand)) == repr(construct(bridges=typed))
    for construct in (rules, rules.amputated):
        for flag in (True, False):
            expect_message(TypeError, ["bool"], construct, bridges=flag)
        expect_message(ValueError, ["'one_pi_in_loops'"], construct, bridges="loops")
        expect(OverflowError, construct, bridges=-1)
        expect(TypeError, construct, bridges=1.0)

    assert repr(rules(one_pi=True)) == repr(rules.one_pi())
    assert repr(rules(one_pi="loops")) == repr(rules(bridges=bridges.one_pi_in_loops()))
    assert repr(rules(one_pi=False)) == repr(rules())
    assert repr(rules(one_pi=True, snails="massless")) == repr(
        rules.one_pi(snails=veto.massless())
    )
    for one_pi in (True, False, "loops"):
        for policy in ("any", 0, bridges.one_pi()):
            expect_message(
                TypeError,
                ["one_pi=", "bridges=", "not both"],
                rules,
                one_pi=one_pi,
                bridges=policy,
            )
    expect_message(ValueError, ["'loops'"], rules, one_pi="strict")
    for value in (1, 0, object()):
        expect(TypeError, rules, one_pi=value)


def check_qgraf_topology_rules(fk):
    rules = fk.diagram.TopologyRules
    veto = fk.diagram.Veto
    assert repr(rules.qgraf([])) == repr(rules())
    assert repr(rules.qgraf("onepi")) == repr(rules.one_pi())
    assert repr(rules.qgraf(("onepi",))) == repr(rules.one_pi())
    # QGRAF's onshell vetoes every leg insertion, not only GammaLoop's self-energies, and
    # its snails include the tadpoles.
    amputated = ["onshell", "notadpole", "nosnail"]
    leg_amputated = rules(leg_insertions="all", tadpoles="all", snails="all")
    assert repr(rules.qgraf(amputated)) == repr(leg_amputated)
    assert repr(rules.qgraf(amputated)) != repr(rules.amputated())
    assert repr(rules.qgraf(list(reversed(amputated)) + ["nosnail"])) == repr(
        leg_amputated
    )
    assert repr(rules.qgraf(["onshell", "nosnail"])) == repr(leg_amputated)
    assert repr(rules.qgraf("onshell")) == repr(rules(leg_insertions="all"))
    assert not rules.qgraf("onshell").self_energies.enabled()
    assert repr(rules.qgraf("notadpole")) == repr(rules(tadpoles="all"))
    assert repr(rules.qgraf("nosnail")) == repr(rules(snails="all", tadpoles="all"))
    assert repr(rules.qgraf(["onepi", "onshell", "notadpole", "nosnail"])) == repr(
        rules.one_pi(leg_insertions="all", tadpoles="all", snails="all")
    )
    # Keyword fields override the translated rules; None keeps what the options set.
    assert repr(rules.qgraf(["onepi", "nosnail"], snails="massless")) == repr(
        rules.one_pi(snails=veto.massless(), tadpoles=veto.all())
    )
    assert repr(rules.qgraf("nosnail", snails=None)) == repr(
        rules(snails="all", tadpoles="all")
    )
    assert repr(rules.qgraf("nosnail", tadpoles="none")) == repr(rules(snails="all"))
    assert repr(rules.qgraf("onshell", leg_insertions="massless")) == repr(
        rules(leg_insertions="massless")
    )
    assert repr(rules.qgraf("onepi", fermion_loops=(0, 2)).fermion_loops) == repr(
        fk.diagram.Range.between(0, 2)
    )
    assert repr(rules.qgraf(amputated, self_loops=False, max_vertices=3)) == repr(
        rules(
            leg_insertions="all",
            tadpoles="all",
            snails="all",
            self_loops=False,
            max_vertices=3,
        )
    )

    # QGRAF 3.6.10 counts: onshell removes the four snails cut off with one external leg
    # of the one-loop phi^4 four-point function, and nosnail the phi^3 tadpole, which needs
    # zero-flow edges.
    legs = fk.Model.phi4().process(["phi"], ["phi"] * 3)
    assert len(legs.generate_diagrams(loops=1, numerators=False)) == 7
    for onshell in (
        legs.generate_diagrams(loops=1, qgraf="onshell", numerators=False),
        legs.amplitude_request(loops=1).leg_insertions().generate(),
    ):
        assert len(onshell) == 3
    # GammaLoop's self-energy veto keeps them: their snails carry no leg momentum.
    assert (
        len(legs.generate_diagrams(loops=1, self_energies="all", numerators=False)) == 7
    )
    # A snail at a vertex holding two legs is not an insertion on one leg.
    two_point = fk.Model.phi4().process(["phi"], ["phi"])
    assert (
        len(two_point.generate_diagrams(loops=1, qgraf="onshell", numerators=False))
        == 1
    )
    assert (
        len(two_point.generate_diagrams(loops=1, qgraf="nosnail", numerators=False))
        == 0
    )
    cubic = fk.Model.phi3().process(["phi"], ["phi"])
    counts = [
        len(
            cubic.generate_diagrams(
                loops=1, zero_flow_edges=True, numerators=False, **kw
            )
        )
        for kw in ({}, {"qgraf": "nosnail"}, {"qgraf": "onshell"})
    ]
    assert counts == [2, 1, 2], counts

    # The options QGRAF 3.6.10 accepts without a topology-rule equivalent.
    for option, fragments in (
        (
            "nosigma",
            [
                "'nosigma'",
                "external legs and on internal propagators",
                "leg_insertions",
                "'onshell'",
                "select hook",
            ],
        ),
        ("sigma", ["'sigma'", "internal propagator", "select hook"]),
        ("onepr", ["'onepr'", "select hook"]),
        ("offshell", ["'offshell'", "select hook"]),
        ("tadpole", ["'tadpole'", "'notadpole'", "select hook"]),
        ("snail", ["'snail'", "select hook"]),
        ("floop", ["'floop'", "odd number of vertices", "Furry", "fermion_loops=0"]),
        ("notfloop", ["'notfloop'", "select hook"]),
        ("simple", ["'simple'", "graph property", "select hook"]),
        ("notsimple", ["'notsimple'", "graph property", "select hook"]),
        ("bipart", ["'bipart'", "graph property", "select hook"]),
        ("nonbipart", ["'nonbipart'", "graph property", "select hook"]),
        ("cycli", ["'cycli'", "graph property", "select hook"]),
        ("cyclr", ["'cyclr'", "graph property", "select hook"]),
        ("topol", ["'topol'", "request.generate().skeletons"]),
        (
            "bogus",
            [
                "'bogus'",
                "'onepi'",
                "'onshell'",
                "'notadpole'",
                "'nosnail'",
            ],
        ),
        # QGRAF's spellings are exact; abbreviations and invented converses are unknown.
        ("notadpol", ["unknown QGRAF option 'notadpol'", "'notadpole'"]),
        ("tadpol", ["unknown QGRAF option 'tadpol'", "'notadpole'"]),
        ("nofloop", ["unknown QGRAF option 'nofloop'", "'nosnail'"]),
        # QGRAF 3.6.10 rejects 'noloop'.
        ("noloop", ["unknown QGRAF option 'noloop'", "'onepi'"]),
    ):
        expect_message(ValueError, fragments, rules.qgraf, option)
        expect_message(ValueError, fragments, rules.qgraf, ["onepi", option])
    for value in (3, [1], ["onepi", None], object()):
        expect(TypeError, rules.qgraf, value)
    expect(TypeError, rules.qgraf)


def check_inline_topology_keywords(fk):
    rules = fk.diagram.TopologyRules
    veto = fk.diagram.Veto
    process = fk.Model.phi4().process(["phi", "phi"], ["phi", "phi"])

    def topology(**keywords):
        return repr(process.amplitude_request(loops=1, **keywords).topology())

    for keywords, typed in (
        ({"one_pi": True}, rules.one_pi()),
        ({"one_pi": "loops"}, rules(one_pi="loops")),
        ({"one_pi": False}, rules()),
        ({"amputated": True}, rules.amputated()),
        ({"amputated": False}, rules()),
        ({"amputated": False, "tadpoles": "all"}, rules(tadpoles=veto.all())),
        (
            {"amputated": True, "snails": "massless"},
            rules.amputated(snails=veto.massless()),
        ),
        (
            {"amputated": True, "one_pi": True},
            rules.amputated(bridges=fk.diagram.Bridges.one_pi()),
        ),
        ({"amputated": True, "bridges": 1}, rules.amputated(bridges=1)),
        ({"qgraf": ["onepi", "nosnail"]}, rules.qgraf(["onepi", "nosnail"])),
        (
            {"qgraf": "onshell", "snails": "massless"},
            rules.qgraf("onshell", snails="massless"),
        ),
        ({"qgraf": "onshell"}, rules(leg_insertions=veto.all())),
        ({"leg_insertions": "massive"}, rules(leg_insertions=veto.massive())),
        (
            {"qgraf": "notadpole", "fermion_loops": 1},
            rules(tadpoles="all", fermion_loops=1),
        ),
        (
            {
                "bridges": "one_pi_in_loops",
                "self_loops": False,
                "zero_flow_edges": True,
                "max_vertices": 4,
                "self_energies": "massive",
                "fermion_loops": 0,
                "factorized_loops": (0, 1),
            },
            rules(
                bridges=fk.diagram.Bridges.one_pi_in_loops(),
                self_loops=False,
                zero_flow_edges=True,
                max_vertices=4,
                self_energies=veto.massive(),
                fermion_loops=0,
                factorized_loops=(0, 1),
            ),
        ),
    ):
        assert topology(**keywords) == repr(typed), keywords
    # The inline spelling generates the same diagrams as the explicit TopologyRules.
    one_pi = process.amplitude_request(loops=1, one_pi=True)
    assert repr(one_pi) == repr(
        process.amplitude_request(loops=1, topology=rules.one_pi())
    )
    assert one_pi.count().diagrams == 3
    assert repr(process.amplitude_request(loops=1)) == repr(
        process.amplitude_request(loops=1, topology=None, one_pi=None, amputated=None)
    )

    inline = {
        "one_pi": False,
        "amputated": False,
        "qgraf": [],
        "bridges": "any",
        "self_loops": True,
        "zero_flow_edges": False,
        "max_vertices": 4,
        "self_energies": "none",
        "leg_insertions": "none",
        "tadpoles": "none",
        "snails": "none",
        "fermion_loops": (0, None),
        "factorized_loops": (0, None),
    }
    for make in (process.amplitude_request, process.cross_section_request):
        for name, value in inline.items():
            if make == process.cross_section_request and name == "one_pi":
                continue
            # Any non-None inline field conflicts with topology=, even a default value.
            expect_message(
                TypeError,
                ["topology=", "not both"],
                make,
                loops=1,
                topology=rules(),
                **{name: value},
            )
        assert repr(make(loops=1, topology=rules.amputated(), snails=None)) == repr(
            make(loops=1, topology=rules.amputated())
        )
        for name in ("amputated", "bridges"):
            expect_message(
                TypeError,
                ["qgraf=", "not with"],
                make,
                loops=1,
                qgraf="nosnail",
                **{name: inline[name]},
            )
        expect_message(ValueError, ["'nosigma'"], make, loops=1, qgraf="nosigma")
    expect_message(
        TypeError,
        ["qgraf=", "not with"],
        process.amplitude_request,
        loops=1,
        qgraf=[],
        one_pi=True,
    )
    expect_message(
        TypeError,
        ["one_pi=", "bridges="],
        process.amplitude_request,
        loops=1,
        one_pi=True,
        bridges=0,
    )
    # Cross sections omit one_pi=: 1PI forward graphs lose their physical s-channel bridges.
    for make in (process.cross_section_request, process.cross_section):
        expect(TypeError, make, loops=1, one_pi=True)
    forward = process.cross_section_request(
        loops=1, amputated=True, bridges="one_pi_in_loops"
    )
    assert repr(forward.topology()) == repr(
        rules.amputated(bridges=fk.diagram.Bridges.one_pi_in_loops())
    )


def check_inline_threads(fk):
    model = fk.Model.qed()
    request = model.process(["e-", "e+"], ["a", "a"]).amplitude_request(loops=0)
    run = fk.diagram.Run(threads=1)

    def summary(diagrams):
        return [(diagram.name, diagram.id) for diagram in diagrams]

    generated = request.generate(threads=1)
    assert len(generated) == len(request.generate(run=run)) == 2
    assert request.count(threads=2).diagrams == request.count(run=run).diagrams
    built = request.generate_diagrams(name_prefix="D", threads=1)
    assert summary(built) == summary(
        request.generate_diagrams(name_prefix="D", run=run)
    )
    routed = generated.route(name_prefix="D", threads=1)
    assert len(routed) == len(generated.route(name_prefix="D", run=run))
    assert summary(
        generated.apply_feynman_rules(name_prefix="D", threads=1)
    ) == summary(built)
    selection = fk.diagram.Selection()
    assert len(routed.select(selection, threads=1)) == len(routed)
    assert summary(routed.apply_feynman_rules(threads=1)) == summary(built)
    assert len(built.select(selection, threads=1)) == len(built)
    grouping = fk.diagram.Grouping("identical")
    assert len(built.group(grouping, threads=1)) == len(built.group(grouping, run=run))
    assert len(built.group("identical", threads=1)) == len(
        built.group(grouping, run=run)
    )

    staged = (
        (request.generate, ()),
        (request.count, ()),
        (request.generate_diagrams, ()),
        (generated.route, ()),
        (generated.apply_feynman_rules, ()),
        (routed.select, (selection,)),
        (routed.apply_feynman_rules, ()),
        (built.select, (selection,)),
        (built.group, (grouping,)),
    )
    for method, args in staged:
        expect_message(
            TypeError,
            ["run=", "threads=", "not both"],
            method,
            *args,
            run=run,
            threads=1,
        )
        # threads= is validated exactly as Run(threads=...).
        expect_message(
            ValueError, ["threads must be positive"], method, *args, threads=0
        )
        for flag in (True, False):
            expect(TypeError, method, *args, threads=flag)
        expect(OverflowError, method, *args, threads=-1)
        method(*args, run=run, threads=None)
    expect_message(ValueError, ["threads must be positive"], fk.diagram.Run, threads=0)
    for flag in (True, False):
        expect(TypeError, fk.diagram.Run, threads=flag)
    expect(OverflowError, fk.diagram.Run, threads=-1)


def check_sector_models(fk):
    error = fk.model.ModelError

    def names(model):
        return sorted(particle.name for particle in model.particles)

    # quarks= keeps gluons, ghosts and the listed flavors with their antiquarks.
    down = fk.Model.qcd(quarks=["d"])
    assert names(down) == ["d", "d~", "g", "ghG", "ghG~"]
    assert names(fk.Model.qcd(quarks=["d~", "d"])) == names(down)
    assert names(fk.Model.qcd(quarks=[down.particle("d"), 1])) == names(down)
    assert names(fk.Model.qcd(quarks=[])) == names(fk.Model.yang_mills())
    assert names(fk.Model.qcd(quarks=None)) == names(fk.Model.qcd())
    assert names(fk.Model.qcd(quarks=["u", "d", "s"])) == [
        "d",
        "d~",
        "g",
        "ghG",
        "ghG~",
        "s",
        "s~",
        "u",
        "u~",
    ]
    # fermions= keeps the photon and the listed charged fermions with antiparticles.
    assert names(fk.Model.qed(fermions=["e-"])) == ["a", "e+", "e-"]
    assert names(fk.Model.qed(fermions=["mu+", "t"])) == ["a", "mu+", "mu-", "t", "t~"]
    assert names(fk.Model.qed(fermions=[])) == ["a"]
    assert names(fk.Model.qed(fermions=None)) == names(fk.Model.qed())

    # massless= zeroes all kept fermions, the listed ones, or none.
    top = fk.Model.qcd(quarks=["t"])
    assert not top.particle("t").is_massless
    assert not fk.Model.qcd(quarks=["t"], massless=False).particle("t").is_massless
    assert not fk.Model.qcd(quarks=["t"], massless=None).particle("t").is_massless
    assert fk.Model.qcd(quarks=["t"], massless=True).particle("t~").is_massless
    assert fk.Model.qcd(quarks=["t"], massless=["t"]).particle("t").is_massless
    assert all(
        particle.is_massless
        for particle in fk.Model.qcd(massless=True).particles
        if particle.name in ("b", "t")
    )
    leptons = fk.Model.qed(fermions=["e-", "ta-"], massless=["e-"])
    assert leptons.particle("e-").is_massless
    assert not leptons.particle("ta-").is_massless
    assert all(
        particle.is_massless
        for particle in fk.Model.qed(fermions=["ta-"], massless=True).particles
    )

    # Particles a sector cannot keep, unknown names and foreign massless names are ModelErrors.
    for particle, fragment in (("e-", "not a quark"), ("g", "not a quark")):
        expect_message(error, [particle, fragment], fk.Model.qcd, quarks=[particle])
    for particle, fragment in (
        ("a", "not a charged fermion"),
        ("ve", "not a charged fermion"),
    ):
        expect_message(error, [particle, fragment], fk.Model.qed, fermions=[particle])
    expect(error, fk.Model.qcd, quarks=["zz"])
    expect(error, fk.Model.qed, fermions=[999999])
    expect(error, fk.Model.qcd, quarks=["d"], massless=["e-"])
    for value in ("d", 3, [1.5], [None]):
        expect(TypeError, fk.Model.qcd, quarks=value)
    for value in (1, "d", [object()]):
        expect(TypeError, fk.Model.qed, fermions=["e-"], massless=value)
    # Python bools are ints, but True must not select PDG code 1, the down quark.
    for flag in (True, False):
        expect_message(TypeError, ["bool"], fk.Model.qcd, quarks=[flag])
        expect_message(TypeError, ["bool"], fk.Model.qed, fermions=[flag])
        expect_message(TypeError, ["bool"], fk.Model.qcd, massless=[flag])
        expect_message(TypeError, ["bool"], fk.Model.qed, massless=["e-", flag])
        expect_message(TypeError, ["bool"], fk.diagram.ParticleSelector.by_pdg, flag)
        expect_message(TypeError, ["bool"], fk.Model.qcd().particle_by_pdg, flag)
    process = fk.Model.qed().process(["e-", "e+"], ["a", "a"])
    for keyword in ("only_particles", "exclude_particles"):
        expect_message(
            TypeError, ["bool"], process.amplitude_request, loops=0, **{keyword: [True]}
        )
        expect_message(TypeError, ["bool"], fk.diagram.Restrict, **{keyword: [True]})
    expect_message(TypeError, ["bool"], fk.Model.qed().process, [True], ["a"])
    expect_message(TypeError, ["bool"], fk.Model.qed().with_massless, [True])
    # Top-level massless=True and massless=False still choose every kept fermion or none.
    assert fk.Model.qcd(quarks=["b"], massless=True).particle("b").is_massless
    assert fk.Model.qed(fermions=["mu-"], massless=True).particle("mu+").is_massless
    assert (
        not fk.Model.qed(fermions=["mu-"], massless=False).particle("mu-").is_massless
    )


def check_eager_process_methods(fk):
    process = fk.Model.qed().process(["e-", "e+"], ["a", "a"])

    def summary(diagrams):
        return [(diagram.name, diagram.id) for diagram in diagrams]

    # The method name says what comes back: Feynman diagrams, compact diagrams or an amplitude.
    diagrams = process.generate_diagrams(loops=0, name_prefix="D")
    assert type(diagrams) is fk.diagram.FeynmanDiagramSet
    assert len(diagrams) == 2 and all(d.name.startswith("D") for d in diagrams)
    request = process.amplitude_request(loops=0)
    assert type(request) is fk.diagram.AmplitudeRequest
    assert summary(diagrams) == summary(request.generate_diagrams(name_prefix="D"))
    assert summary(diagrams) == summary(
        request.generate(numerators=True, name_prefix="D")
    )
    compact = process.generate_diagrams(loops=0, numerators=False)
    assert type(compact) is fk.diagram.DiagramSet and len(compact) == 2
    assert type(request.generate()) is fk.diagram.DiagramSet
    assert type(request.generate(numerators=False)) is fk.diagram.DiagramSet
    # Numerator settings only make sense when numerators are constructed; the default
    # filter_zero_color=False is no setting.
    assert type(request.generate(filter_zero_color=False)) is fk.diagram.DiagramSet
    assert (
        type(
            process.generate_diagrams(
                loops=0, numerators=False, filter_zero_color=False
            )
        )
        is fk.diagram.DiagramSet
    )
    numerator_fields = (
        {"name_prefix": "D"},
        {"filter_zero_color": True},
        {"loop_momentum_bases": []},
        {"prefactor": fk.diagram.NumeratorOptions().prefactor},
        {"projector": fk.diagram.NumeratorOptions().prefactor},
    )
    for fields in numerator_fields:
        expect_message(
            TypeError,
            ["numerators=True"],
            process.generate_diagrams,
            loops=0,
            numerators=False,
            **fields,
        )
        expect_message(TypeError, ["numerators=True"], request.generate, **fields)
    expect(TypeError, process.generate_diagrams, loops=0, numerators=1)
    # The shorthand methods take inline fields only, never option objects.
    numerator_options = fk.diagram.NumeratorOptions()
    expect(TypeError, process.generate_diagrams, loops=0, options=numerator_options)
    expect(TypeError, request.generate, numerators=True, options=numerator_options)

    amplitude = process.amplitude(loops=0, name_prefix="D")
    assert type(amplitude) is fk.Amplitude
    assert summary(amplitude.diagrams) == summary(diagrams)
    reference = diagrams.to_amplitude().expression().to_expression()
    assert amplitude.expression().to_expression() == reference
    assert request.amplitude(name_prefix="D").expression().to_expression() == reference
    assert (
        process.amplitude(loops=0, dimension=4).expression().to_expression()
        == diagrams.to_amplitude(dimension=4).expression().to_expression()
        == request.amplitude(dimension=4).expression().to_expression()
        == diagrams.to_amplitude(fk.amplitude.AmplitudeOptions(dimension=4))
        .expression()
        .to_expression()
    )
    options = fk.amplitude.AmplitudeOptions(dimension=4)
    for make in (process.amplitude, request.amplitude):
        kwargs = {"loops": 0} if make == process.amplitude else {}
        expect(TypeError, make, amplitude_options=options, **kwargs)
        expect(TypeError, make, options=fk.diagram.NumeratorOptions(), **kwargs)

    # Cross sections build Feynman diagrams by default; one_pi= stays amplitude-only.
    scalar = fk.Model.qed(fermions=["e-"]).process(["e-", "e+"], ["a", "a"])
    cuts = fk.diagram.Cuts(blobs=1, spectators=0)
    forward = scalar.cross_section(loops=1, cuts=cuts, max_vertices=4, name_prefix="S")
    assert type(forward) is fk.diagram.FeynmanDiagramSet and len(forward) > 0
    assert all(d.name.startswith("S") for d in forward)
    sliced = scalar.cross_section(loops=1, cuts=cuts, max_vertices=4, numerators=False)
    assert type(sliced) is fk.diagram.DiagramSet and len(sliced) == len(forward)
    expect_message(
        TypeError,
        ["numerators=True"],
        scalar.cross_section,
        loops=1,
        numerators=False,
        name_prefix="S",
    )
    cross_request = scalar.cross_section_request(loops=1, cuts=cuts, max_vertices=4)
    assert type(cross_request) is fk.diagram.CrossSectionRequest
    assert summary(cross_request.generate_diagrams(name_prefix="S")) == summary(forward)
    assert not hasattr(cross_request, "one_pi") and not hasattr(
        cross_request, "amplitude"
    )
    assert not hasattr(fk.diagram, "Request") and not hasattr(
        fk.diagram, "BuiltDiagramSet"
    )


def check_fluent_requests(fk):
    rules = fk.diagram.TopologyRules
    process = fk.Model.phi4().process(["phi", "phi"], ["phi", "phi"])
    base = process.amplitude_request(loops=1)
    before = repr(base)

    # Each refinement returns a new request of the same class and leaves the receiver unchanged.
    refined = base.one_pi()
    assert type(refined) is fk.diagram.AmplitudeRequest and refined is not base
    assert repr(base) == before
    assert repr(refined.topology()) == repr(rules.one_pi())
    assert repr(base.one_pi("loops").topology()) == repr(rules(one_pi="loops"))
    assert repr(base.one_pi(False).topology()) == repr(base.topology())
    assert refined.count().diagrams == 3

    # Fluent chains equal the creation keywords they spell.
    for chained, keywords in (
        (base.snails(), {"snails": "all"}),
        (base.snails("massless"), {"snails": "massless"}),
        (
            base.tadpoles().self_energies("massive"),
            {"tadpoles": "all", "self_energies": "massive"},
        ),
        (base.leg_insertions(), {"leg_insertions": "all"}),
        (base.leg_insertions("massless"), {"leg_insertions": "massless"}),
        (base.amputated(), {"amputated": True}),
        (base.qgraf(["onepi", "nosnail"]), {"qgraf": ["onepi", "nosnail"]}),
        (base.bridges(0), {"bridges": 0}),
        (
            base.self_loops(False).zero_flow_edges(True),
            {"self_loops": False, "zero_flow_edges": True},
        ),
        (base.max_vertices(2), {"max_vertices": 2}),
        (
            base.fermion_loops(0).factorized_loops((0, 1)),
            {"fermion_loops": 0, "factorized_loops": (0, 1)},
        ),
        (base.one_pi().snails(), {"one_pi": True, "snails": "all"}),
        (base.amputated().one_pi(), {"amputated": True, "one_pi": True}),
    ):
        assert repr(chained) == repr(process.amplitude_request(loops=1, **keywords)), (
            keywords
        )
    assert repr(base.topology(rules.amputated())) == repr(base.amputated())
    # topology() replaces; the field refinements extend the current rules.
    assert repr(base.one_pi().topology(rules()).topology()) == repr(rules())
    assert repr(base.one_pi().max_vertices(2).topology()) == repr(
        rules.one_pi(max_vertices=2)
    )

    # Restriction clauses accumulate across calls and merge into restrict=.
    model = fk.Model.standard_model()
    annihilation = model.process(["e-", "e+"], ["a", "a"])
    sm = annihilation.amplitude_request(loops=0)
    narrowed = sm.exclude_particles(["mu-"]).exclude_particles(["ta-"])
    assert repr(narrowed.restrict()) == repr(
        fk.diagram.Restrict().exclude_particles(["mu-"]).exclude_particles(["ta-"])
    )
    assert repr(narrowed) == repr(
        annihilation.amplitude_request(
            loops=0,
            restrict=fk.diagram.Restrict()
            .exclude_particles(["mu-"])
            .exclude_particles(["ta-"]),
        )
    )
    merged = sm.restrict(fk.diagram.Restrict(only_particles=["e-"])).only_particles(
        [22]
    )
    assert repr(merged.restrict()) == repr(
        fk.diagram.Restrict(only_particles=["e-"]).only_particles([22])
    )
    assert repr(
        sm.only_vertices(["V_98"]).exclude_vertices(["V_99"]).restrict()
    ) == repr(fk.diagram.Restrict(only_vertices=["V_98"], exclude_vertices=["V_99"]))
    assert repr(sm.restrict()) == repr(fk.diagram.Restrict())
    assert sm.only_particles(["e-", 22]).count().diagrams == 2
    assert sm.only_particles([]).count().diagrams == 0
    expect(fk.diagram.GenerationError, sm.only_vertices, ["no_such_vertex"])

    # orders() and symmetrize() read without an argument and refine with one.
    assert repr(sm.orders()) == repr(fk.diagram.Orders())
    ordered = sm.orders({"QED": 2})
    assert repr(ordered.orders()) == repr(fk.diagram.Orders(plain={"QED": 2}))
    assert repr(ordered) == repr(
        annihilation.amplitude_request(loops=0, orders={"QED": 2})
    )
    assert ordered.count().diagrams == 2 and sm.orders({"QED": 0}).count().diagrams == 0
    symmetric = fk.diagram.Symmetrize(final_state=True)
    assert repr(sm.symmetrize(symmetric).symmetrize()) == repr(symmetric)
    # Without an argument (or with None) an accessor reads instead of refining.
    assert (
        repr(sm.symmetrize(None))
        == repr(sm.symmetrize())
        == repr(fk.diagram.Symmetrize())
    )
    assert repr(sm.orders(None)) == repr(sm.orders())

    # Hooks, heredity checks and class dressings survive every refinement.
    hooked = process.amplitude_request(loops=1)
    seen = []

    @hooked.select
    def reject(view):
        seen.append(view.n_vertices)
        return False

    hooked.check_heredity = True
    hooked.class_dressings = True
    chained = hooked.one_pi().snails().max_vertices(4).orders({}).exclude_particles([])
    assert chained.check_heredity and chained.class_dressings
    assert len(chained.generate()) == 0 and seen
    assert len(chained.generate_diagrams()) == 0
    assert len(hooked.one_pi().generate()) == 0
    assert len(process.amplitude_request(loops=1).one_pi().generate()) == 3
    # Later refinements do not leak back into the request that registered the hook.
    hooked.check_heredity = False
    assert chained.check_heredity and not hooked.check_heredity

    # The refined request still runs every execution method.
    request = process.amplitude_request(loops=1).one_pi().snails()
    assert request.count().complete
    request.explain()
    assert len(request.generate()) == request.count().diagrams == 3
    built = request.generate_diagrams(name_prefix="D")
    assert type(built) is fk.diagram.FeynmanDiagramSet and len(built) == 3
    assert type(request.amplitude(name_prefix="D")) is fk.Amplitude

    # Cross-section requests share the refinements and add cuts().
    annihilation = fk.Model.qed(fermions=["e-"]).process(["e-", "e+"], ["a", "a"])
    cross = annihilation.cross_section_request(loops=1).max_vertices(4)
    assert type(cross.snails()) is fk.diagram.CrossSectionRequest
    assert repr(cross.cuts()) == repr(fk.diagram.Cuts())
    one_cut = fk.diagram.Cuts(blobs=1, spectators=0)
    cut = cross.cuts(one_cut)
    assert repr(cut.cuts()) == repr(one_cut) and repr(cross.cuts()) == repr(
        fk.diagram.Cuts()
    )
    assert repr(cut) == repr(
        annihilation.cross_section_request(loops=1, cuts=one_cut, max_vertices=4)
    )
    assert (
        cut.count().diagrams == len(cut.generate()) == len(cut.generate_diagrams()) > 0
    )

    # Accessors and refinements validate their arguments like the creation keywords.
    expect(OverflowError, base.max_vertices, -1)
    for method, value in (
        (base.max_vertices, True),
        (base.snails, True),
        (base.leg_insertions, True),
        (base.bridges, True),
        (base.one_pi, 1),
        (base.fermion_loops, True),
        (base.qgraf, 3),
        (base.only_particles, "phi"),
        (base.orders, 3),
        (base.topology, 3),
    ):
        expect(TypeError, method, value)
    expect_message(ValueError, ["'nosigma'"], base.qgraf, "nosigma")
    expect_message(ValueError, ["'loops'"], base.one_pi, "strict")


def check_feynman_rule_stages(fk):
    process = fk.Model.qed().process(["e-", "e+"], ["a", "a"])
    compact = process.amplitude_request(loops=0).generate()

    def summary(diagrams):
        return [(diagram.name, diagram.id) for diagram in diagrams]

    # Feynman rules apply to compact or routed diagrams and give the same Feynman diagrams.
    direct = compact.apply_feynman_rules(name_prefix="D")
    assert type(direct) is fk.diagram.FeynmanDiagramSet
    routed = compact.route(name_prefix="D")
    assert type(routed) is fk.diagram.RoutedSet
    staged = routed.apply_feynman_rules()
    assert type(staged) is fk.diagram.FeynmanDiagramSet
    assert summary(direct) == summary(staged)
    assert summary(direct) == summary(
        compact.apply_feynman_rules(fk.diagram.NumeratorOptions(name_prefix="D"))
    )
    assert summary(routed.apply_feynman_rules(threads=1)) == summary(direct)
    assert not hasattr(compact, "build") and not hasattr(routed, "numerators")
    assert not hasattr(direct, "into_amplitude")

    # to_amplitude takes AmplitudeOptions or its dimension=/real= fields, never both.
    expression = direct.to_amplitude().expression().to_expression()
    options = fk.amplitude.AmplitudeOptions(dimension=4)
    assert (
        direct.to_amplitude(dimension=4).expression().to_expression()
        == direct.to_amplitude(options).expression().to_expression()
        == direct.to_amplitude(options=options).expression().to_expression()
    )
    assert direct.to_amplitude(real=[]).expression().to_expression() == expression
    for fields in ({"dimension": 4}, {"real": []}):
        expect_message(
            TypeError,
            ["AmplitudeOptions", "not both"],
            direct.to_amplitude,
            options,
            **fields,
        )
