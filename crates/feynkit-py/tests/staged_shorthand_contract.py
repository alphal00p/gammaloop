"""Native contract for plain Python shorthands of the typed staged-generation inputs."""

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
        lambda value: fk.TopologyRules(fermion_loops=value).fermion_loops,
        lambda value: fk.TopologyRules(factorized_loops=value).factorized_loops,
        lambda value: fk.TopologyRules.amputated(fermion_loops=value).fermion_loops,
        lambda value: fk.Cuts(blobs=value).blobs,
        lambda value: fk.Cuts(spectators=value).spectators,
        lambda value: fk.CutAmplitude(loops=value).loops,
    )
    # Each shorthand is exactly the typed Range it abbreviates, including empty intervals.
    for shorthand, typed in (
        (0, fk.Range.exact(0)),
        (Count(2), fk.Range.exact(2)),
        ((1, 3), fk.Range.between(1, 3)),
        ((Count(1), Count(3)), fk.Range.between(1, 3)),
        ((2, None), fk.Range.at_least(2)),
        ((0, 0), fk.Range.exact(0)),
        ((3, 1), fk.Range.between(3, 1)),
        (fk.Range.at_most(4), fk.Range.at_most(4)),
    ):
        for construct in constructors:
            assert repr(construct(shorthand)) == repr(typed), (shorthand, typed)
        assert repr(
            fk.Orders(plain={"QED": shorthand}, squared={"QCD": shorthand})
        ) == repr(fk.Orders(plain={"QED": typed}, squared={"QCD": typed}))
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
                lambda value: fk.TopologyRules.amputated(factorized_loops=value),
                lambda value: fk.Orders(plain={"QED": value}),
                lambda value: fk.Orders(squared={"QED": value}),
                lambda value: fk.CutAmplitude(orders={"QED": value}),
            ):
                expect(error, make, value)

    # A bare mapping is unambiguously plain orders; squared bounds need an explicit Orders.
    plain = {"QED": 2, "QCD": (1, None)}
    typed = fk.Orders(plain={"QED": fk.Range.exact(2), "QCD": fk.Range.at_least(1)})
    assert repr(fk.CutAmplitude(orders=plain).orders) == repr(typed)
    assert repr(fk.CutAmplitude(orders=UserDict(plain)).orders) == repr(typed)
    assert repr(fk.CutAmplitude(orders=typed).orders) == repr(typed)
    assert repr(fk.CutAmplitude(orders={}).orders) == repr(fk.Orders())
    assert repr(
        fk.Orders(
            plain=UserDict({"QED": 2}),
            squared=UserDict({"QCD": (0, 2)}),
            perturbative=UserDict({"QCD": 1}),
        )
    ) == repr(
        fk.Orders(plain={"QED": 2}, squared={"QCD": (0, 2)}, perturbative={"QCD": 1})
    )
    for value in (3, ["QED"], "QED", {"QED": True}, UserDict({"QED": True}), {1: 2}):
        expect(TypeError, fk.CutAmplitude, orders=value)
    expect(TypeError, fk.Orders, perturbative=UserDict({"QCD": True}))
    expect(OverflowError, fk.Orders, perturbative=UserDict({"QCD": -1}))


def check_topology_presets(fk):
    default = fk.TopologyRules()
    assert not default.self_energies.enabled()
    assert not default.tadpoles.enabled() and not default.snails.enabled()
    amputated = fk.TopologyRules.amputated()
    typed = fk.TopologyRules(
        self_energies=fk.Veto.all(), tadpoles=fk.Veto.all(), snails=fk.Veto.all()
    )
    assert repr(amputated) == repr(typed)
    assert amputated.self_loops and not amputated.zero_flow_edges
    assert amputated.max_vertices is None and 7 in amputated.fermion_loops
    # None keeps the preset's veto; an explicit Veto replaces it.
    assert repr(fk.TopologyRules.amputated(snails=None)) == repr(amputated)
    relaxed = fk.TopologyRules.amputated(
        tadpoles=fk.Veto(), snails=fk.Veto.massless(), self_loops=False, max_vertices=3
    )
    assert repr(relaxed) == repr(
        fk.TopologyRules(
            self_energies=fk.Veto.all(),
            tadpoles=fk.Veto(),
            snails=fk.Veto.massless(),
            self_loops=False,
            max_vertices=3,
        )
    )
    for value in (True, False):
        expect(TypeError, fk.TopologyRules, max_vertices=value)
        expect(TypeError, fk.TopologyRules.amputated, max_vertices=value)
    expect(OverflowError, fk.TopologyRules, max_vertices=-1)
    expect(OverflowError, fk.TopologyRules.amputated, max_vertices=-1)


def check_naming_shorthand(fk):
    assert repr(fk.NumeratorOptions(naming="D").naming) == repr(fk.Naming.named("D"))
    assert repr(fk.NumeratorOptions(naming=fk.Naming.named("D")).naming) == repr(
        fk.Naming.named("D")
    )
    assert repr(fk.NumeratorOptions(naming=None).naming) == repr(fk.Naming.none())
    assert repr(fk.NumeratorOptions().naming) == repr(fk.Naming.none())
    for value in (1, True, ["D"]):
        expect(TypeError, fk.NumeratorOptions, naming=value)


def check_request_shorthands(fk, model_json):
    model = fk.Model.from_json(model_json)
    process = model.process(["scalar_0", "scalar_0"], ["scalar_0", "scalar_0"])
    restrict = fk.Restrict().only_vertices(["V_3_SCALAR_000"])

    def amplitude(**criteria):
        return process.amplitude(restrict=restrict, **criteria)

    # Loop shorthands take the request's own domain; explicit Loops keep and validate theirs.
    for shorthand, low, high in ((0, 0, 0), (Count(1), 1, 1), ((0, 1), 0, 1)):
        assert repr(amplitude(loops=shorthand).loops) == repr(
            fk.Loops.total((low, high))
        )
        forward = process.cross_section(loops=shorthand)
        assert repr(forward.loops) == repr(fk.Loops.forward((low, high)))
    assert repr(amplitude(loops=fk.Loops.total(0)).loops) == repr(fk.Loops.total(0))
    expect(fk.GenerationError, amplitude, loops=fk.Loops.forward(0))
    expect(fk.GenerationError, process.cross_section, loops=fk.Loops.total(1))
    for value in (False, True, (False, 1), (0, True), "1", None):
        expect(TypeError, amplitude, loops=value)
        expect(TypeError, process.cross_section, loops=value)
    for value in ((1, 0), (0, None)):
        expect(ValueError, amplitude, loops=value)
        expect(ValueError, process.cross_section, loops=value)
    # The loop domain stays explicit: loops is required.
    expect(TypeError, process.amplitude)
    expect(TypeError, process.cross_section)

    # A bare order mapping is Orders(plain=...); explicit Orders keep squared/perturbative bounds.
    short = amplitude(loops=0, orders={"QCD": (0, 4)})
    short_mapping = amplitude(loops=0, orders=UserDict({"QCD": (0, 4)}))
    typed = amplitude(
        loops=fk.Loops.total(0), orders=fk.Orders(plain={"QCD": fk.Range.at_most(4)})
    )
    assert repr(short) == repr(short_mapping) == repr(typed)
    assert short.count().diagrams == typed.count().diagrams == 3
    squared = fk.Orders().squared_exact("QCD", 4)
    assert repr(amplitude(loops=0, orders=squared).orders) == repr(squared)
    perturbative = fk.Orders().perturbative("QCD", 1)
    assert repr(process.cross_section(loops=1, orders=perturbative).orders) == repr(
        perturbative
    )
    for value in ({"QCD": False}, {"QCD": (True, 2)}, 3):
        expect(TypeError, amplitude, loops=0, orders=value)
    expect(fk.GenerationError, amplitude, loops=0, orders=perturbative)


def check_inline_numerator_options(fk):
    model = fk.Model.qed()
    request = model.process(["e-", "e+"], ["a", "a"]).amplitude(loops=0)
    discovered = request.generate()
    typed = discovered.build(fk.NumeratorOptions(naming=fk.Naming.named("D")))

    def summary(built):
        return [(diagram.name, diagram.id) for diagram in built]

    assert len(typed) == 2 and all(diagram.name.startswith("D") for diagram in typed)
    assert summary(discovered.build(naming="D")) == summary(typed)
    assert summary(discovered.build(naming=fk.Naming.named("D"))) == summary(typed)
    assert summary(request.build(naming="D")) == summary(typed)
    assert summary(request.build(fk.NumeratorOptions(naming="D"))) == summary(typed)
    routed = discovered.route(naming="D").numerators()
    assert summary(routed) == summary(typed)
    # Inline route() forwards numerator fields such as prefactor observably to construction.
    scaled_factor = fk.NumeratorOptions().prefactor + fk.NumeratorOptions().prefactor
    routed_scaled = discovered.route(prefactor=scaled_factor, naming="D").numerators()
    typed_scaled = discovered.build(
        fk.NumeratorOptions(prefactor=scaled_factor, naming="D")
    )
    scaled_expr = routed_scaled.into_amplitude().expression().to_expression()
    typed_scaled_expr = typed_scaled.into_amplitude().expression().to_expression()
    unit_expr = typed.into_amplitude().expression().to_expression()
    assert scaled_expr == typed_scaled_expr and scaled_expr != unit_expr
    # Names stay an explicit demand.
    assert all(diagram.name is None for diagram in discovered.build())
    assert all(
        diagram.name is None for diagram in request.build(filter_zero_color=False)
    )
    # Boolean edge indices are rejected in loop_momentum_bases both on NumeratorOptions and inline.
    for bad_edge in (True, False):
        bad_bases = [("D0", [bad_edge])]
        expect(TypeError, fk.NumeratorOptions, loop_momentum_bases=bad_bases)
        expect(TypeError, discovered.route, loop_momentum_bases=bad_bases)
        expect(TypeError, discovered.build, loop_momentum_bases=bad_bases)
        expect(TypeError, request.build, loop_momentum_bases=bad_bases)

    options = fk.NumeratorOptions(naming="D")
    inline = (
        {"naming": "D"},
        {"naming": None, "filter_zero_color": False},
        {"filter_zero_color": False},
        {"prefactor": options.prefactor},
        {"projector": options.prefactor},
        {"loop_momentum_bases": []},
    )
    for fields in inline:
        for build in (discovered.build, discovered.route, request.build):
            try:
                build(options, **fields)
            except TypeError as error:
                assert "not both" in str(error), error
            else:
                raise AssertionError(f"options combined with inline fields: {fields}")
    # Unset inline fields do not conflict with options=.
    assert summary(discovered.build(options, naming=None)) == summary(typed)
    assert summary(request.build(options=options, run=fk.Run(threads=1))) == summary(
        typed
    )


def check_request_build_execution(fk):
    model = fk.Model.qed()
    process = model.process(["e-", "e+"], ["a", "a"])

    # Progress sees discovery and construction with one terminal Done.
    stages = []
    built = process.amplitude(loops=0).build(
        naming="D",
        run=fk.Run(threads=1, progress=lambda update: stages.append(update.stage)),
    )
    assert len(built) == 2 and built.report.completed
    assert stages.count(fk.Stage.Done) == 1 and stages[-1] == fk.Stage.Done
    assert fk.Stage.Numerators in stages
    built.into_amplitude()

    # Discovery hooks and request preferences apply inside the composed build.
    request = process.amplitude(loops=0)
    seen = []

    @request.select
    def reject(view):
        seen.append(view.n_vertices)
        return False

    request.check_heredity = True
    request.class_dressings = True
    empty = request.build(naming="D")
    assert len(empty) == 0 and empty.report.completed and seen

    # Cancellation reports an incomplete build that cannot become an amplitude.
    token = fk.CancellationToken()
    token.cancel()
    cancelled = process.amplitude(loops=0).build(run=fk.Run(cancellation=token))
    assert len(cancelled) == 0 and not cancelled.report.completed
    expect(fk.GenerationError, cancelled.into_amplitude)
    stopped = process.amplitude(loops=0).build(run=fk.Run(progress=lambda _: False))
    assert not stopped.report.completed


def check_standard_model_snippet(fk):
    model = fk.Model.standard_model()
    process = model.process(["g", "g"], ["H", "g"])
    short = process.amplitude(
        loops=1, orders={"QCD": 3}, topology=fk.TopologyRules.amputated()
    )
    typed = process.amplitude(
        loops=fk.Loops.total(1),
        orders=fk.Orders(plain={"QCD": fk.Range.exact(3)}),
        topology=fk.TopologyRules(
            self_energies=fk.Veto.all(), tadpoles=fk.Veto.all(), snails=fk.Veto.all()
        ),
    )
    assert repr(short) == repr(typed)
    composed = short.build(naming="D").into_amplitude()
    staged = short.generate().build(naming="D").into_amplitude()
    reference = typed.generate().build(fk.NumeratorOptions(naming=fk.Naming.named("D")))
    reference = reference.into_amplitude()

    def summary(amplitude):
        return [(diagram.name, diagram.id) for diagram in amplitude.diagrams]

    assert summary(reference) and summary(composed) == summary(staged) == summary(
        reference
    )
    expression = reference.expression().to_expression()
    assert composed.expression().to_expression() == expression
    assert staged.expression().to_expression() == expression
    # The preset removes external-leg insertions that the unrestricted default keeps.
    unrestricted = process.amplitude(loops=1, orders={"QCD": 3}).count().diagrams
    assert len(reference.diagrams) < unrestricted

    # Every stage exposes a notebook-ready display without breaking lazy boundaries.
    assert (
        "Generation request" in short._repr_html_()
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
    routed = discovered.route(naming="D")
    assert "RoutedSet" in routed._repr_html_() and "RoutedSet(" in repr(routed)
    assert "SignedRoutedDiagram" in routed[0]._repr_html_()
    built = routed.numerators()
    assert callable(getattr(built, "_mime_", None))
    assert built._repr_mimebundle_(include=["text/html"])["text/html"]
    amp = built.into_amplitude()
    assert callable(getattr(amp, "_mime_", None))
    assert amp._repr_mimebundle_(include=["text/html"])["text/html"]
