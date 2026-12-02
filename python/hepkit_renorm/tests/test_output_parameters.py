"""The internal-parameter form of the writer (``WriterOptions.coefficient_parameters``) on the one-family
renormalised model of the committed run's store, and on the flavoured toy (:mod:`hepkit_renorm.output`, section
"Internal-parameter form").

The file with the option on is read only through :mod:`parameter_support` (its own parameter definitions, resolved
by substitution) and the independent UFO readers of the tests; it is compared with the file written from the same
store with the option off:

* (a) every vertex function is the option-off one, rule group by rule group (operator, particles, coupling orders),
  per power of ``eps`` (fingerprints, ``D = 6``); a group of one file without counterpart in the other vanishes (the
  identically-zero ``bd_DeltaS1`` rules of the option-off file);
* (b) every ``C1__`` coefficient equals today's coefficient of ``extensions.hepkit_renorm.operators`` of the committed
  model (singular basis for ``deltaS1``, ``Q`` for ``DeltaS1``) after the exact change of basis to the all-order
  basis (on the diagonal: the continued operators are barred plus hatted);
* (c) the parameter expressions use declared names only, never ``eps``, ``eta`` or another regularisation symbol, and
  are acyclic;
* (d) overriding the parts of one ``(alpha, 1, key)`` with zero changes exactly the rules whose unit rule contains
  ``Q_alpha`` (``deltaS1``) or ``b_d Q_alpha`` (``bd_deltaS1``); overriding the derived ``__total`` changes nothing;
* (e) the operator names are the stable names of :func:`hepkit_renorm.bases.all_order_basis` (names and digests);
* (f) FeynKit generates ``G -> G`` with ``CT = 1`` in split Lorentz spaces from the parameter couplings;
* (g) the flavoured toy (``toy_flavour``, two generations): ``"self"`` classes with components ``i <= j`` and
  conjugate couplings for ``j < i``, a Yukawa and a source class ``"pair"`` with real components for every ``i, j``,
  vertex functions equal to the option-off file;
* (h) no two rules of the option-on file share (particles, coupling orders) (the marker order ``BDPOLE``, on ``b_d``
  of the pole entry only), while the option-off file has such pairs.

After the review: the ``tree_coefficient`` of every basis operator reproduces ``S_0`` (physical chirality projected)
on every class of the basis; the three-family Standard Model (slow) with the option on has the vertex functions of the
option-off file in every group, writes no group that vanishes, declares no non-real value real, and says that it
writes no ``tree_coefficient``.
"""

from __future__ import annotations

import dataclasses
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pytest
from conftest import DATA
from parameter_support import dependency_order, internal_records, names_in, resolve, ufo_value
from symbolica import AtomType, Expression, S
from written_model_support import leg_labels, numeric, reduced_samples, written_vertex

from hepkit_renorm import LocalFunctional, builtin_model
from hepkit_renorm import tensors as tn
from hepkit_renorm.bases import all_order_basis, counterterm_basis, external_classes, singular_basis
from hepkit_renorm.brst import BRST
from hepkit_renorm.fingerprint import Fingerprinter, is_zero
from hepkit_renorm.functional import Density, Monomial, Occurrence
from hepkit_renorm.orders import feynman_gauge, loop_factor, prune
from hepkit_renorm.output import WriterOptions, component_samples, write_model
from hepkit_renorm.rules import vertex_rule
from hepkit_renorm.store import EVANESCENT_TAG, OrderStore, Role, StoreEntry, tree_store

pytestmark = pytest.mark.requires_licence

COMMITTED = Path(__file__).parent.parent / "models" / "generated" / "sm_one_family_bmhv.json"


# ---------------------------------------------------------------------------------------------- fixtures
@pytest.fixture(scope="module")
def store(sm):
    return OrderStore.from_json(sm, gzip.open(DATA / "sm_one_family_store.json.gz").read().decode())


@pytest.fixture(scope="module")
def basis0(sm):
    return all_order_basis(sm, 0)


@pytest.fixture(scope="module")
def off(sm, store):
    return write_model(sm, store, WriterOptions(schema="v2", substitutions=feynman_gauge(sm)))


@pytest.fixture(scope="module")
def on(sm, store, basis0):
    opt = WriterOptions(schema="v2", substitutions=feynman_gauge(sm), coefficient_parameters=True, bases={0: basis0})
    return write_model(sm, store, opt)


def externals_of(model, written, numbers=None) -> dict[str, Expression]:
    """The external parameters of a written file: package symbols through the reverse map; the real and imaginary
    parts of complex parameters and matrix entries from ``numbers`` (exact)."""
    out = {}
    for u, (kind, _) in written.reverse_map.parameters.items():
        if kind in ("coupling", "parameter"):
            out[u] = written.reverse_map.symbol(model, u)
        elif kind in ("matrix_entry_real", "matrix_entry_imaginary", "parameter_real", "parameter_imaginary"):
            out[u] = numbers[u]
    return out


@pytest.fixture(scope="module")
def externals(sm, on):
    return externals_of(sm, on)


@pytest.fixture(scope="module")
def values(on, externals):
    out = resolve(on.data, externals)
    out["eta"] = EVANESCENT_TAG
    return out


@pytest.fixture(scope="module")
def hk():
    """The installed HepKIT, if it reads and generates from format version 2 (the stage-E wheel, ``PYTE``); the
    tests that load or generate are skipped with the PyPI wheel."""
    from symbolica.community import hepkit

    generate = getattr(getattr(hepkit, "Process", None), "generate_diagrams", None)
    if not hasattr(hepkit.Model, "scalar_bindings") or "role_counts" not in (getattr(generate, "__doc__", "") or ""):
        pytest.skip("the installed HepKIT does not generate from format version 2 (run with the stage-E wheel)")
    return hepkit


# ---------------------------------------------------------------------------------------------- readers
MARKERS = ("BDPOLE", "REMB", "SQ")


def rule_groups(written) -> dict[tuple, list[dict]]:
    """(operator, particles, coupling orders without the marker orders of the parameter form) -> the rules (a rule's
    couplings share its orders)."""
    out: dict[tuple, list[dict]] = defaultdict(list)
    for v in written.data["vertex_rules"]:
        rec = written.reverse_map.vertex(v["name"])
        orders = tuple(sorted(o for o in rec.orders if o[0] not in MARKERS))
        out[(v["operator"], tuple(v["particles"]), orders)].append(v)
    return out


def group_values(model, written, rules, params, fp, powers=(-1, 0, 1)) -> dict[int, np.ndarray]:
    """Fingerprints of the written vertex function of ``rules`` (one particle tuple) per power of ``eps``."""
    rec = written.reverse_map.vertex(rules[0]["name"])
    legs = fp.legs(list(rec.fields))
    smp = reduced_samples(model, fp.samples(list(rec.fields), 2, salt=3), rec.components)
    out = {}
    for k in powers:
        expr = written_vertex(written.data, rules, leg_labels(model, legs), params, k)
        out[k] = fp.evaluate(numeric(expr), smp) % fp.field.p
    return out


def off_parameters(model, written) -> dict[str, Expression]:
    params = externals_of(model, written)
    params["eta"] = EVANESCENT_TAG
    return params


# ---------------------------------------------------------------------------------------------- (a)
def test_vertex_functions_equal_rule_group_by_rule_group(sm, off, on, values):
    fp = Fingerprinter(sm, dimension=6, seed=5)
    g_off, g_on = rule_groups(off), rule_groups(on)
    p_off = off_parameters(sm, off)
    zero_off, zero_on, compared = [], [], 0
    for key in sorted(set(g_off) | set(g_on), key=repr):
        a = group_values(sm, off, g_off[key], p_off, fp) if key in g_off else None
        b = group_values(sm, on, g_on[key], values, fp) if key in g_on else None
        if a is None:
            assert not any(np.any(x) for x in b.values()), key
            zero_on.append(key)
        elif b is None:
            assert not any(np.any(x) for x in a.values()), key
            zero_off.append([v["name"] for v in g_off[key]])
        else:
            for k in a:
                assert np.array_equal(a[k], b[k]), (key, k)
            compared += 1
    assert compared > 500
    # the identically-zero rules of the option-off file (bd_DeltaS1 on G gh_G f fbar) have no counterpart
    names = [n for group in zero_off for n in group]
    assert names and all(n.startswith("bd_DeltaS1_G_gh_G_") for n in names), names
    print(
        f"(a) groups compared {compared}; option-off groups without counterpart {len(zero_off)} ({len(names)} rules, "
        f"all vanish); option-on groups without counterpart {len(zero_on)} (all vanish)"
    )


# ---------------------------------------------------------------------------------------------- (b)
def _committed_coefficients(params):
    doc = json.loads(COMMITTED.read_text())
    ops = doc["extensions"]["hepkit_renorm"]["operators"]

    def parse(text: str) -> Expression:
        return ufo_value(text.split(" [")[0], params)

    return (
        {k: parse(v) for k, v in ops["deltaS1"]["singular_coefficients"].items()},
        {k: parse(v) for k, v in ops["DeltaS1"]["coefficients"].items()},
    )


def exact_coordinates(basis, functionals) -> list[dict[str, Expression]]:
    """Coordinates of functionals with parameters on the all-order basis: one coupling-free functional per monomial
    in the parameters (a continued kinetic invariant carries its gauge coupling), one exact change of basis for all."""
    pieces, where = [], []
    for k, functional in enumerate(functionals):
        groups: dict[str, list] = {}
        expr = functional.expr.expand()
        for term in list(expr) if expr.get_type() == AtomType.Add else [expr]:
            scalar, rest = Expression.num(1), Expression.num(1)
            for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
                base = next(iter(fa)) if fa.get_type() == AtomType.Pow else fa
                if base.get_type() == AtomType.Var:
                    scalar = scalar * fa
                else:
                    rest = rest * fa
            groups.setdefault(scalar.to_canonical_string(), [scalar, Expression.num(0)])[1] += rest
        for scalar, rest in groups.values():
            pieces.append(LocalFunctional(functional.fields, rest))
            where.append((k, scalar))
    matrix = basis.change_of_basis(pieces)
    out: list[dict[str, Expression]] = [{} for _ in functionals]
    for g, (k, scalar) in enumerate(where):
        for a, name in enumerate(basis.names):
            re_, im = matrix[g, a]
            if re_ or im:
                c = (
                    Expression.num(re_.numerator) / re_.denominator
                    + tn.I * Expression.num(im.numerator) / im.denominator
                )
                out[k][name] = out[k].get(name, Expression.num(0)) + c * scalar
    return out


def _coordinate(values, records, name: str) -> Expression:
    """``C1__<alpha>__<key>``: the parameter, or the sum of its parts (``__total``)."""
    if f"{name}__total" in records:
        return values[f"{name}__total"]
    return values.get(name, Expression.num(0))


def test_c1_parameters_are_todays_coefficients_after_the_change_of_basis(sm, basis0, on, externals, values):
    singular, finite = _committed_coefficients(externals)
    q = counterterm_basis(sm)
    sb = singular_basis(q)
    by_name = {e.name: e for e in list(sb.continued) + list(sb.evanescent)}
    barred = {e.name: e for e in q.elements}
    records = internal_records(on.data)
    for coefficients, elements, key in ((singular, by_name, "em1"), (finite, barred, "e0")):
        expected: dict[str, Expression] = {}
        names = sorted(coefficients)
        for n, coords in zip(names, exact_coordinates(basis0, [elements[n].functional for n in names])):
            for alpha, m in coords.items():
                expected[alpha] = expected.get(alpha, Expression.num(0)) + coefficients[n] * m
        for alpha in basis0.names:
            want = expected.get(alpha, Expression.num(0)).expand()
            got = _coordinate(values, records, f"C1__{alpha}__{key}")
            assert (got - want).expand() == Expression.num(0), (alpha, key, got, want)
    # every C1 parameter of the file is one of these coordinates
    assert {n.split("__")[2] for n in records if n.startswith("C1__")} == {"em1", "e0"}


# ---------------------------------------------------------------------------------------------- (c)
def test_parameter_expressions_are_declared_regulator_free_and_acyclic(on):
    doc = on.data
    order = dependency_order(doc)
    records = internal_records(doc)
    assert set(order) == set(records)
    declared = {p["name"] for p in doc["parameters"]}
    forbidden = {"eps", "eta", "d", "dh", "mu"}
    for name, rec in records.items():
        if rec["expression"] is None:
            continue
        used = names_in(rec["expression"])
        assert used <= declared and not used & forbidden, name
        assert "𝜋" not in rec["expression"] and "pi" not in used, name
    # a cycle and an undeclared name are refused by the resolver
    bad = json.loads(json.dumps(doc))
    c1 = [p for p in bad["parameters"] if p["name"].startswith("C1__") and p["name"].endswith("__total")][0]
    part = c1["expression"].split("+")[0]
    next(p for p in bad["parameters"] if p["name"] == part)["expression"] = c1["name"]
    with pytest.raises(ValueError, match="cyclic"):
        dependency_order(bad)
    next(p for p in bad["parameters"] if p["name"] == part)["expression"] = "eps*g_s"
    with pytest.raises(ValueError, match="regularisation"):
        dependency_order(bad)


# ---------------------------------------------------------------------------------------------- (d)
def _changed_rules(written, before, after) -> set[str]:
    couplings = {c["name"]: c for c in written.data["couplings"]}
    changed = set()
    for v in written.data["vertex_rules"]:
        for row in v["couplings"]:
            for c in row:
                if c is None:
                    continue
                text = couplings[c]["expression"]
                if (ufo_value(text, before) - ufo_value(text, after)).expand() != Expression.num(0):
                    changed.add(v["name"])
    return changed


def test_overriding_the_parts_of_one_operator(sm, store, basis0, on, externals, values):
    doc = on.data
    records = internal_records(doc)
    totals = sorted(n for n in records if n.startswith("C1__") and n.endswith("__em1__total"))
    assert totals
    total = (
        next(n for n in totals if n.startswith("C1__G_Q_Qbar_")) if any("G_Q_Qbar" in n for n in totals) else totals[0]
    )
    base = total[: -len("__total")]
    alpha = base.split("__")[1]
    parts = [n for n in records if n.startswith(base + "__") and n != total]
    assert len(parts) >= 2
    eps = {"eps": S("test_output_parameters::eps")}
    after = {**resolve(doc, externals, overrides={n: Expression.num(0) for n in parts}), **eps}
    changed = _changed_rules(on, {**values, **eps}, after)
    # the rules whose unit rule contains Q_alpha (deltaS1) or b_d Q_alpha (bd_deltaS1), at their components
    element = basis0[basis0.index(alpha)]
    units = {
        "deltaS1": element.functional,
        "bd_deltaS1": prune(sm, LocalFunctional.integrate(BRST(sm).b_d(element.functional))),
    }
    fp = Fingerprinter(sm, dimension=6, seed=9)
    readable = sm.simplifier(expand_projectors=False)
    subs = [(sm.gauge_fixing.xi, Expression.num(v)) for v in feynman_gauge(sm).values()]
    expected = set()
    for v in doc["vertex_rules"]:
        if v["operator"] not in units:
            continue
        rec = on.reverse_map.vertex(v["name"])
        if sorted(rec.fields) not in [sorted(c) for c in units[v["operator"]].leg_classes()]:
            continue
        value = vertex_rule(units[v["operator"]], rec.fields, readable, eliminate=None).value
        for a, b in subs:
            value = value.replace(a, b)
        smp = component_samples(fp, rec.fields, rec.components, 2, salt=4)
        if np.any(fp.evaluate(value.expand(), smp) % fp.field.p):
            expected.add(v["name"])
    assert changed and changed == expected, (sorted(changed ^ expected)[:5], alpha)
    # the derived sum is referred to by no coupling: overriding it changes nothing
    unchanged = {**resolve(doc, externals, overrides={total: Expression.num(0)}), **eps}
    assert _changed_rules(on, {**values, **eps}, unchanged) == set()
    used = {n for c in doc["couplings"] for n in names_in(c["expression"])}
    assert not any(n.endswith("__total") or "__total__" in n for n in used)


# ---------------------------------------------------------------------------------------------- (e)
def test_operator_names_are_the_stable_names(on, basis0):
    block = on.data["extensions"]["hepkit_renorm"]["basis"]
    assert list(block) == basis0.names
    assert {k: v["digest"] for k, v in block.items()} == {e.name: e.digest for e in basis0}
    used = {n.split("__")[1] for n in internal_records(on.data) if n.startswith("C1__")}
    assert used <= set(block)
    for alpha in used:
        assert block[alpha]["parameters"], alpha
    lag = on.data["extensions"]["hepkit_renorm"]["lagrangian"]
    assert "formula" in lag and "parts" in lag


# ---------------------------------------------------------------------------------------------- (f)
def test_generation_uses_the_parameter_couplings(on, hk):
    model = hk.Model.from_json(on.json_string(None))
    found = model.process(["G"], ["G"]).generate_diagrams(
        loops=0,
        coupling_orders={"CT": 1, "DELTA": 0, "SRC": 0},
        max_vertices=1,
        maximum_bridges=None,
        progress=None,
        lorentz_spaces="split",
    )
    assert len(found) >= 2
    couplings = {c["name"]: c["expression"] for c in on.data["couplings"]}
    seen = set()
    for dg in found:
        for v in dg.vertices:
            rule = next(r for r in on.data["vertex_rules"] if r["name"] == v.interaction)
            texts = [couplings[c] for row in rule["couplings"] for c in row if c]
            assert texts and all("C1__G_G_" in t for t in texts), v.interaction
            seen.add(rule["operator"])
        expanded = model.expand_couplings(dg.numerator_expression())
        assert "C1__G_G_" in expanded.to_canonical_string()
    assert seen == {"deltaS1", "DeltaS1"}


# ---------------------------------------------------------------------------------------------- (h)
def _collisions(written) -> list:
    seen = defaultdict(list)
    for v in written.data["vertex_rules"]:
        rec = written.reverse_map.vertex(v["name"])
        seen[(tuple(sorted(v["particles"])), tuple(sorted(rec.orders)))].append(v["name"])
    return [names for names in seen.values() if len(names) > 1]


def test_no_two_rules_collide_on_particles_and_orders(off, on):
    assert _collisions(off)  # bd_deltaS1 / bd_DeltaS1 of today's file
    assert _collisions(on) == []
    kinds = {o["name"]: o["kind"] for o in on.data["orders"]}
    assert kinds["BDPOLE"] == "coupling"
    # the marker is on b_d of the pole entry, never on b_d of the finite one (nor on any other rule)
    marked = defaultdict(set)
    for v in on.data["vertex_rules"]:
        marked[v["operator"]].add(dict(on.reverse_map.vertex(v["name"]).orders).get("BDPOLE"))
    assert marked["bd_deltaS1"] == {1} and marked["bd_DeltaS1"] == {None}
    assert all(m == {None} for op, m in marked.items() if op != "bd_deltaS1")


# ---------------------------------------------------------------------------------------------- order 0
def _physical(fields, monomials) -> list:
    """Each chiral fermion leg projected on its physical chirality: ``P psi`` for a column spinor, ``psibar P'`` for a
    row spinor (``P = P_L`` for a left-handed field)."""
    out = []
    for m in monomials:
        c, occs = m.coefficient, []
        for k, o in enumerate(m.occurrences):
            info = fields[o.field]
            spin = [j for j, sl in enumerate(info.slots) if sl.space.kind == "spinor"]
            if info.kind not in ("fermion", "fermion_bar") or info.chirality not in ("L", "R") or not spin:
                occs.append(o)
                continue
            j = spin[0]
            old, new = o.slots[j], info.slots[j].space.label(9_400_000 + k)
            left = info.chirality == "L"
            if info.kind == "fermion":
                c = c * (tn.PL if left else tn.PR)(old, new)
            else:
                c = c * (tn.PR if left else tn.PL)(new, old)
            occs.append(Occurrence(o.field, o.slots[:j] + (new,) + o.slots[j + 1 :], o.derivatives))
        out.append(Monomial(c, tuple(occs)))
    return out


def test_tree_coefficients_reproduce_s0(sm, store, basis0, on, externals):
    """``sum_alpha tree_coefficient(alpha) Q_alpha`` (MODEL_REPRESENTATION 2.5, "Order 0") equals ``S_0`` in Feynman
    gauge on every class of the basis, with every chiral fermion leg projected on its physical chirality (the
    sterile partners and the gauge fixing are outside ``B_0``); the classes compared are those of the reconstruction
    and those of ``S_0`` that the basis covers (the antighost terms of ``S_0`` go with the gauge source, as in
    ``rhotilde``, inside the basis operators of the source classes)."""
    block = on.data["extensions"]["hepkit_renorm"]["basis"]
    free = basis0.free
    recon = Density(free.fields)
    for el in basis0:
        c = ufo_value(block[el.name]["tree_coefficient"], externals)
        if c != Expression.num(0):
            recon = recon + el.functional.scale(c)
    recon = LocalFunctional.integrate(recon)
    expr = store.tree_action().expr
    for name, value in feynman_gauge(sm).items():
        expr = expr.replace(sm.param(name), Expression.num(value))
    tree = LocalFunctional(free.fields, expr.expand())
    tree = LocalFunctional.integrate(Density.from_monomials(free.fields, _physical(free.fields, tree.monomials())))
    known = {c for el in basis0 for c in el.classes}
    classes = sorted(set(external_classes(free, recon)) | {c for c in external_classes(free, tree) if c in known})
    assert len(classes) > 30

    def restrict(f, cls):
        keep = [m for m in f.monomials() if sorted(m.fields()) == sorted(cls)]
        return LocalFunctional.integrate(Density.from_monomials(f.fields, keep))

    for cls in classes:
        assert is_zero(
            free, LocalFunctional.integrate(restrict(recon, cls) - restrict(tree, cls)), dimensions=(4, 6, 8, 10)
        ), cls


# ---------------------------------------------------------------------------------------------- (g) flavour
@pytest.fixture(scope="module")
def toy():
    return builtin_model("toy_flavour")


@pytest.fixture(scope="module")
def toy_store(toy):
    """The toy's singular counterterm ``deltaS^(1)`` (the matched poles of a driver run, ``tests/data``) on the tree
    store: kinetic (``"self"``), Yukawa and source (``"pair"``) classes with flavour words."""
    from hepkit_renorm.matching import FunctionalData, OrderContext, match_singular

    brst = BRST(toy)
    doc = json.loads(gzip.decompress((DATA / "toy_flavour_order_data.json.gz").read_bytes()))["orders"][0]
    data = LocalFunctional(toy.fields, Expression.parse(doc["C"]), _canonical=True)
    singular = match_singular(OrderContext(toy, brst=brst), FunctionalData(brst, counterterm=data))
    store = tree_store(toy, brst)
    c = prune(toy, singular.functional())
    store.add(StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {-1: LocalFunctional.integrate(c.scale(loop_factor(1)))}))
    store.add(StoreEntry("DeltaS1", 1, Role.CT_FINITE, {0: _dressed_sources(toy, brst.action).scale(loop_factor(1))}))
    return store


def _dressed_sources(toy, action) -> LocalFunctional:
    """The source terms of ``S_0`` on the classes with a flavoured fermion, with the flavour word ``y_a y_a^dag``
    between the start and the end leg (``W(start, end)``; hermitian, so the conjugate class gets the conjugate): a
    stand-in for a flavoured coefficient on the ``"pair"`` source classes."""
    from hepkit_renorm.flavour import flavour_role
    from hepkit_renorm.functional import Density, Monomial, Occurrence

    nf = tn.FLAVOUR(toy.generations)
    ya = toy.param("y_a")
    out = []
    for m in action.monomials():
        fields = m.fields()
        if not any(toy.fields[f].is_source for f in fields):
            continue
        roles = [flavour_role(toy, f) for f in fields]
        if sorted(r for r in roles if r) != ["end", "start"]:
            continue
        start = roles.index("start")
        end = roles.index("end")
        old = m.occurrences[end].slots[-1]
        new, inner = nf.label(9_300_001), nf.label(9_300_002)
        lab = m.occurrences[start].slots[-1]
        occs = list(m.occurrences)
        o = occs[end]
        occs[end] = Occurrence(o.field, o.slots[:-1] + (new,), o.derivatives)
        if lab.to_canonical_string() != old.to_canonical_string():
            continue
        out.append(Monomial(m.coefficient * ya(lab, inner) * ya(new, inner).conj(), tuple(occs)))
    return LocalFunctional.integrate(Density.from_monomials(toy.fields, out))


def _entry_numbers(written, seed: int = 3) -> dict[str, Expression]:
    rng = np.random.default_rng(seed)
    out = {}
    for u, (kind, _) in sorted(written.reverse_map.parameters.items()):
        if kind in ("matrix_entry_real", "matrix_entry_imaginary", "parameter_real", "parameter_imaginary"):
            out[u] = Expression.num(int(rng.integers(-50, 50))) / int(rng.integers(1, 9))
    return out


@pytest.mark.slow
def test_flavoured_toy(toy, toy_store, hk):
    from test_output_flavour import FlavourConverter, rule_expression, stripped

    opt = WriterOptions(schema="v2", substitutions=feynman_gauge(toy))
    off_t = write_model(toy, toy_store, opt)
    on_t = write_model(toy, toy_store, dataclasses.replace(opt, coefficient_parameters=True))
    assert len(hk.Model.from_json(on_t.json_string(None)).vertex_rules) == len(on_t.data["vertex_rules"])
    doc = on_t.data
    records = internal_records(doc)
    block = doc["extensions"]["hepkit_renorm"]["basis"]
    comps: dict[tuple[str, str], set] = defaultdict(set)
    for n, rec in records.items():
        m = re.fullmatch(r"C1__(.+?)__em1(?:__[A-Z0-9]+)?__f(\d)_(\d)", n)
        if m:
            comps[(m.group(1), rec["parameter_type"])].add((int(m.group(2)), int(m.group(3))))
    kinds = {(alpha, ptype): block[alpha]["hermitian"] for alpha, ptype in comps}
    self_ = [k for k, h in kinds.items() if h == "self"]
    pair = [k for k, h in kinds.items() if h == "pair"]
    assert self_ and pair
    for key in self_:
        assert key[1] == "complex" and all(i <= j for i, j in comps[key]), key
    for key in pair:
        assert key[1] == "real", key
    full = {(1, 1), (1, 2), (2, 1), (2, 2)}
    for n, rec in records.items():
        m = re.fullmatch(r"C1__(.+?)__e0(?:__[A-Z0-9]+)?__f(\d)_(\d)", n)
        if m:
            comps[(m.group(1), rec["parameter_type"])].add((int(m.group(2)), int(m.group(3))))
    pair = [k for k in comps if block[k[0]]["hermitian"] == "pair"]
    for key in pair:
        assert key[1] == "real", key
    classes = {k[0]: block[k[0]]["leg_class"] for k in pair if comps[k] == full}
    assert any("phi" in c or "phidag" in c for c in classes.values()), classes  # a Yukawa class
    assert any(any(f.startswith("src_") for f in c) for c in classes.values()), classes  # a source class
    text = " ".join(c["expression"] for c in doc["couplings"])
    assert re.search(r"complexconjugate\(C1__[^)]*__f1_2\)", text)
    # vertex functions equal to the option-off file, group by group (format version 1 files: the readers of the
    # flavour tests read its Lorentz markers)
    off_t = write_model(toy, toy_store, dataclasses.replace(opt, schema="v1"))
    on_t = write_model(toy, toy_store, dataclasses.replace(opt, schema="v1", coefficient_parameters=True))
    doc = on_t.data
    numbers = _entry_numbers(off_t)
    p_off = resolve(off_t.data, externals_of(toy, off_t, numbers))
    p_on = resolve(doc, externals_of(toy, on_t, numbers))
    for p in (p_off, p_on):
        p.update({"eps": Expression.num(17), "eta": Expression.num(23), "pi": Expression.num(5)})
        p[Expression.PI.get_name().split("::")[-1]] = Expression.num(5)
    fp = Fingerprinter(toy, dimension=6, seed=4)
    g_off, g_on = rule_groups(off_t), rule_groups(on_t)
    groups = {}
    for written, g, params in ((off_t, g_off, p_off), (on_t, g_on, p_on)):
        couplings = {c["name"]: c for c in written.data["couplings"]}
        lorentz = {x["name"]: x for x in written.data["lorentz_structures"]}
        for key, rules in g.items():
            if key[0] not in ("deltaS1", "DeltaS1"):
                continue
            rec = written.reverse_map.vertex(rules[0]["name"])
            legs = fp.legs(list(rec.fields))
            conv = FlavourConverter(toy, legs, params)
            value = sum((rule_expression(v, couplings, lorentz, conv) for v in rules), Expression.num(0))
            value = value.replace(Expression.PI, Expression.num(5))
            smp = component_samples(fp, rec.fields, rec.components, 2, salt=3)
            vals = fp.evaluate(value.expand(), stripped(smp, rec.components)) % fp.field.p
            groups.setdefault(key, []).append(vals)
    compared = 0
    for key, vals in groups.items():
        if len(vals) == 1:
            assert not np.any(vals[0]), key
        else:
            assert np.array_equal(vals[0], vals[1]), key
            compared += 1
    assert compared > 10


# ---------------------------------------------------------------------------------------------- three families
@pytest.mark.slow
def test_three_family_standard_model():
    """Gate item (g) on three generations: the committed three-family store written with the option off and on
    (format version 1 files, the readers of the flavour tests; random exact complex flavour matrices). Every (operator,
    particles, orders) group of the counterterm and breaking entries has the option-off vertex function; a group of the
    option-off file without counterpart vanishes (the identically-zero ``bd_DeltaS1`` rules); the option-on file has no
    group without counterpart (a group whose couplings vanish at the coefficients' values is not written, also with
    coefficient matrices); no real-declared parameter has a non-real value; ``tree_coefficient`` is not written and the
    ``lagrangian`` block says so."""
    from parameter_support import conjugate
    from test_output_flavour import FlavourConverter, rule_expression, stripped

    sm3 = builtin_model("sm")
    store3 = OrderStore.from_json(sm3, gzip.decompress((DATA / "sm_store.json.gz").read_bytes()).decode())
    opt = WriterOptions(schema="v1", substitutions=feynman_gauge(sm3))
    off_t = write_model(sm3, store3, opt)
    on_t = write_model(sm3, store3, dataclasses.replace(opt, coefficient_parameters=True))
    ext = on_t.data["hepkit_renorm"] if "hepkit_renorm" in on_t.data else on_t.data["extensions"]["hepkit_renorm"]
    assert not any("tree_coefficient" in rec for rec in ext["basis"].values())
    assert "not written for a model with several generations" in ext["lagrangian"]["tree"]
    numbers = _entry_numbers(off_t)
    p_off = resolve(off_t.data, externals_of(sm3, off_t, numbers))
    p_on = resolve(on_t.data, externals_of(sm3, on_t, numbers))
    records = internal_records(on_t.data)
    nonreal = [
        n
        for n, rec in records.items()
        if rec["parameter_type"] == "real"
        and rec.get("expression")
        and (p_on[n] - conjugate(p_on[n])).expand() != Expression.num(0)
    ]
    assert nonreal == []
    for p in (p_off, p_on):
        p.update({"eps": Expression.num(17), "eta": Expression.num(23), "pi": Expression.num(5)})
        p[Expression.PI.get_name().split("::")[-1]] = Expression.num(5)
    fp = Fingerprinter(sm3, dimension=6, seed=4)
    groups: dict[tuple, dict[str, np.ndarray]] = defaultdict(dict)
    for tag, written, params in (("off", off_t, p_off), ("on", on_t, p_on)):
        couplings = {c["name"]: c for c in written.data["couplings"]}
        lorentz = {x["name"]: x for x in written.data["lorentz_structures"]}
        for key, rules in rule_groups(written).items():
            if key[0] in ("S0", "Delta1"):
                continue
            rec = written.reverse_map.vertex(rules[0]["name"])
            conv = FlavourConverter(sm3, fp.legs(list(rec.fields)), params)
            value = sum((rule_expression(v, couplings, lorentz, conv) for v in rules), Expression.num(0))
            value = value.replace(Expression.PI, Expression.num(5))
            smp = component_samples(fp, rec.fields, rec.components, 2, salt=3)
            groups[key][tag] = fp.evaluate(value.expand(), stripped(smp, rec.components)) % fp.field.p
    compared, off_only, on_only = 0, [], []
    for key, vals in groups.items():
        if "on" not in vals:
            assert not np.any(vals["off"]), key
            off_only.append(key)
        elif "off" not in vals:
            on_only.append(key)
        else:
            assert np.array_equal(vals["off"], vals["on"]), key
            compared += 1
    assert on_only == [], on_only[:5]
    assert all(key[0] == "bd_DeltaS1" for key in off_only), off_only[:5]
    assert compared > 2000
    print(f"(g, three families) groups compared {compared}; option-off groups without counterpart {len(off_only)}")
