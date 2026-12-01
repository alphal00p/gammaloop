"""Test support: independent readers of written model files and of the generator's vertex numerators.

Both translate into the package vocabulary (:mod:`hepkit_renorm.tensors`) without the writer's code paths, so that a
written vertex can be compared with ``i V`` of the package on fingerprint samples:

* :func:`written_vertex`: the UFO strings of written vertex rules (couplings, colour and Lorentz structures with
  ``Bar`` / ``Hat`` wrappers of format version 2), per power of the regulator, with the labels of given package legs.
  Conventions of the format document (``docs/products/feynkit/content/model-format.typ``): ``P(mu, k)`` is the
  incoming momentum of leg ``k``; ``T(a, i, jb)`` with ``i`` the quark leg is the package's ``T(a, jb, i)`` (row =
  barred leg); ``Epsilon`` has ``epsilon^0123 = -1`` while the package's ``eps^0123 = +1``; ``Bar(i)`` / ``Hat(i)``
  project that occurrence of the index with ``gbar`` / ``ghat``.
* :func:`lowered_vertex`: a vertex numerator of the generator in split Lorentz spaces (Spenso ``mink(d)``,
  ``mink(4)``, ``mink(dh)``, ``bis``, ``coad``, ``cof``, ``dind``; the embeddings ``feynkit_generator::PiBar`` /
  ``PiHat``; momenta ``gammalooprs::Q(edge, mu)`` along the edge). Idenso's ``epsilon`` has ``epsilon^0123 = -i``
  (Idenso normalises ``Tr(g5 g g g g) = 4 epsilon``; the generator's explicit-component test of the UFO lowering),
  i.e. it is ``-i`` times the package's ``eps``.

:func:`reduced_samples` (moved into the package translator :mod:`hepkit_renorm.extraction`, with :func:`parse_ufo`,
:func:`ufo_scalar`, :func:`file_parameters`, :func:`leg_labels` and :data:`IDENSO_EPSILON`, all re-exported here) drops
the component slots (SU(2), flavour) of fingerprint samples, fixed to given components, so that a component
expression (which has no labels for them) is evaluated on exactly the data on which the package's vertex function is
evaluated with :func:`hepkit_renorm.output.component_samples`.
"""

from __future__ import annotations

import itertools
import json
import re
from collections.abc import Mapping, Sequence

from symbolica import AtomType, Expression, S

from hepkit_renorm import tensors as tn
from hepkit_renorm.extraction import (
    IDENSO_EPSILON,
    Labels,
    file_parameters,
    leg_labels,
    parse_ufo,
    reduced_samples,
    ufo_scalar,
)
from hepkit_renorm.extraction import UFO_PREFIX as _PREFIX
from hepkit_renorm.spec import Model

__all__ = [  # the readers moved into the package (hepkit_renorm.extraction) stay importable from here
    "IDENSO_EPSILON",
    "Labels",
    "file_parameters",
    "leg_labels",
    "parse_ufo",
    "reduced_samples",
    "ufo_scalar",
]

UFO_EPSILON = -1
"""``Epsilon`` of the format = ``UFO_EPSILON`` times the package's ``eps``."""


def _short(expr: Expression) -> str:
    return expr.get_name().split("::")[-1]


def _factors(term: Expression) -> list[Expression]:
    out = []
    for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
        if fa.get_type() == AtomType.Pow and next(iter(fa)).get_type() == AtomType.Fn:
            base, ex = list(fa)
            out.extend([base] * int(ex.to_canonical_string()))
        else:
            out.append(fa)
    return out


def _terms(expr: Expression) -> list[Expression]:
    expr = expr.expand()
    if expr == Expression.num(0):
        return []
    return list(expr) if expr.get_type() == AtomType.Add else [expr]


# ---------------------------------------------------------------------------------------------- UFO strings
def ufo_structure(text: str, kind: str, labels: Labels) -> Expression:
    """A colour (``kind = "colour"``) or Lorentz structure of a written rule as a package expression."""
    out = Expression.num(0)
    for term in _terms(parse_ufo(text)):
        labels.dummies = {}
        projectors: list[Expression] = []

        def lor(x: Expression, projectors: list[Expression] = projectors) -> Expression:
            if x.get_type() == AtomType.Fn:
                name = _short(x)[len(_PREFIX) :]
                if name in ("Bar", "Hat"):
                    base, z = lor(next(iter(x))), labels.fresh_lorentz()
                    projectors.append((tn.gbar if name == "Bar" else tn.ghat)(base, z))
                    return z
                if name == "idx":
                    return labels.leg(int(list(x)[1].to_canonical_string()), "lorentz")
                if name == "dummy":
                    return labels.dummy(("lor", x.to_canonical_string()), "lorentz")
            n = int(x.to_canonical_string())
            return labels.leg(n, "lorentz") if n > 0 else labels.dummy(("lor", n), "lorentz")

        def spn(x: Expression) -> Expression:
            if x.get_type() == AtomType.Fn:
                name = _short(x)[len(_PREFIX) :]
                if name == "idx":
                    return labels.leg(int(list(x)[1].to_canonical_string()), "spinor")
                return labels.dummy(("spin", x.to_canonical_string()), "spinor")
            n = int(x.to_canonical_string())
            return labels.leg(n, "spinor") if n > 0 else labels.dummy(("spin", n), "spinor")

        def col(x: Expression, rep: str) -> Expression:
            n = int(x.to_canonical_string())
            return labels.leg(n, "colour") if n > 0 else labels.dummy(("col", n, rep), rep)

        value = Expression.num(1)
        for fa in _factors(term):
            if fa.get_type() != AtomType.Fn:
                value = value * fa
                continue
            name, args = _short(fa)[len(_PREFIX) :], list(fa)
            if kind == "colour":
                if name == "T":
                    value = value * tn.T(col(args[0], "adjoint"), col(args[2], "fund"), col(args[1], "fund"))
                elif name == "f":  # written f(a, b, c) = the package's f(a, c, b) (output module docstring)
                    a, b, c = (col(x, "adjoint") for x in args)
                    value = value * tn.f(a, c, b)
                elif name == "d":
                    value = value * tn.dsym(*(col(a, "adjoint") for a in args))
                elif name == "Identity":
                    value = value * tn.delta(col(args[0], ""), col(args[1], ""))
                else:
                    raise ValueError(f"colour head {name}")
            elif name == "Gamma":
                value = value * tn.gamma(lor(args[0]), spn(args[1]), spn(args[2]))
            elif name == "Gamma5":
                value = value * tn.gamma5(spn(args[0]), spn(args[1]))
            elif name in ("ProjM", "ProjP"):
                value = value * (tn.PL if name == "ProjM" else tn.PR)(spn(args[0]), spn(args[1]))
            elif name == "Identity":
                value = value * tn.delta(spn(args[0]), spn(args[1]))
            elif name == "Metric":
                value = value * tn.g(lor(args[0]), lor(args[1]))
            elif name == "P":
                value = value * tn.p(labels.momentum(int(args[1].to_canonical_string())), lor(args[0]))
            elif name == "Epsilon":
                value = value * UFO_EPSILON * tn.eps(*(lor(a) for a in args))
            else:
                raise ValueError(f"Lorentz head {name}")
        for proj in projectors:
            value = value * proj
        out = out + value
    return out


def written_vertex(
    doc: Mapping, rules: Sequence[Mapping], labels: Labels, params: Mapping[str, Expression], power: int
) -> Expression:
    """``sum_rules sum_(c, l) coupling_cl[eps^power] * colour_c * lorentz_l`` of written rules (the coefficient of
    ``eps^power`` from the ``laurent`` block, or the expression for power 0 without one)."""
    couplings = {c["name"]: c for c in doc["couplings"]}
    lorentz = {x["name"]: x["structure"] for x in doc["lorentz_structures"]}
    total = Expression.num(0)
    for rule in rules:
        for ci, colour in enumerate(rule["color_structures"]):
            cval = ufo_structure(colour, "colour", labels)
            for li, lname in enumerate(rule["lorentz_structures"]):
                name = rule["couplings"][ci][li]
                if name is None:
                    continue
                c = couplings[name]
                if "laurent" in c:
                    text = c["laurent"]["terms"].get(str(power))
                else:
                    text = c["expression"] if power == 0 else None
                if text is None:
                    continue
                total = total + ufo_scalar(text, params) * cval * ufo_structure(lorentz[lname], "lorentz", labels)
    return total


# ---------------------------------------------------------------------------------------------- lowered numerators
def lowered_vertex(
    expr: Expression,
    labels: Labels,
    hedge_leg: Mapping[int, int],
    edge_momentum: Mapping[int, tuple[int, int]],
    couplings: Mapping[str, Expression],
) -> Expression:
    """A generator vertex numerator (split Lorentz spaces) as a package expression: ``hedge_leg`` maps half-edge
    ids to leg numbers, ``edge_momentum`` edge ids to ``(leg number, sign)`` (``Q(e) = sign * p_leg``),
    ``couplings`` coupling names to package expressions."""
    out = Expression.num(0)
    for term in _terms(expr):
        labels.dummies = {}
        projectors: list[Expression] = []

        def index(rep: Expression, projectors: list[Expression] = projectors) -> tuple[str, Expression]:
            name, args = _short(rep), list(rep)
            if name == "dind":
                return index(args[0])
            kind = {"mink": "lorentz", "bis": "spinor", "coad": "adjoint", "cof": "fund"}[name]
            ix = args[1]
            ix_name, ix_args = _short(ix), [int(a.to_canonical_string()) for a in ix]
            if ix_name == "hedge":
                lab = labels.leg(hedge_leg[ix_args[0]], "colour" if kind in ("adjoint", "fund") else kind)
            elif ix_name == "vertex":
                lab = labels.dummy(("vertex", kind) + tuple(ix_args), kind)
            else:
                raise ValueError(f"index {ix}")
            if kind == "lorentz":
                dim = args[0]
                space = (
                    "full"
                    if dim.get_type() == AtomType.Var and _short(dim) == "d"
                    else "hat"
                    if dim.get_type() == AtomType.Var
                    else "bar"
                )
                if dim.get_type() == AtomType.Num and int(dim.to_canonical_string()) != 4:
                    raise ValueError(f"Lorentz dimension {dim}")
                if space != "full":
                    z = labels.fresh_lorentz()
                    projectors.append((tn.gbar if space == "bar" else tn.ghat)(lab, z))
                    lab = z
            return kind, lab

        value = Expression.num(1)
        for fa in _factors(term):
            t = fa.get_type()
            if t == AtomType.Num:
                value = value * fa
                continue
            if t == AtomType.Var:
                value = value * couplings[_short(fa)]
                continue
            name, args = _short(fa), list(fa)
            resolved = [index(a) for a in args if a.get_type() == AtomType.Fn]  # once per occurrence
            labs = [lab for _, lab in resolved]
            if name == "Q":
                leg, sign = edge_momentum[int(args[0].to_canonical_string())]
                value = value * sign * tn.p(labels.momentum(leg), labs[0])
            elif name == "gamma":
                value = value * tn.gamma(labs[2], labs[0], labs[1])
            elif name == "gamma5":
                value = value * tn.gamma5(*labs)
            elif name in ("projm", "projp"):
                value = value * (tn.PL if name == "projm" else tn.PR)(*labs)
            elif name == "g":
                value = value * (tn.g(*labs) if resolved[0][0] == "lorentz" else tn.delta(*labs))
            elif name == "t":
                value = value * tn.T(labs[0], labs[2], labs[1])
            elif name == "f":  # Idenso's f = the UFO f = the package's f with two indices exchanged
                value = value * tn.f(labs[0], labs[2], labs[1])
            elif name == "epsilon":
                value = value * IDENSO_EPSILON * tn.I * tn.eps(*labs)
            elif name == "PiBar":
                value = value * tn.gbar(*labs)
            elif name == "PiHat":
                value = value * tn.ghat(*labs)
            else:
                raise ValueError(f"numerator head {fa.get_name()}")
        for proj in projectors:
            value = value * proj
        out = out + value
    return out


# ---------------------------------------------------------------------------------------------- checks
_REG = S("written_model_support::eps")
PI_VALUE, TAG_VALUE = Expression.num(1000003), Expression.num(999979)


def numeric(expr: Expression) -> Expression:
    """``pi`` and the evanescent tag replaced by fixed integers (both sides of a comparison alike)."""
    from hepkit_renorm.store import EVANESCENT_TAG

    return expr.replace(Expression.PI, PI_VALUE).replace(EVANESCENT_TAG, TAG_VALUE).expand()


def _laurent(expr: Expression) -> dict[int, Expression]:
    out: dict[int, Expression] = {}
    for term in _terms(expr):
        k = 0
        for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
            if fa == _REG:
                k = 1
            elif fa.get_type() == AtomType.Pow and next(iter(fa)) == _REG:
                k = int(list(fa)[1].to_canonical_string())
        out[k] = out.get(k, Expression.num(0)) + (term / _REG**k).expand()
    return out


def expected_vertex(model: Model, entry, fields: Sequence[str], substitutions) -> dict[int, Expression]:
    """``i V`` of a store entry for a leg class, per power of ``eps`` (``d = 4 - 2 eps`` re-expanded, as the format
    requires), from the package's own rule."""
    from hepkit_renorm.rules import vertex_rule

    out: dict[int, Expression] = {}
    readable = model.simplifier(expand_projectors=False)
    for k in entry.powers:
        value = vertex_rule(entry.coefficient(k), tuple(fields), readable, eliminate=None).value
        for a, b in substitutions:
            value = value.replace(a, b)
        for kk, c in _laurent((tn.I * value * _REG**k).replace(tn.d, 4 - 2 * _REG).expand()).items():
            out[kk] = out.get(kk, Expression.num(0)) + c
    return out


def file_components(model: Model, doc: Mapping) -> dict[str, tuple[str, tuple[tuple[int, int], ...]]]:
    """Particle name -> (package field, ((slot, 0-based component), ...)) from the ``multiplet`` metadata alone."""
    out = {}
    for p in doc["particles"]:
        field = p["multiplet"]["name"]
        slots = model.fields[field].slots
        comps = []
        for space, c in p["multiplet"]["components"].items():
            j = next(
                j
                for j, s in enumerate(slots)
                if s.factor == space or (space == "flavour" and s.space.kind == "flavour")
            )
            comps.append((j, c - 1))
        out[p["name"]] = (field, tuple(sorted(comps)))
    return out


def vertex_group_check(
    model: Model,
    store,
    doc: Mapping,
    rmap,
    *,
    entries: Sequence[str] | None = None,
    dimension: int = 6,
    samples: int = 2,
) -> tuple[dict, list]:
    """Every vertex group (store entry, leg class) of a written file (format version 2 strings, e.g. after a round
    trip through a version-2 reader) against ``i V`` of the store, at every component choice (non-decreasing
    components on equal fields, the writer's convention), per power of ``eps``. Returns ``(counts, failures)``;
    a component choice without written rules must have a vanishing ``i V``."""
    from collections import defaultdict

    import numpy as np

    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.orders import feynman_gauge
    from hepkit_renorm.output import component_samples
    from hepkit_renorm.rules import is_vertex_class
    from hepkit_renorm.store import Role

    table = model.fields
    params = file_parameters(model, doc, rmap)
    subs = [(model.gauge_fixing.xi, Expression.num(v)) for v in feynman_gauge(model).values()]
    particles = file_components(model, doc)
    by_components = {v: k for k, v in particles.items()}
    choices_of = defaultdict(list)
    for field, comps in particles.values():
        choices_of[field].append(comps)
    rules_by = defaultdict(list)
    for r in doc["vertex_rules"]:
        rules_by[(r.get("operator"), tuple(r["particles"]))].append(r)
    fp = Fingerprinter(model, dimension=dimension, seed=11)
    p = fp.field.p
    counts, failures = defaultdict(int), []
    for entry in store.entries():
        if entries is not None and entry.name not in entries:
            continue
        classes = entry.leg_classes()
        if entry.role is Role.TREE:
            classes = [c for c in classes if is_vertex_class(table, c)]
        for cls in classes:
            expected = expected_vertex(model, entry, cls, subs)
            legs = fp.legs(cls)
            counts[f"{entry.name}:groups"] += 1
            for choice in itertools.product(*(sorted(choices_of[f]) for f in cls)):
                if any(
                    cls[i] == cls[j] and choice[i] > choice[j] for i in range(len(cls)) for j in range(i + 1, len(cls))
                ):
                    continue
                names = tuple(by_components[(f, c)] for f, c in zip(cls, choice))
                rules = rules_by.get((entry.name, names), [])
                counts[f"{entry.name}:written_tuples"] += bool(rules)
                csmp = component_samples(fp, cls, choice, samples, salt=3)
                rsmp = reduced_samples(model, fp.samples(list(cls), samples, salt=3), choice)
                for k in sorted(set(expected) | {-1, 0, 1}):
                    want = fp.evaluate(numeric(expected.get(k, Expression.num(0))), csmp)
                    got = (
                        fp.evaluate(numeric(written_vertex(doc, rules, leg_labels(model, legs), params, k)), rsmp)
                        if rules
                        else np.zeros_like(want)
                    )
                    counts[f"{entry.name}:comparisons"] += 1
                    counts[f"{entry.name}:nonzero"] += bool(np.any(want % p))
                    if np.any((want - got) % p):
                        failures.append((entry.name, names, k))
    return dict(counts), failures


def lowered_vertex_check(
    model: Model, store, written, groups: Sequence[tuple[str, tuple[str, ...]]] | None = None, *, dimension: int = 6
) -> tuple[dict, list]:
    """Vertex numerators of HepKIT in split Lorentz spaces (single-vertex trees of each written rule) against
    ``i V`` of the store on explicit components, per power of ``eps``; ``groups`` selects ``(entry, particles)``
    (default: every written vertex group)."""
    import json as _json
    from collections import defaultdict

    import numpy as np

    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.hepkit_graphs import process
    from hepkit_renorm.output import component_samples

    hm = written.load()
    doc = _json.loads(hm.to_json())
    rmap = written.reverse_map
    params = file_parameters(model, doc, rmap)
    couplings = {x["name"]: x for x in doc["couplings"]}
    subs = [(model.gauge_fixing.xi, Expression.num(1))]
    rules_by = defaultdict(list)
    for v in written.data["vertex_rules"]:
        rules_by[(v["operator"], tuple(v["particles"]))].append(v)
    fp = Fingerprinter(model, dimension=dimension, seed=17)
    p = fp.field.p
    counts, failures = defaultdict(int), []
    nof = {"self_energy": None, "tadpoles": None, "zero_snails": None, "progress": None}
    for entry_name, particles in groups if groups is not None else list(rules_by):
        rules = rules_by[(entry_name, tuple(particles))]
        rec = rmap.vertex(rules[0]["name"])
        expected = expected_vertex(model, store.entry(entry_name), rec.fields, subs)
        inc, outg, index = process(written, particles)
        role = rules[0]["role"]
        diagrams = hm.process(inc, outg).generate_diagrams(
            loops=0,
            max_vertices=1,
            total_loop_order=rules[0]["loop_order"],
            lorentz_spaces="split",
            role_counts={"breaking": (1, 1) if role == "breaking" else (0, 0)},
            **nof,
        )
        found = {
            d.vertices[0].interaction: d
            for d in diagrams
            if len(d.vertices) == 1 and d.vertices[0].interaction in {x["name"] for x in rules}
        }
        counts["groups"] += 1
        counts["rules"] += len(rules)
        counts["rules_generated"] += len(found)
        legs = fp.legs(rec.fields)
        csmp = component_samples(fp, rec.fields, rec.components, 2, salt=5)
        rsmp = reduced_samples(model, fp.samples(list(rec.fields), 2, salt=5), rec.components)
        for k in sorted(set(expected) | {-1, 0, 1}):
            got = Expression.num(0)
            for name, d in found.items():
                hedge_leg = {h.id: index[h.edge.external_index] + 1 for h in d.half_edges}
                edge_momentum = {e.id: (index[e.external_index] + 1, 1 if e.source is None else -1) for e in d.edges}
                rule = next(x for x in rules if x["name"] == name)
                gcs = {}
                for cname in {c for row in rule["couplings"] for c in row if c}:
                    cpl = couplings[cname]
                    term = (
                        cpl["laurent"]["terms"].get(str(k))
                        if "laurent" in cpl
                        else (cpl["expression"] if k == 0 else None)
                    )
                    gcs[cname] = ufo_scalar(term, params) if term is not None else Expression.num(0)
                # The vertex numerator in source notation: the retained tensor of
                # numerator_expression() keeps Idenso's reversible index encoding.
                got = got + lowered_vertex(
                    Expression.parse(d.vertices[0].numerator),
                    leg_labels(model, legs),
                    hedge_leg,
                    edge_momentum,
                    gcs,
                )
            want = fp.evaluate(numeric(expected.get(k, Expression.num(0))), csmp)
            val = fp.evaluate(numeric(got), rsmp) if found else np.zeros_like(want)
            counts["comparisons"] += 1
            counts["nonzero"] += bool(np.any(want % p))
            if np.any((want - val) % p):
                failures.append((entry_name, tuple(particles), k))
    return dict(counts), failures


def _odd_slot_parity(model: Model, G, E) -> int | None:
    """Parity on the Grassmann-odd slots of an isomorphism ``G -> E`` of two topologies (``None`` if there is
    none): the factor between the Wick signs of their records (vertex order is irrelevant with one odd vertex)."""
    from collections import Counter, defaultdict

    from hepkit_renorm.diagrams import _slot_pair, _vertex_labels

    table = model.fields
    lg, le = _vertex_labels(G.vertices, G.externals), _vertex_labels(E.vertices, E.externals)
    target = Counter(_slot_pair(a, b, xy) for a, b, xy in E.lines)
    seq_g = [(v, j) for v, (_, cls) in enumerate(G.vertices) for j, f in enumerate(cls) if table.odd(f)]
    pos_e = {
        s: n
        for n, s in enumerate(
            (v, j) for v, (_, cls) in enumerate(E.vertices) for j, f in enumerate(cls) if table.odd(f)
        )
    }
    groups = []
    for _, cls in G.vertices:
        by = defaultdict(list)
        for j, f in enumerate(cls):
            by[f].append(j)
        groups.append(list(by.values()))
    for vperm in itertools.permutations(range(len(E.vertices))):
        if any(lg[v] != le[vperm[v]] for v in range(len(G.vertices))):
            continue
        for combo in itertools.product(
            *(list(itertools.product(*(itertools.permutations(g) for g in gs))) for gs in groups)
        ):
            smap = {
                (v, j): (vperm[v], k)
                for v, gs in enumerate(groups)
                for g, img in zip(gs, combo[v])
                for j, k in zip(g, img)
            }
            if any(smap[G.externals[k]] != E.externals[k] for k in range(len(G.externals))):
                continue
            if Counter(_slot_pair(smap[a], smap[b], xy) for a, b, xy in G.lines) != target:
                continue
            perm = [pos_e[smap[s]] for s in seq_g]
            inv = sum(1 for i in range(len(perm)) for k in range(i + 1, len(perm)) if perm[i] > perm[k])
            return -1 if inv % 2 else 1
    return None


def generator_check(
    model: Model,
    written,
    families,
    propagators,
    classes: Sequence[tuple[tuple[str, ...], int]],
) -> tuple[dict, list, list]:
    """The generator route (:func:`hepkit_renorm.hepkit_graphs.generated_keys`) on a model written in format
    version 2 against the package's enumeration, class by class (``(fields, ghost number)``): the keys, every
    component diagram's Wick sign against (a) the package's ``grassmann_sign`` of the record of that very diagram
    and (b) the sign of the enumerated record of its graph (corrected by the parity of the isomorphism on equal
    odd slots), and the symmetry factors: per external component tuple, ``sum 1/|Aut(component diagram)|`` must
    be ``N / |Aut(G)|`` with ``N`` the number of internal component assignments with written vertices
    (orbit-stabilizer). Returns ``(counts, failures, graphs only in the enumeration)``."""
    from collections import Counter, defaultdict
    from fractions import Fraction

    from hepkit_renorm.diagrams import enumerate_graphs, record
    from hepkit_renorm.hepkit_graphs import generated_keys

    table = model.fields
    rmap = written.reverse_map
    particle_of = {(r.field, tuple(c for _, c in r.components)): name for name, r in rmap.particles.items()}
    comps_of = defaultdict(list)
    for field, c in particle_of:
        comps_of[field].append(c)
    existing = {(rec.entry, tuple(sorted(rec.particles))) for rec in rmap.vertices.values()}

    def assignments(top, ext) -> int:
        count = 0
        for choice in itertools.product(*(comps_of[xy[0]] for _, _, xy in top.lines)):
            part = {s: ext[k] for k, s in enumerate(top.externals)}
            for (a, b, (x, y)), c in zip(top.lines, choice):
                part[a], part[b] = particle_of[(x, c)], particle_of[(y, c)]
            count += all(
                (families[f].name, tuple(sorted(part[(v, j)] for j in range(len(cls))))) in existing
                for v, (f, cls) in enumerate(top.vertices)
            )
        return count

    counts, failures, only_enumerated = Counter(), [], []
    for fields, g in classes:
        enum = enumerate_graphs(model, fields, families, propagators, insertions=g)
        mine = {top.key: top for top in enum.topologies}
        recs = {top.key: rec for top, rec in zip(enum.topologies, enum.records(model, propagators))}
        gen = generated_keys(written, model, fields, families, propagators, insertions=g)
        counts["classes"] += 1
        counts["graphs"] += len(mine)
        counts["graphs_generated"] += len(gen)
        only_enumerated += [(fields, mine[k].describe(families)) for k in mine if k not in gen]
        for key, diagrams in gen.items():
            if key not in mine:
                failures.append(("only generated", fields, key))
                continue
            E = mine[key]
            repeated = any(n > 1 for _, cls in E.vertices for f, n in Counter(cls).items() if table.odd(f))
            s_enum = recs[key].grassmann_sign(table)
            by_ext = defaultdict(Fraction)
            for c in diagrams:
                counts["component_diagrams"] += 1
                by_ext[c.particles] += c.symmetry_factor
                if not c.determined:
                    counts["undetermined"] += 1
                    continue
                if c.sign != record(c.topology, families, model, propagators).grassmann_sign(table):
                    failures.append(("sign vs rule", fields, c.particles, E.describe(families)))
                parity = _odd_slot_parity(model, c.topology, E) if repeated else 1
                if parity is None or c.sign * parity != s_enum:
                    failures.append(("sign vs enumeration", fields, c.particles, E.describe(families)))
                if c.topology.symmetry_factor != E.symmetry_factor:
                    failures.append(("topology symmetry factor", fields, E.describe(families)))
            for ext, total in by_ext.items():
                if total != Fraction(assignments(E, ext)) * E.symmetry_factor:
                    failures.append(("symmetry factor", fields, ext, E.describe(families)))
    return dict(counts), failures, only_enumerated


def closure_check(
    model: Model,
    written,
    families,
    propagators,
    classes: Sequence[tuple[str, ...]],
    *,
    tuples_per_class: int = 1,
    processes: int = 1,
) -> tuple[dict, list]:
    """One-loop closure at ghost number 0 from a written model in format version 2 (module docstring of the test
    ``test_native_v2.py``): for component tuples of each class, HepKIT generates on the file with total loop order
    1; the one-loop graphs (mapped through the file's reverse map to package records) give the pole ``N0`` with
    the package's back-end, the single counterterm vertices are read from the file's strings, and
    ``N0 = 16 pi^2 i W_{-1}`` must hold (``(i/16pi^2) N0 + W_{-1} = 0``) on ``D = 6`` samples; the enumerated
    graphs that the generator does not produce for a tuple must vanish there."""
    import json as _json
    import re as _re
    from collections import Counter, defaultdict

    import numpy as np

    from hepkit_renorm.diagrams import enumerate_graphs, record
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.hepkit_graphs import component_tuples, generated_keys, generation_options, process
    from hepkit_renorm.loops import OneLoopBackend, evaluate_jobs
    from hepkit_renorm.output import component_samples

    hm = written.load()
    doc = _json.loads(hm.to_json())
    rmap = written.reverse_map
    params = file_parameters(model, doc, rmap)
    rules_by_name = {r["name"]: r for r in doc["vertex_rules"]}
    ct_rules = defaultdict(list)
    for r in doc["vertex_rules"]:
        if r.get("role", "tree") in ("ct_singular", "ct_finite"):
            ct_rules[tuple(r["particles"])].append(r["name"])
    fp = Fingerprinter(model, dimension=6, seed=23)
    backend = OneLoopBackend()
    prepared, jobs, meta = {}, [], []
    for fields in classes:
        tuples = [
            t
            for t in component_tuples(written, fields)
            if all(
                not (fields[i] == fields[j] and rmap.particles[t[i]].components > rmap.particles[t[j]].components)
                for i in range(len(t))
                for j in range(i + 1, len(t))
            )
        ]
        tuples = [t for t in tuples if ct_rules.get(tuple(t))] + [t for t in tuples if not ct_rules.get(tuple(t))]
        tuples = tuples[:tuples_per_class]
        if not tuples:
            continue
        gen = generated_keys(written, model, fields, families, propagators, loops=1, order=1, tuples=tuples)
        mine = {top.key: top for top in enumerate_graphs(model, fields, families, propagators).topologies}
        for tup in tuples:
            keys = {}
            for key, cs in gen.items():
                for c in cs:
                    if c.particles == tuple(tup):
                        keys.setdefault(key, c.topology)
            comps = [rmap.particles[x].components for x in tup]
            csmp = component_samples(fp, fields, comps, 2, salt=7)
            rsmp = reduced_samples(model, fp.samples(list(fields), 2, salt=7), comps)
            inc, outg, index = process(written, tup)
            opts = generation_options(written, model, fields, loops=0, order=1)
            opts.update(grassmann_leg_order=sorted(index, key=index.get), maximum_bridges=0)
            w, names, signs = Expression.num(0), [], []
            labels = leg_labels(model, fp.legs(fields))
            for d in hm.process(inc, outg).generate_diagrams(**opts):
                names.append(d.vertices[0].interaction)
                found = _re.findall(r"GrassmannSign\((-?\d+)\)", d.overall_factor)
                signs.append(int(found[0]) if found else 1)
                w = w + signs[-1] * written_vertex(doc, [rules_by_name[names[-1]]], labels, params, -1)
            ct = fp.evaluate(numeric(16 * Expression.PI**2 * tn.I * w), rsmp)
            start = len(jobs)
            for key, top in list(keys.items()) + [(k, t) for k, t in mine.items() if k not in keys]:
                if key not in prepared:
                    prepared[key] = backend.prepare(record(top, families, model, propagators), model)
                jobs.append((prepared[key], fp, csmp))
            meta.append(
                (
                    fields,
                    tuple(tup),
                    start,
                    start + len(keys),
                    len(jobs),
                    sorted(names),
                    sorted(ct_rules.get(tuple(tup), [])),
                    signs,
                    ct,
                )
            )
    results = evaluate_jobs(jobs, backend=backend, processes=processes)
    p = fp.field.p
    counts, failures = Counter(), []
    for fields, tup, a, b, c, names, expected_names, signs, ct in meta:
        n0 = sum((results[j].N0 for j in range(a, b)), np.zeros(2, dtype=np.int64)) % p
        n0_all = sum((results[j].N0 for j in range(a, c)), np.zeros(2, dtype=np.int64)) % p
        counts["tuples"] += 1
        counts["loop_graphs"] += b - a
        counts["nonzero_poles"] += bool(np.any(n0))
        counts["counterterm_vertices"] += len(names)
        if np.any((n0 - ct) % p):
            failures.append(("pole not cancelled", fields, tup))
        if np.any((n0_all - n0) % p):
            failures.append(("missing graphs do not vanish", fields, tup))
        if names != expected_names or any(s != 1 for s in signs):
            failures.append(("counterterm trees", fields, tup, names, expected_names, signs))
    return dict(counts), failures


# ---------------------------------------------------------------------------------------------- stored form
_BREAKING_TERM = re.compile(
    r"(ProjM|ProjP)\(dummy\(1\),idx\(1,2\)\)\*Gamma\((dummy\(2\)|Bar\(dummy\(2\)\)|Hat\(dummy\(2\)\)),idx\(1,3\),"
    r"dummy\(1\)\)\*P\((dummy\(2\)|Bar\(dummy\(2\)\)|Hat\(dummy\(2\)\)),([0-9]+)\)"
)
_SPACE = {"dummy(2)": "full", "Bar(dummy(2))": "bar", "Hat(dummy(2))": "hat"}


def breaking_form(doc: Mapping, rule: Mapping) -> list[tuple[str, str, int, str]]:
    """The stored form of a written breaking vertex rule (format version 2): one ``(projector, space, leg, coupling)``
    per Lorentz structure, ``space`` ``full`` / ``bar`` / ``hat`` of the Dirac matrix and of the momentum contracted
    with it (``Gamma(X(mu), i, j) P(X(mu), leg)`` with the same wrapper ``X``), ``coupling`` its coupling name (one
    colour structure). Raises ``ValueError`` for any other structure (the form is not the one this reader knows)."""
    structures = {x["name"]: x["structure"] for x in doc["lorentz_structures"]}
    if len(rule["couplings"]) != 1:
        raise ValueError(f"{rule['name']}: {len(rule['couplings'])} colour structures")
    out = []
    for name, coupling in zip(rule["lorentz_structures"], rule["couplings"][0]):
        m = _BREAKING_TERM.fullmatch(structures[name])
        if m is None or m.group(2) != m.group(3):
            raise ValueError(f"{rule['name']}: structure {name} = {structures[name]!r} is not of the known form")
        out.append((m.group(1), _SPACE[m.group(2)], int(m.group(4)), coupling))
    return out


def coupling_sum_is_zero(doc: Mapping, a: str, b: str) -> bool:
    """Whether the couplings ``a`` and ``b`` of a written file add to zero (their UFO expressions, exactly)."""
    exprs = {c["name"]: c.get("expression") for c in doc["couplings"]}
    return (parse_ufo(exprs[a]) + parse_ufo(exprs[b])).expand() == Expression.num(0)


def hatted_breaking(doc: Mapping) -> dict:
    """A copy of a written model in which every breaking rule's "full minus barred" pairs (a ``full`` and a ``bar``
    structure of the same projector and leg whose couplings add to zero, :func:`breaking_form`) are written as ONE
    purely hatted structure (``Gamma(Hat(mu), ..) P(Hat(mu), leg)``) with the ``full`` structure's coupling: the
    same vertex in the hatted form of GENERAL_BOOKKEEPING's barred-insertion rule. Raises ``ValueError`` if a rule
    has a ``full`` structure without its ``bar`` partner."""
    out = json.loads(json.dumps(doc))
    structures = {x["name"]: x for x in out["lorentz_structures"]}
    added: dict[str, dict] = {}
    for rule in out["vertex_rules"]:
        if rule.get("role") != "breaking":
            continue
        form = breaking_form(out, rule)
        names, couplings = [], []
        for (proj, space, leg, coupling), name in zip(form, rule["lorentz_structures"]):
            if space == "bar":
                partner = [c for p, s, lg, c in form if (p, s, lg) == (proj, "full", leg)]
                if len(partner) != 1 or not coupling_sum_is_zero(out, partner[0], coupling):
                    raise ValueError(f"{rule['name']}: a barred structure without its full partner")
                continue
            if space == "full":
                partner = [c for p, s, lg, c in form if (p, s, lg) == (proj, "bar", leg)]
                if len(partner) != 1 or not coupling_sum_is_zero(out, coupling, partner[0]):
                    raise ValueError(f"{rule['name']}: a full structure without its barred partner")
                hat = f"{name}_HATTED"
                if hat not in structures and hat not in added:
                    text = structures[name]["structure"].replace("dummy(2)", "Hat(dummy(2))")
                    added[hat] = dict(structures[name], name=hat, structure=text)
                name = hat
            names.append(name)
            couplings.append(coupling)
        rule["lorentz_structures"], rule["couplings"] = names, [couplings]
    out["lorentz_structures"] += list(added.values())
    return out


def written_pdg_fields(doc: Mapping, rmap) -> dict[int, str]:
    """PDG code -> package field, read from the written VERTEX rules: each rule's ``particles`` (their codes from the
    file's particle list, an antiparticle with the negated code) against the package fields of the same legs in the
    reverse map's vertex record (the store entry's legs). Independent of the reverse map's particle records, which
    :func:`hepkit_renorm.extraction.ct_identifier_fields` uses. Raises ``AssertionError`` on a contradiction."""
    codes = {}
    for p in doc["particles"]:
        codes[p["name"]] = p["pdg_code"]
        if p["antiname"] != p["name"]:
            codes[p["antiname"]] = -p["pdg_code"]
    out: dict[int, str] = {}
    for rule in doc["vertex_rules"]:
        rec = rmap.vertices[rule["name"]]
        assert len(rec.fields) == len(rule["particles"]), rule["name"]
        for particle, field_name in zip(rule["particles"], rec.fields):
            code = codes[particle]
            assert out.setdefault(code, field_name) == field_name, (rule["name"], particle, out[code], field_name)
    return out


def dropped_breaking(doc: Mapping) -> dict:
    """A copy of a written model in which every breaking rule keeps only its purely hatted structures (the
    full-minus-barred pairs of :func:`breaking_form` removed): a control that changes the vertex, so that a comparison
    of the stored and the hatted form (:func:`hatted_breaking`) is shown to see that part of it."""
    out = json.loads(json.dumps(doc))
    for rule in out["vertex_rules"]:
        if rule.get("role") == "breaking":
            keep = [j for j, (_, space, _, _) in enumerate(breaking_form(out, rule)) if space == "hat"]
            rule["lorentz_structures"] = [rule["lorentz_structures"][j] for j in keep]
            rule["couplings"] = [[rule["couplings"][0][j] for j in keep]]
    return out
