"""Graphs from the HepKIT generator on the written model, mapped back to the package's multiplet-level graphs.

This is the generator route of report 02_method step 2 (the second, independent enumeration next to
:func:`hepkit_renorm.diagrams.enumerate_graphs`). The written model (:mod:`hepkit_renorm.output`) encodes the
SU(2) and flavour slots in components, so a leg class of package fields becomes a set of *component tuples*
(:func:`component_tuples`: every choice of written particles for the legs). For each tuple HepKIT generates the
one-loop 1PI diagrams; every diagram is mapped back through the writer's :class:`~hepkit_renorm.output.ReverseMap`
(vertex -> store entry and package leg class, particle -> package field) to the canonical key of a multiplet-level
graph (:func:`~hepkit_renorm.diagrams.topology_key`). The union over the tuples is the set of multiplet-level
graphs that HepKIT sees.

Generation settings: today's workarounds (scout_generation notes, sec. 5.2, and the written model's coupling
orders):

* ``loops = L``, 1PI (default bridges), ``self_energy = tadpoles = zero_snails = None``;
* ``threads = 1``: one generator thread per call (the generator otherwise builds a thread pool of every logical CPU
  on each call, which multiplies with the forked workers of a back-end);
* coupling orders: the breaking order (``DELTA``) equal to the number of insertions, the source order (``SRC``)
  equal to the number of external sources (every source vertex is linear in the sources, so no source can be
  internal);
* ``max_vertices = 2 L - 2 + n + (l - L)`` (Euler's formula for vertices of degree ``>= 3``; the two-point vertices
  of the tree model carry a source, which is external, and each counterterm vertex carries at least one unit of the
  order ``CT``), and a filter that rejects internal source lines;
* at order ``l > L`` the counterterm order ``CT = l - L``.

These settings apply to v1 files (commuting-ghost encoding). On a model written in format version 2
(``WriterOptions(schema="v2")``) the generation uses the declared semantics only:

* ``loops = L``, ``total_loop_order = l`` (rules of a higher loop order are removed; counterterm vertices carry the
  missing ``l - L``), ``role_counts = {"breaking": (insertions, insertions)}``, split Lorentz spaces (the hatted
  breaking structures have no four-dimensional lowering), the same 1PI settings;
* no coupling orders, no vertex bound (the generator's automatic Euler bound), no filter: BRST sources are
  declared (``field_kind: "brst_source"``, with ``propagating: false``), and the generator keeps declared sources
  on external legs (in a v1 file ``propagating: false`` alone does not, hence the filter there);
* ``grassmann_signs = "wick"`` with ``grassmann_leg_order`` = the class leg order, so that the generator's
  ``GrassmannSign`` is the global Wick sign of the class (:attr:`Generated.sign`).

A multiplet-level graph is missing from HepKIT's set if no component assignment of its lines has non-zero
components at all its vertices (a group-theoretical zero such as ``Tr tau^a = 0``); such graphs must have vanishing
values. In v1 files HepKIT's fermion signs refer to the commuting-ghost encoding and are not used. In format
version 2 every component diagram also carries its multiplet-level :class:`~hepkit_renorm.diagrams.Topology`
(:attr:`Generated.topology`) with the generator's assignment of half-edges to vertex slots (slots of equal odd
particles are read from the colour indices of the vertex numerator), so that the package's
:meth:`~hepkit_renorm.graphs.GraphRecord.grassmann_sign` of exactly that diagram can be compared with the
generator's sign, and its record (:func:`~hepkit_renorm.diagrams.record`) evaluated with the package's loop
back-end. A written vertex is mapped to the family of its store entry with ``eps`` power 0; an entry with several
powers is written as one vertex with a Laurent coupling, which a multiplet-level key cannot split (such entries
raise ``KeyError``).
"""

from __future__ import annotations

import itertools
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction

from .diagrams import Topology, VertexFamily, canonical_topology, automorphisms, line_fields, line_keys
from .output import WrittenModel
from .spec import Model

__all__ = ["Generated", "component_tuples", "generated_keys", "generation_options", "process", "topology"]

_SIGN = re.compile(r"GrassmannSign\((-?\d+)\)")


@dataclass(frozen=True)
class Generated:
    """One component diagram: the external particles, the particles of its internal lines and the symmetry factor
    ``1/|Aut|`` of the component graph (HepKIT's ``symmetry_factor`` is ``|Aut|``); it equals the multiplet-level
    factor when no line carries components. Format version 2 only: ``sign``, the generator's global Wick sign
    (``GrassmannSign``) in the class leg order, and ``topology``, the diagram at multiplet level with the
    generator's slot assignment (module docstring; its ``symmetry_factor`` is that of the multiplet graph);
    ``determined`` is false if the slots of equal Grassmann-odd particles at a vertex could not be read from the
    numerator (the topology is then valid but its sign need not refer to the generator's slot choice)."""

    particles: tuple[str, ...]
    lines: tuple[str, ...]
    symmetry_factor: Fraction
    sign: int | None = None
    topology: Topology | None = None
    determined: bool = True


def component_tuples(written: WrittenModel, fields: Sequence[str]) -> list[tuple[str, ...]]:
    """Every choice of written particles (one per leg) for a class of package fields, in leg order; none if a
    field is not written (a field without vertices, such as the source of an abelian ghost)."""
    rmap = written.reverse_map
    options = []
    for f in fields:
        names = sorted(n for n, rec in rmap.particles.items() if rec.field == f)
        if not names:
            return []
        options.append(names)
    return list(itertools.product(*options))


def process(written: WrittenModel, particles: Sequence[str]) -> tuple[list[str], list[str], dict[int, int]]:
    """Incoming and outgoing particle lists and the map HepKIT external index -> leg position. A leg of an
    antiparticle (negative PDG code) is the outgoing particle."""
    rmap = written.reverse_map
    inc, out = [], []
    for k, name in enumerate(particles):
        rec = rmap.particles[name]
        if rec.pdg_code < 0:
            out.append((k, rec.antiname))
        else:
            inc.append((k, name))
    order = inc + out
    return [n for _, n in inc], [n for _, n in out], {i: k for i, (k, _) in enumerate(order)}


def _leg_particle(written: WrittenModel, half_edge) -> str:
    """The particle a vertex sees on a half-edge (UFO legs are incoming): the edge's particle at its sink, the
    antiparticle at its source."""
    name = half_edge.edge.particle_name
    return name if half_edge.flow == "sink" else written.reverse_map.particles[name].antiname


def _numerator_matches(rule: Mapping, lorentz: Mapping[str, str], numerator: str, hedge: Mapping[int, int]) -> bool:
    """Whether the generator's vertex numerator is exactly ``coupling * f(...)`` of the written rule with leg ``k``
    on the half-edge ``hedge[k]`` (rules with one coupling, a single structure constant ``f(k1,k2,k3)`` and the
    Lorentz structure ``1``; the lowered ``f`` is antisymmetric, so an exchange of two legs flips its sign)."""
    from symbolica import Expression

    match = re.fullmatch(r"f\((\d+),(\d+),(\d+)\)", "".join(rule["color_structures"]))
    if match is None or len(rule["lorentz_structures"]) != 1 or lorentz[rule["lorentz_structures"][0]] != "1":
        return False
    args = ",".join(f"spenso::coad(8,gammalooprs::hedge({hedge[int(k) - 1]},1))" for k in match.groups())
    expected = Expression.parse(f"UFO::{rule['couplings'][0][0]}*spenso::f({args})")
    return (Expression.parse(numerator) - expected).expand() == Expression.num(0)


def topology(
    diagram,
    written: WrittenModel,
    model: Model,
    fields: Sequence[str],
    families: Sequence[VertexFamily],
    keys: set[tuple[str, str]],
    index: Mapping[int, int],
) -> tuple[Topology, bool]:
    """The multiplet-level topology of a generated diagram with the generator's slot assignment (symmetry factor
    not computed), and whether the slots of every Grassmann-odd particle are determined (equal odd particles at a
    vertex: by :func:`_numerator_matches`)."""
    rmap = written.reverse_map
    fam_of = {fam.name: i for i, fam in enumerate(families) if fam.power == 0}
    rules = {r["name"]: r for r in written.data["vertex_rules"]}
    lorentz = {x["name"]: x["structure"] for x in written.data["lorentz_structures"]}
    halves: dict[int, list] = {}
    for h in diagram.half_edges:
        halves.setdefault(h.vertex, []).append(h)
    vertices, slot_of, determined, order = [], {}, True, diagram.loop_count
    for n, v in enumerate(diagram.vertices):
        rec = rmap.vertex(v.interaction)
        if rec.entry not in fam_of:
            raise KeyError(f"vertex {v.interaction} of entry {rec.entry} is not in the families")
        vertices.append((fam_of[rec.entry], tuple(rec.fields)))
        order += families[fam_of[rec.entry]].loop_order
        by_particle: dict[str, list] = {}
        for h in halves[v.id]:
            by_particle.setdefault(_leg_particle(written, h), []).append(h)
        assign, ambiguous = {}, []
        for particle, hs in by_particle.items():
            slots = [k for k, p in enumerate(rec.particles) if p == particle]
            if len(slots) != len(hs):
                raise ValueError(f"vertex {v.interaction} does not match its half-edges")
            assign.update(zip(slots, hs))
            if len(hs) > 1 and model.fields[rmap.particles[particle].field].odd:
                ambiguous.append((slots, hs))
        if ambiguous:  # equal odd particles: the slot order that reproduces the numerator (even ones: any)
            found = []
            for perms in itertools.product(*(itertools.permutations(hs) for _, hs in ambiguous)):
                trial = dict(assign)
                for (slots, _), perm in zip(ambiguous, perms):
                    trial.update(zip(slots, perm))
                if _numerator_matches(rules[v.interaction], lorentz, v.numerator, {k: h.id for k, h in trial.items()}):
                    found.append(trial)
            if len(found) == 1:
                assign = found[0]
            else:
                determined = False
        for k, h in assign.items():
            slot_of[h.id] = (n, k)
    externals: dict[int, tuple[int, int]] = {}
    lines = []
    for e in diagram.edges:
        ends = [h for hs in halves.values() for h in hs if h.edge.id == e.id]
        if e.is_external:
            externals[index[e.external_index]] = slot_of[ends[0].id]
            continue
        a, b = (slot_of[h.id] for h in ends)
        a_is_x, xy = line_fields(vertices[a[0]][1][a[1]], vertices[b[0]][1][b[1]], keys)
        lines.append((a, b, xy) if a_is_x else (b, a, xy))
    exts = [externals[k] for k in range(len(externals))]
    key, canonical = canonical_topology(vertices, exts, lines)
    new = {old: n for n, old in enumerate(canonical)}  # vertices in the canonical order, as the enumeration
    verts = tuple(vertices[old] for old in canonical)
    exts = tuple((new[v], j) for v, j in exts)
    lines = tuple(sorted(((new[a[0]], a[1]), (new[b[0]], b[1]), xy) for a, b, xy in lines))
    power = sum(families[f].power for f, _ in verts)
    return Topology(tuple(fields), verts, exts, lines, key, Fraction(1), diagram.loop_count, order, power), determined


def generation_options(
    written: WrittenModel,
    model: Model,
    fields: Sequence[str],
    *,
    loops: int = 1,
    order: int | None = None,
    insertions: int = 0,
) -> dict:
    """The HepKIT generation options of a class (module docstring): the declared semantics for a model in format
    version 2, today's workarounds for a v1 file (the filter of internal sources is added by
    :func:`generated_keys`). ``order`` (default ``loops``) is the total loop order."""
    common = {
        "loops": loops,
        "self_energy": None,
        "tadpoles": None,
        "zero_snails": None,
        "progress": None,
        "threads": 1,
    }
    ct = (loops if order is None else order) - loops
    if written.data.get("schema_version") == 2:
        return {
            **common,
            "total_loop_order": loops + ct,
            "role_counts": {"breaking": (insertions, insertions)},
            "lorentz_spaces": "split",
            "grassmann_signs": "wick",
        }
    orders = written.options.orders
    coupling_orders = {orders.breaking: insertions, orders.source: sum(1 for f in fields if model.fields[f].is_source)}
    if orders.loop in written.reverse_map.orders:
        coupling_orders[orders.loop] = ct
    return {**common, "coupling_orders": coupling_orders, "max_vertices": 2 * loops - 2 + len(fields) + ct}


def generated_keys(
    written: WrittenModel,
    model: Model,
    fields: Sequence[str],
    families: Sequence[VertexFamily],
    propagators: Iterable[tuple[str, str]],
    *,
    loops: int = 1,
    order: int | None = None,
    insertions: int = 0,
    tuples: Sequence[Sequence[str]] | None = None,
) -> dict[tuple, list[Generated]]:
    """The canonical keys of the multiplet-level graphs generated by HepKIT for a class (module docstring), each
    with its component diagrams. ``order`` (default ``loops``) is the total order ``l``: the counterterm vertices
    carry ``l - loops`` units of the written loop order (``CT``). ``tuples`` defaults to :func:`component_tuples`."""
    hk_model = written.load()
    rmap = written.reverse_map
    keys = set(line_keys(propagators))
    native = written.data.get("schema_version") == 2
    options = generation_options(written, model, fields, loops=loops, order=order, insertions=insertions)
    source_pdgs = {abs(rec.pdg_code) for rec in rmap.particles.values() if model.fields[rec.field].is_source}

    def no_internal_sources(graph, _n) -> bool:
        nodes = graph.nodes()
        for u, v, _d, pdg in graph.edges():
            if abs(int(str(pdg))) in source_pdgs and int(str(nodes[u][1])) == 0 and int(str(nodes[v][1])) == 0:
                return False
        return True

    if not native and any(model.fields[f].is_source for f in fields):
        options["filter"] = no_internal_sources
    out: dict[tuple, list[Generated]] = {}
    for particles in tuples if tuples is not None else component_tuples(written, fields):
        inc, outg, index = process(written, particles)
        opts = dict(options)
        if native:
            opts["grassmann_leg_order"] = sorted(index, key=index.get)
        for d in hk_model.process(inc, outg).generate_diagrams(**opts):
            lines = tuple(sorted(e.particle_name for e in d.internal_edges))
            top, determined = topology(d, written, model, fields, families, keys, index)
            gen = Generated(tuple(particles), lines, 1 / Fraction(str(d.symmetry_factor)))
            if native:
                sign = _SIGN.search(d.overall_factor)
                top = Topology(
                    top.legs,
                    top.vertices,
                    top.externals,
                    top.lines,
                    top.key,
                    Fraction(1, len(automorphisms(top))),
                    top.loops,
                    top.order,
                    top.power,
                )
                gen = Generated(
                    gen.particles, lines, gen.symmetry_factor, int(sign.group(1)) if sign else None, top, determined
                )
            out.setdefault(top.key, []).append(gen)
    return out
