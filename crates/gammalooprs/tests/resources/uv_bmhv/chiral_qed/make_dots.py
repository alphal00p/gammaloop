"""Write the DOT graphs of abelian chiral QED for the BMHV chiral-QED tests
(GammaLoop's DOT format with explicit numerators, as the toy graphs of toy_two_loop/).

Feynman rules (Minkowski, the conventions of the independent computation A of
values.json, exact SymPy, not part of this repository; unit charge):
  fermion (full Dirac line, sterile partner included)  i kslash / k^2
  photon (Feynman gauge, full metric)                  -i g_{mu nu} / k^2
  psibar A_mu psi                                      i gbar^mu P_R
  Delta_1 (c in, psi(p) in, psibar(p') out)            phat_slash P_L - p'hat_slash P_R   (no i)
  finite counterterms (ct_finite, loop order 1), the loop factor in the coupling
  symbol: K  c_K lbar_slash P_R (c_K = 1), V  c_V gbar^mu P_R (c_V = -1),
  AA  c_AA kbar^2 gbar^{mu nu} (c_AA = 1/3)
  closed fermion loop: overall factor -1.
A barred index met by a full metric is carried by Idenso's embedding
PiBar(mink(d, mu), mink(4, x)); an open photon slot is a barred index. Every
photon vertex of the model is barred, so a photon propagator may also be
written as the barred metric, with the same value: f1 is written so (the
forest does not yet expand PiBar(mu, kbar/t) in a parent's Taylor step, see
uv_bmhv_chiral_qed.rs), f1_pibar is the same graph in the form of the model.

Run: python3 make_dots.py <output directory>
"""

import os
import sys

I = "1\U0001d456"
D, DH = "UFO::d", "UFO::dh"


def mink(dim, idx):
    return f"spenso::mink({dim},{idx})"


def bis(idx):
    return f"spenso::bis(4,{idx})"


def hedge(h):
    return f"hedge({h})"


def gamma(a, b, mu):
    return f"spenso::gamma({a},{b},{mu})"


def q(e, mu):
    return f"Q({e},{mu})"


class Graph:
    def __init__(self, name, overall="1", barred_photons=False):
        self.name, self.overall = name, overall
        # every photon vertex of the model is barred: the photon propagator may be
        # written as the barred metric (identical value) instead of the full one
        # met by PiBar at the vertices
        self.barred_photons = barred_photons
        self.vertices = {}  # name -> (rule, builder, dod)
        self.order = []
        self.edges = []  # dicts
        self.n_ext = 0

    def vertex(self, name, rule, builder, dod):
        self.vertices[name] = (rule, builder, dod)
        self.order.append(name)

    def ext_in(self, particle, v, ufo):
        assert len(self.edges) == self.n_ext, "externals first"
        self.edges.append(
            dict(particle=particle, src=None, dst=v, sufo=None, dufo=ufo, lmb=None)
        )
        self.n_ext += 1
        return len(self.edges) - 1

    def ext_out(self, particle, v, ufo):
        assert len(self.edges) == self.n_ext, "externals first"
        self.edges.append(
            dict(particle=particle, src=v, dst=None, sufo=ufo, dufo=None, lmb=None)
        )
        self.n_ext += 1
        return len(self.edges) - 1

    def edge(self, particle, src, dst, sufo, dufo, lmb=None):
        self.edges.append(
            dict(particle=particle, src=src, dst=dst, sufo=sufo, dufo=dufo, lmb=lmb)
        )
        return len(self.edges) - 1

    def hedges(self, e):
        """(source hedge, sink hedge) of edge e (None at an external end)."""
        if e < self.n_ext:
            edge = self.edges[e]
            return (e, None) if edge["dst"] is None else (None, e)
        base = self.n_ext + 2 * (e - self.n_ext)
        return base, base + 1

    def at(self, v, e):
        """The hedge of edge e at vertex v."""
        s, t = self.hedges(e)
        edge = self.edges[e]
        if edge["src"] == v:
            return s
        assert edge["dst"] == v, (self.name, v, e)
        return t

    def is_external(self, e):
        return e < self.n_ext

    def edge_num(self, e):
        edge = self.edges[e]
        if self.is_external(e):
            return "1"
        s, t = self.hedges(e)
        if edge["particle"] == "psi":
            mu = mink(D, f"edge({e},1)")
            return f"{I}*{q(e, mu)}*{gamma(bis(hedge(t)), bis(hedge(s)), mu)}"
        if edge["particle"] == "A":
            dim = 4 if self.barred_photons else D
            return f"-{I}*spenso::g({mink(dim, hedge(s))},{mink(dim, hedge(t))})"
        raise ValueError(edge["particle"])

    def write(self, directory):
        lines = [
            f"digraph {self.name} {{",
            '  num = "1";',
            f'  overall_factor = "{self.overall}";',
            f'  overall_factor_evaluated = "{self.overall}";',
            '  projector = "1";',
        ]
        for v in self.order:
            rule, builder, dod = self.vertices[v]
            lines.append(
                f'  {v} [int_id="{rule}" dod="{dod}" num="{builder(self, v)}"];'
            )
        for i in range(self.n_ext):
            lines.append(f"  ext{i} [style=invis];")
        for e, edge in enumerate(self.edges):
            s, t = self.hedges(e)
            src = f"ext{e}" if edge["src"] is None else f"{edge['src']}:{s}"
            dst = f"ext{e}" if edge["dst"] is None else f"{edge['dst']}:{t}"
            attrs = [f"id={e}"]
            if edge["particle"] in ("A", "gh"):
                attrs.append("dir=none")
            if edge["sufo"] is not None:
                attrs.append(f'source="{{ufo_order:{edge["sufo"]}}}"')
            if edge["dufo"] is not None:
                attrs.append(f'sink="{{ufo_order:{edge["dufo"]}}}"')
            attrs.append(f'dod="{-1 if edge["particle"] == "psi" else -2}"')
            if edge["lmb"] is not None:
                attrs.append(f'lmb_id="{edge["lmb"]}"')
            attrs.append(f'num="{self.edge_num(e)}"')
            attrs.append(f'particle="{edge["particle"]}"')
            lines.append(f"  {src} -> {dst} [{' '.join(attrs)}];")
        lines.append("}")
        with open(os.path.join(directory, f"{self.name}.dot"), "w") as f:
            f.write("\n".join(lines) + "\n")


def dummy(v, tag):
    return f"cqed::{v}_{tag}"


# Vertex builders. Fermion legs: `out` is the edge of the outgoing fermion
# (psibar), `inn` the incoming one; `ph` the photon edge.
def aff(out, ph, inn):
    def build(g, v):
        s, x = dummy(v, "s"), dummy(v, "x")
        if g.is_external(ph) or g.barred_photons:
            index = mink(4, hedge(g.at(v, ph)))
            carrier = ""
        else:
            index = mink(4, x)
            carrier = f"*spenso::PiBar({mink(D, hedge(g.at(v, ph)))},{index})"
        return (
            f"{I}*{gamma(bis(hedge(g.at(v, out))), bis(s), index)}{carrier}"
            f"*spenso::projp({bis(s)},{bis(hedge(g.at(v, inn)))})"
        )

    return build


def vct(out, ph, inn):
    """c_V gbar^mu P_R (c_V = -1), the loop factor in UFO::GC_CTFIN_V."""

    def build(g, v):
        s, x = dummy(v, "s"), dummy(v, "x")
        index = mink(4, x)
        return (
            f"-UFO::GC_CTFIN_V*{gamma(bis(hedge(g.at(v, out))), bis(s), index)}"
            f"*spenso::PiBar({mink(D, hedge(g.at(v, ph)))},{index})"
            f"*spenso::projp({bis(s)},{bis(hedge(g.at(v, inn)))})"
        )

    return build


def delta(out, inn):
    """phat_slash P_L - p'hat_slash P_R, p = Q(inn) flowing in, p' = Q(out) flowing out."""

    def build(g, v):
        s1, s2, y1, y2 = (dummy(v, t) for t in ("s1", "s2", "y1", "y2"))
        o, i = bis(hedge(g.at(v, out))), bis(hedge(g.at(v, inn)))
        return (
            f"{gamma(o, bis(s1), mink(DH, y1))}*{q(inn, mink(DH, y1))}*spenso::projm({bis(s1)},{i})"
            f"-{gamma(o, bis(s2), mink(DH, y2))}*{q(out, mink(DH, y2))}*spenso::projp({bis(s2)},{i})"
        )

    return build


def kct(out, inn):
    """c_K lbar_slash P_R (c_K = 1), l = Q(inn); the loop factor in UFO::GC_CTFIN_K."""

    def build(g, v):
        s, x = dummy(v, "s"), dummy(v, "x")
        return (
            f"UFO::GC_CTFIN_K*{gamma(bis(hedge(g.at(v, out))), bis(s), mink(4, x))}"
            f"*{q(inn, mink(4, x))}*spenso::projp({bis(s)},{bis(hedge(g.at(v, inn)))})"
        )

    return build


def aact(a, b):
    """c_AA kbar^2 gbar^{mu nu} (c_AA = 1/3), k = Q(a); the loop factor in UFO::GC_CTFIN_AA."""

    def build(g, v):
        x, y = dummy(v, "x"), dummy(v, "y")
        return (
            f"UFO::GC_CTFIN_AA/3*{q(a, mink(4, x))}*{q(a, mink(4, x))}"
            f"*spenso::PiBar({mink(D, hedge(g.at(v, a)))},{mink(4, y)})"
            f"*spenso::PiBar({mink(D, hedge(g.at(v, b)))},{mink(4, y)})"
        )

    return build


# ufo orders: V_AFF / V_CTFIN_V [A, psi, psi~]; V_DELTA [gh, psi, psi~];
# V_CTFIN_K [psi, psi~]; V_CTFIN_AA [A, A].
OUT, IN, PH = 2, 1, 0


def line_graph(name, overall, chain, photons, inner=None, lmb=()):
    """An open fermion line of the class (gh, psibar, psi): externals e0 the
    ghost (into the Delta vertex), e1 psi in, e2 psibar out. `chain` lists the
    vertices from the outgoing end to the incoming end as (name, kind);
    `photons` the internal photon edges as (vertex, vertex); `inner` an
    optional closed loop (photon ends replaced: see f1)."""
    g = Graph(name, overall)
    kinds = dict(chain)
    names = [v for v, _ in chain]
    delta_v = next(v for v, k in chain if k == "delta")
    g.ext_in("gh", delta_v, 0)
    first_in = names[-1]
    last_out = names[0]
    e_in = g.ext_in("psi", first_in, IN if kinds[first_in] != "kct" else 0)
    e_out = g.ext_out("psi", last_out, OUT if kinds[last_out] != "kct" else 1)
    # fermion edges along the line, from the incoming end to the outgoing end
    fermions = {}
    rev = names[::-1]
    for a, b in zip(rev, rev[1:]):
        sufo = OUT if kinds[a] != "kct" else 1
        dufo = IN if kinds[b] != "kct" else 0
        fermions[(a, b)] = g.edge("psi", a, b, sufo, dufo, lmb=dict(lmb).get((a, b)))
    phedges = {}
    for a, b in photons:
        ufo_a = PH if kinds.get(a) != "aact" else 0
        ufo_b = PH if kinds.get(b) != "aact" else 1
        phedges[(a, b)] = g.edge("A", a, b, ufo_a, ufo_b, lmb=dict(lmb).get((a, b)))
    if inner:
        inner(g, kinds, phedges, dict(lmb))

    # vertex numerators
    def fin(v):
        i = rev.index(v)
        return e_in if i == 0 else fermions[(rev[i - 1], v)]

    def fout(v):
        i = rev.index(v)
        return e_out if i == len(rev) - 1 else fermions[(v, rev[i + 1])]

    def photon_of(v):
        found = [e for (a, b), e in phedges.items() if v in (a, b)]
        assert len(found) == 1, (name, v, found)
        return found[0]

    for v, kind in chain:
        if kind == "aff":
            g.vertex(v, "V_AFF", aff(fout(v), photon_of(v), fin(v)), 0)
        elif kind == "vct":
            g.vertex(v, "V_CTFIN_V", vct(fout(v), photon_of(v), fin(v)), 0)
        elif kind == "kct":
            g.vertex(v, "V_CTFIN_K", kct(fout(v), fin(v)), 1)
        elif kind == "delta":
            g.vertex(v, "V_DELTA", delta(fout(v), fin(v)), 1)
    return g, phedges


def f1_graph(name, barred):
    g = Graph(name, "-1", barred_photons=barred)
    g.ext_in("gh", "vD", 0)
    e1 = g.ext_in("psi", "vB", IN)
    e2 = g.ext_out("psi", "vA", OUT)
    e3 = g.edge("psi", "vB", "vD", OUT, IN, lmb=0)
    e4 = g.edge("psi", "vD", "vA", OUT, IN)
    e5 = g.edge("A", "vA", "vM", PH, PH)
    e6 = g.edge("psi", "vM", "vN", OUT, IN, lmb=1)
    e7 = g.edge("psi", "vN", "vM", OUT, IN)
    e8 = g.edge("A", "vN", "vB", PH, PH)
    g.vertex("vA", "V_AFF", aff(e2, e5, e4), 0)
    g.vertex("vD", "V_DELTA", delta(e4, e3), 1)
    g.vertex("vB", "V_AFF", aff(e3, e8, e1), 0)
    g.vertex("vM", "V_AFF", aff(e6, e5, e7), 0)
    g.vertex("vN", "V_AFF", aff(e7, e8, e6), 0)
    return g


def write_all(directory):
    graphs = []
    # --- one loop -------------------------------------------------------
    g = Graph("sigma1")
    e0 = g.ext_in("psi", "vB", IN)
    e1 = g.ext_out("psi", "vA", OUT)
    e2 = g.edge("psi", "vB", "vA", OUT, IN, lmb=0)
    e3 = g.edge("A", "vA", "vB", PH, PH)
    g.vertex("vA", "V_AFF", aff(e1, e3, e2), 0)
    g.vertex("vB", "V_AFF", aff(e2, e3, e0), 0)
    graphs.append(g)

    g = Graph("gamma1")
    e0 = g.ext_in("psi", "vC", IN)
    e1 = g.ext_out("psi", "vA", OUT)
    e2 = g.ext_in("A", "vB", PH)
    e3 = g.edge("psi", "vC", "vB", OUT, IN)
    e4 = g.edge("psi", "vB", "vA", OUT, IN)
    e5 = g.edge("A", "vA", "vC", PH, PH, lmb=0)
    g.vertex("vA", "V_AFF", aff(e1, e5, e4), 0)
    g.vertex("vB", "V_AFF", aff(e4, e2, e3), 0)
    g.vertex("vC", "V_AFF", aff(e3, e5, e0), 0)
    graphs.append(g)

    g, _ = line_graph(
        "ghff1",
        "1",
        [("vA", "aff"), ("vD", "delta"), ("vB", "aff")],
        [("vA", "vB")],
        lmb=[(("vA", "vB"), 0)],
    )
    graphs.append(g)

    g = Graph("pi1", "-1")
    e0 = g.ext_in("A", "vA", PH)
    e1 = g.ext_out("A", "vB", PH)
    e2 = g.edge("psi", "vA", "vB", OUT, IN)
    e3 = g.edge("psi", "vB", "vA", OUT, IN, lmb=0)
    g.vertex("vA", "V_AFF", aff(e2, e0, e3), 0)
    g.vertex("vB", "V_AFF", aff(e3, e1, e2), 0)
    graphs.append(g)

    # gh-A: e0 ghost in, e1 photon out (open slot)
    g = Graph("gha1", "-1")
    e0 = g.ext_in("gh", "vD", 0)
    e1 = g.ext_out("A", "vN", PH)
    e2 = g.edge("psi", "vD", "vN", OUT, IN)
    e3 = g.edge("psi", "vN", "vD", OUT, IN, lmb=0)
    g.vertex("vD", "V_DELTA", delta(e2, e3), 1)
    g.vertex("vN", "V_AFF", aff(e3, e1, e2), 0)
    graphs.append(g)

    # gh-A with the finite counterterms of the fermion (one loop, order two)
    for name, arc in (("gha_ctk_a", "a"), ("gha_ctk_b", "b")):
        g = Graph(name, "-1")
        e0 = g.ext_in("gh", "vD", 0)
        e1 = g.ext_out("A", "vN", PH)
        if arc == "a":  # K on the line from vN back to vD
            e2 = g.edge("psi", "vD", "vN", OUT, IN)
            e3 = g.edge("psi", "vN", "vK", OUT, 0, lmb=0)
            e4 = g.edge("psi", "vK", "vD", 1, IN)
            g.vertex("vD", "V_DELTA", delta(e2, e4), 1)
            g.vertex("vN", "V_AFF", aff(e3, e1, e2), 0)
            g.vertex("vK", "V_CTFIN_K", kct(e4, e3), 1)
        else:  # K on the line from vD to vN
            e2 = g.edge("psi", "vD", "vK", OUT, 0)
            e3 = g.edge("psi", "vK", "vN", 1, IN)
            e4 = g.edge("psi", "vN", "vD", OUT, IN, lmb=0)
            g.vertex("vD", "V_DELTA", delta(e2, e4), 1)
            g.vertex("vN", "V_AFF", aff(e4, e1, e3), 0)
            g.vertex("vK", "V_CTFIN_K", kct(e3, e2), 1)
        graphs.append(g)

    g = Graph("gha_ctv", "-1")
    e0 = g.ext_in("gh", "vD", 0)
    e1 = g.ext_out("A", "vN", PH)
    e2 = g.edge("psi", "vD", "vN", OUT, IN)
    e3 = g.edge("psi", "vN", "vD", OUT, IN, lmb=0)
    g.vertex("vD", "V_DELTA", delta(e2, e3), 1)

    def vct_open(out, ph, inn):
        def build(gg, v):
            s = dummy(v, "s")
            return (
                f"-UFO::GC_CTFIN_V*{gamma(bis(hedge(gg.at(v, out))), bis(s), mink(4, hedge(gg.at(v, ph))))}"
                f"*spenso::projp({bis(s)},{bis(hedge(gg.at(v, inn)))})"
            )

        return build

    g.vertex("vN", "V_CTFIN_V", vct_open(e3, e1, e2), 0)
    graphs.append(g)

    # --- two loops, class (gh, A) ----------------------------------------
    def gha_two_loop(name, loop, photon, lmb):
        """`loop`: the fermion loop as vertices in the direction of the fermion
        flow, starting at the Delta vertex vD; vN carries the external photon."""
        g = Graph(name, "-1")
        g.ext_in("gh", "vD", 0)
        e1 = g.ext_out("A", "vN", PH)
        fermions = {}
        ring = loop + [loop[0]]
        for a, b in zip(ring, ring[1:]):
            fermions[(a, b)] = g.edge("psi", a, b, OUT, IN, lmb=lmb.get((a, b)))
        ph = g.edge("A", photon[0], photon[1], PH, PH, lmb=lmb.get(photon))
        for i, v in enumerate(loop):
            prev, nxt = ring[i - 1] if i else loop[-1], ring[i + 1]
            fin, fout = fermions[(prev, v)], fermions[(v, nxt)]
            if v == "vD":
                g.vertex(v, "V_DELTA", delta(fout, fin), 1)
            elif v == "vN":
                g.vertex(v, "V_AFF", aff(fout, e1, fin), 0)
            else:
                g.vertex(v, "V_AFF", aff(fout, ph, fin), 0)
        return g

    graphs.append(
        gha_two_loop(
            "g_se1",
            ["vD", "vN", "vS", "vR"],
            ("vR", "vS"),
            {("vN", "vS"): 0, ("vS", "vR"): 1},
        )
    )
    graphs.append(
        gha_two_loop(
            "g_se2",
            ["vD", "vS", "vR", "vN"],
            ("vR", "vS"),
            # the mirror of g_se1's routing (outer momentum between the
            # self-energy and vN, inner one in the self-energy); the routing
            # {("vN", "vD"): 0, ("vS", "vR"): 1} took 100 min to its split
            # guard on this base
            {("vR", "vN"): 0, ("vS", "vR"): 1},
        )
    )
    graphs.append(
        gha_two_loop(
            "g_se1_photon_lmb",
            ["vD", "vN", "vS", "vR"],
            ("vR", "vS"),
            # g_se1 in a second routing (the inner loop momentum on the photon
            # instead of the fermion edge vS -> vR): the same value
            {("vN", "vS"): 0, ("vR", "vS"): 1},
        )
    )
    graphs.append(
        gha_two_loop(
            "g_v",
            ["vD", "vS", "vN", "vR"],
            ("vR", "vS"),
            {("vR", "vD"): 0, ("vN", "vR"): 1},
        )
    )

    # --- two loops and their one-loop counterterm graphs, class (gh, psibar, psi)
    # F1: Pi^(1) on the photon of the one-loop triangle (outer photons vA-vM, vN-vB);
    # f1 with barred photon propagators, f1_pibar in the form of the model's
    # Feynman rules (full metric, PiBar at the vertices)
    for name, barred in (("f1", True), ("f1_pibar", False)):
        graphs.append(f1_graph(name, barred))

    g = Graph("f1_ctfin", "1")
    g.ext_in("gh", "vD", 0)
    e1 = g.ext_in("psi", "vB", IN)
    e2 = g.ext_out("psi", "vA", OUT)
    e3 = g.edge("psi", "vB", "vD", OUT, IN, lmb=0)
    e4 = g.edge("psi", "vD", "vA", OUT, IN)
    e5 = g.edge("A", "vA", "vX", PH, 0)
    e6 = g.edge("A", "vX", "vB", 1, PH)
    g.vertex("vA", "V_AFF", aff(e2, e5, e4), 0)
    g.vertex("vD", "V_DELTA", delta(e4, e3), 1)
    g.vertex("vB", "V_AFF", aff(e3, e6, e1), 0)
    g.vertex("vX", "V_CTFIN_AA", aact(e5, e6), 2)
    graphs.append(g)

    specs = [
        (
            "f2a",
            [
                ("vA", "aff"),
                ("vB", "aff"),
                ("vC", "aff"),
                ("vD", "delta"),
                ("vE", "aff"),
            ],
            [("vA", "vE"), ("vB", "vC")],
        ),
        (
            "f2b",
            [
                ("vA", "aff"),
                ("vD", "delta"),
                ("vB", "aff"),
                ("vC", "aff"),
                ("vE", "aff"),
            ],
            [("vA", "vE"), ("vB", "vC")],
        ),
        (
            "f3a",
            [
                ("vB", "aff"),
                ("vA", "aff"),
                ("vC", "aff"),
                ("vD", "delta"),
                ("vE", "aff"),
            ],
            [("vA", "vE"), ("vB", "vC")],
        ),
        (
            "f3b",
            [
                ("vA", "aff"),
                ("vD", "delta"),
                ("vB", "aff"),
                ("vE", "aff"),
                ("vC", "aff"),
            ],
            [("vA", "vE"), ("vB", "vC")],
        ),
        (
            "f4",
            [
                ("vA", "aff"),
                ("vB", "aff"),
                ("vD", "delta"),
                ("vC", "aff"),
                ("vE", "aff"),
            ],
            [("vA", "vE"), ("vB", "vC")],
        ),
        (
            "f5",
            [
                ("vA", "aff"),
                ("vB", "aff"),
                ("vD", "delta"),
                ("vC", "aff"),
                ("vE", "aff"),
            ],
            [("vA", "vC"), ("vB", "vE")],
        ),
        (
            "f2a_ctfin",
            [("vA", "aff"), ("vK", "kct"), ("vD", "delta"), ("vE", "aff")],
            [("vA", "vE")],
        ),
        (
            "f2b_ctfin",
            [("vA", "aff"), ("vD", "delta"), ("vK", "kct"), ("vE", "aff")],
            [("vA", "vE")],
        ),
        ("f3a_ctfin", [("vV", "vct"), ("vD", "delta"), ("vE", "aff")], [("vV", "vE")]),
        ("f3b_ctfin", [("vA", "aff"), ("vD", "delta"), ("vV", "vct")], [("vA", "vV")]),
    ]
    # f4, f5: the Delta vertex sits inside both photons; with both loop
    # momenta on the photons, both hatted momenta of the Delta vertex carry
    # both loop momenta. Routed instead with the fermion edge vD -> vB as the
    # first loop momentum, so that the Delta vertex sees one loop momentum
    # (the value does not depend on the routing).
    routing = {
        "f4": [(("vD", "vB"), 0), (("vB", "vC"), 1)],
        "f5": [(("vD", "vB"), 0), (("vA", "vC"), 1)],
    }
    for name, chain, photons in specs:
        lmb = routing.get(name, [(p, i) for i, p in enumerate(photons)])
        g, _ = line_graph(name, "1", chain, photons, lmb=lmb)
        graphs.append(g)

    os.makedirs(directory, exist_ok=True)
    for g in graphs:
        g.write(directory)
    return [g.name for g in graphs]


if __name__ == "__main__":
    print(" ".join(write_all(sys.argv[1])))
