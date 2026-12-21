"""Graphica algorithms preserve the public half-edge graph and its payloads."""

import copy
import unittest
from collections import Counter
from itertools import permutations

from symbolica import S
from symbolica.community import graph as g


def link(a, b, *, data=0, orientation=g.Orientation.Undirected, **kwargs):
    return g.edge(
        g.source(a), second=g.sink(b), data=data, orientation=orientation, **kwargs
    )


class AlgorithmsTests(unittest.TestCase):
    def test_graphica_generation_fixtures(self):
        gluon = g.EdgeSignature(S("g"))
        quark = g.EdgeSignature(S("q"), direction=False)
        for external, signatures, loops, expected in (
            (2, [[gluon] * 3, [quark.flip(), quark, gluon], [gluon] * 4], 3, 210),
            (4, [[gluon] * 3, [gluon] * 4], 2, 278),
        ):
            with self.subTest(external=external, loops=loops):
                plan = g.Theory(signatures).query(
                    g.Legs([(i + 1, gluon) for i in range(external)]),
                    loops=range(loops + 1),
                    structure=g.Structure(
                        bridges=g.Bridges.at_most(0), self_loops=True
                    ),
                )
                diagrams = list(plan.diagrams())
                self.assertEqual(len(diagrams), expected)
                self.assertEqual(plan.count().diagrams, expected)
                for diagram in diagrams:
                    self.assertEqual(
                        diagram.graph().canonize()[2], diagram.symmetry_factor()
                    )

    def test_graphica_canonical_symmetry_fixture(self):
        # The colored nine-vertex fixture from Graphica's canonicalization suite.
        labels = [1, 0, 1, 0, 2, 0, 1, 0, 1]
        pairs = [
            (0, 1),
            (0, 3),
            (1, 2),
            (1, 3),
            (1, 4),
            (1, 5),
            (2, 5),
            (3, 4),
            (3, 6),
            (3, 7),
            (4, 5),
            (4, 7),
            (5, 7),
            (5, 8),
            (6, 7),
            (7, 8),
        ]
        graph = g.build(
            *(g.node(str(i), data=value) for i, value in enumerate(labels)),
            *(link(str(a), str(b)) for a, b in pairs),
        )
        canonical, mapping, size, orbit = graph.canonize()
        self.assertEqual(size, 8)
        self.assertEqual(sorted(Counter(orbit).values()), [1, 4, 4])
        for old, new in enumerate(mapping):
            self.assertEqual(canonical.node(new).data, labels[old])

    def test_graphica_generation_filter_fixture(self):
        gluon = g.EdgeSignature(S("g"))
        quark = g.EdgeSignature(S("q"), direction=False)

        def at_most_one_cubic_gluon_vertex(view):
            graph = view.graph()
            self.assertIs(type(graph), g.Graph)
            count = 0
            for node in graph.nodes()[: view.n_vertices]:
                # Graphica counts each self-loop once in the incident edge list.
                edges = {port.edge.index: port.edge for port in node.incidence}
                if len(edges) == 3 and all(
                    edge.data == gluon.data for edge in edges.values()
                ):
                    count += 1
                    if count == 2:
                        return False
            return True

        plan = g.Theory([[gluon] * 3, [quark.flip(), quark, gluon], [gluon] * 4]).query(
            g.Legs([(1, gluon), (2, gluon)]),
            loops=range(5),
            structure=g.Structure(bridges=g.Bridges.at_most(0), self_loops=True),
            select=at_most_one_cubic_gluon_vertex,
        )
        self.assertEqual(plan.count().diagrams, 845)
        self.assertEqual(len(list(plan.diagrams())), 845)

    def test_graphica_permutation_fixture(self):
        pairs = [(0, 0), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
        expected = None
        for order in permutations(range(5)):
            graph = g.build(
                *(g.node(str(i)) for i in range(5)),
                *(link(str(order[a]), str(order[b])) for a, b in pairs),
            ).canonize()[0]
            topology = [
                (edge.source.node.index, edge.sink.node.index) for edge in graph.edges()
            ]
            if expected is None:
                expected = topology
            self.assertEqual(topology, expected)

    def test_generation_returns_common_graphs_and_integer_group_sizes(self):
        signature = g.EdgeSignature(S("phi"))
        theory = g.Theory([[signature] * 3])
        # The staged planner diagnoses this formerly empty request explicitly.
        with self.assertRaisesRegex(ValueError, "infeasible"):
            theory.query(g.Legs([(1, signature), (2, signature)]), loops=0)
        # Four external legs in phi^3 have exactly the s, t, and u trees.
        retained = []

        def select(view):
            self.assertEqual(view.n_vertices, 2)
            retained.append(view)
            return True

        plan = theory.query(
            g.Legs([(i, signature) for i in range(1, 5)]), loops=0, select=select
        )
        generated = list(plan.diagrams())
        parallel = list(plan.diagrams(g.Run(parallel=True)))
        self.assertIsInstance(generated, list)
        for diagram in generated:
            self.assertIs(type(diagram.graph()), g.Graph)
            self.assertIsInstance(diagram.symmetry_factor(), int)
            self.assertGreaterEqual(diagram.symmetry_factor(), 1)
        self.assertEqual(len(generated), 3)
        self.assertEqual([d.symmetry_factor() for d in generated], [1, 1, 1])
        self.assertEqual(
            [(d.canonical_form(), d.symmetry_factor()) for d in generated],
            [(d.canonical_form(), d.symmetry_factor()) for d in parallel],
        )
        self.assertEqual(plan.count().diagrams, 3)
        self.assertTrue(retained)
        for view in retained:
            with self.assertRaises(ReferenceError):
                _ = view.n_vertices

    def test_parallel_edges_and_self_loops_have_expected_symmetries(self):
        parallel = g.build(
            g.node("a", data=1), g.node("b", data=2), link("a", "b"), link("a", "b")
        )
        self.assertEqual(parallel.canonize()[2], 2)
        loop = g.build(g.node("a"), link("a", "a"))
        self.assertEqual(loop.canonize()[2], 2)
        directed = g.build(
            g.node("a"), link("a", "a", orientation=g.Orientation.Default)
        )
        self.assertEqual(directed.canonize()[2], 1)

    def test_dangling_half_edges_and_isolated_nodes(self):
        a = g.build(g.node("a"), g.node("isolated"), g.edge(g.source("a"), data=1))
        b = g.build(g.node("isolated"), g.node("b"), g.edge(g.source("b"), data=1))
        self.assertTrue(a.is_isomorphic(b))
        canonical, mapping, size, orbit = a.canonize()
        self.assertEqual(canonical.n_nodes, 2)
        self.assertEqual(canonical.n_half_edges, 1)
        self.assertEqual(sorted(mapping), [0, 1])
        self.assertEqual(len(orbit), 2)
        self.assertTrue(all(0 <= v < 2 for v in orbit))
        self.assertEqual(size, 1)

    def test_custom_keys_preserve_payload_identity_and_drawing(self):
        payload = {"label": 4}
        graph = g.build(
            g.node("a", data=payload, label="custom"),
            g.node("b", data={"label": 3}),
            link("a", "b"),
        )
        with self.assertRaises(TypeError):
            graph.canonize()
        result, mapping, _, _ = graph.canonize(node_key=lambda data: data["label"])
        self.assertIs(result.node(mapping[0]).data, payload)
        self.assertEqual(result.node(mapping[0]).drawing.label, "custom")
        self.assertTrue(
            graph.is_isomorphic(result, node_key=lambda data: data["label"])
        )

    def test_canonicalization_accepts_hashable_callback_keys(self):
        for key in (b"key", (b"key", 7), frozenset({b"key", 7})):
            with self.subTest(key=key):
                payload = object()
                graph = g.build(
                    g.node("a", data=payload),
                    g.node("b", data=object()),
                    link("a", "b", data=object()),
                )
                calls = Counter()

                def callback(role, *, calls=calls, key=key):
                    def extract(data):
                        calls[role] += 1
                        return key

                    return extract

                keys = {
                    role: callback(role)
                    for role in ("node_key", "edge_key", "half_edge_key")
                }
                canonical, mapping, symmetry, _ = graph.canonize(**keys)
                self.assertEqual(symmetry, 2)
                self.assertIs(canonical.node(mapping[0]).data, payload)
                self.assertTrue(graph.is_isomorphic(canonical, **keys))
                graph.canonize_edges(
                    edge_key=keys["edge_key"], half_edge_key=keys["half_edge_key"]
                )
                self.assertEqual((graph.n_nodes, graph.n_edges), (2, 1))
                self.assertTrue(all(calls[role] > 0 for role in keys))

    def test_drawing_metadata_does_not_color_the_graph(self):
        a = g.build(g.node("a", label="first"), g.node("b"), link("a", "b"))
        b = g.build(g.node("x", label="different"), g.node("y"), link("x", "y"))
        self.assertTrue(a.is_isomorphic(b))
        self.assertEqual(a.canonize()[2], 2)

    def test_half_edge_keys_and_direction(self):
        a = g.build(
            g.node("a", data=1),
            g.node("b", data=2),
            link("a", "b", orientation=g.Orientation.Default),
        )
        b = g.build(
            g.node("a", data=1),
            g.node("b", data=2),
            link("b", "a", orientation=g.Orientation.Reversed),
        )
        self.assertTrue(a.is_isomorphic(b))
        a.half_edges()[0].data = {"port": 7}
        with self.assertRaises(TypeError):
            a.canonize()
        canonical, _, _, _ = a.canonize(half_edge_key=lambda d: d["port"] if d else 0)
        self.assertTrue(
            a.is_isomorphic(canonical, half_edge_key=lambda d: d["port"] if d else 0)
        )

    def test_copy_and_canonicalization_do_not_stale_original_views(self):
        original = g.build(g.node("a"), g.node("b"), link("a", "b"))
        view = original.node(0)
        cloned = copy.copy(original)
        original.canonize()
        self.assertIsNone(view.data)
        cloned.add_node(g.node("new"))
        self.assertEqual(original.n_nodes, 2)

    def test_callback_errors_propagate_and_generation_recovers(self):
        signature = g.EdgeSignature(0)

        retained = []

        def reject(view):
            retained.append(view)
            raise RuntimeError("callback sentinel")

        theory = g.Theory([[signature] * 3])
        legs = g.Legs([(i, signature) for i in range(4)])
        failed = theory.query(legs, loops=0, select=reject).diagrams()
        with self.assertRaisesRegex(RuntimeError, "callback sentinel"):
            next(failed)
        self.assertTrue(failed.aborted)
        self.assertIsNone(next(failed, None))
        for view in retained:
            with self.assertRaises(ReferenceError):
                _ = view.n_vertices
        self.assertEqual(theory.query(legs, loops=0).count().diagrams, 3)

    def test_edge_canonicalization_ignores_fixed_vertex_payloads(self):
        payload = object()
        graph = g.build(
            g.node("a", data=payload),
            g.node("b", data=object()),
            link("a", "b", data=2),
            link("a", "b", data=1),
        )
        graph.canonize_edges()
        self.assertIs(graph.node("a").data, payload)
        self.assertEqual(sorted(edge.data for edge in graph.edges()), [1, 2])

    def test_mermaid_escapes_labels(self):
        graph = g.build(g.node("a", data='<bad "label">'))
        self.assertIn("&lt;bad &quot;label&quot;&gt;", graph.to_mermaid())

    def test_classes_equality_and_hashing(self):
        self.assertEqual(g.Classes.auto(), g.Classes.auto())
        self.assertEqual(g.Classes.none(), g.Classes.none())
        self.assertNotEqual(g.Classes.auto(), g.Classes.none())
        self.assertEqual(hash(g.Classes.auto()), hash(g.Classes.auto()))
        self.assertEqual(hash(g.Classes.none()), hash(g.Classes.none()))
        self.assertEqual(len({g.Classes.auto(), g.Classes.auto(), g.Classes.none()}), 2)

    def test_canonical_form_isomorphism_to_and_automorphism_generators(self):
        square_a = g.build(
            g.node("a", data="x"),
            g.node("b", data="y"),
            g.node("c", data="x"),
            g.node("d", data="y"),
            link("a", "b", data=S("g")),
            link("b", "c", data=S("g")),
            link("c", "d", data=S("g")),
            link("d", "a", data=S("g")),
        )
        # Same graph with permuted vertex and edge insertion order.
        square_b = g.build(
            g.node("n0", data="y"),
            g.node("n1", data="x"),
            g.node("n2", data="y"),
            g.node("n3", data="x"),
            link("n1", "n2", data=S("g")),
            link("n3", "n0", data=S("g")),
            link("n0", "n1", data=S("g")),
            link("n2", "n3", data=S("g")),
        )
        other = g.build(
            g.node("a", data="x"),
            g.node("b", data="x"),
            g.node("c", data="y"),
            g.node("d", data="y"),
            link("a", "b", data=S("g")),
            link("b", "c", data=S("g")),
            link("c", "d", data=S("g")),
            link("d", "a", data=S("g")),
        )

        # Hashable canonical_form matches isomorphic graphs and separates non-isomorphic ones.
        form_a = square_a.canonical_form()
        form_b = square_b.canonical_form()
        form_other = other.canonical_form()
        self.assertEqual(form_a, form_b)
        self.assertEqual(hash(form_a), hash(form_b))
        self.assertNotEqual(form_a, form_other)
        self.assertEqual(len({form_a, form_b, form_other}), 2)

        # isomorphism_to returns a valid witness or None.
        iso = square_a.isomorphism_to(square_b)
        self.assertIsNotNone(iso)
        self.assertEqual(iso, square_a.isomorphism_to(square_b))
        self.assertEqual(hash(iso), hash(square_a.isomorphism_to(square_b)))
        self.assertIn("Isomorphism(", repr(iso))
        self.assertEqual(sorted(iso.nodes), list(range(square_a.n_nodes)))
        self.assertEqual(sorted(iso.edges), list(range(square_a.n_edges)))
        self.assertEqual(sorted(iso.half_edges), list(range(square_a.n_half_edges)))
        for old_v, new_v in enumerate(iso.nodes):
            self.assertEqual(square_a.node(old_v).data, square_b.node(new_v).data)
        for old_h, new_h in enumerate(iso.half_edges):
            self.assertEqual(
                iso.nodes[square_a.half_edge(old_h).node.index],
                square_b.half_edge(new_h).node.index,
            )
            self.assertEqual(
                iso.edges[square_a.half_edge(old_h).edge.index],
                square_b.half_edge(new_h).edge.index,
            )
        self.assertIsNone(square_a.isomorphism_to(other))

        # automorphism_generators generate the full automorphism group of size canonize()[2].
        _, _, expected_order, _ = square_a.canonize()
        gens = square_a.automorphism_generators()
        self.assertEqual(expected_order, 4)
        self.assertTrue(len(gens) >= 1)
        self.assertIn("Automorphism(", repr(gens[0]))
        self.assertEqual(gens[0], gens[0])
        self.assertEqual(hash(gens[0]), hash(gens[0]))

        # Close the generated half-edge permutation group and verify its exact order.
        identity = tuple(range(square_a.n_half_edges))
        group = {identity}
        frontier = [identity]
        gen_perms = [tuple(gen.half_edges) for gen in gens]
        while frontier:
            cur = frontier.pop()
            for gp in gen_perms:
                nxt = tuple(gp[x] for x in cur)
                if nxt not in group:
                    group.add(nxt)
                    frontier.append(nxt)
        self.assertEqual(len(group), expected_order)


if __name__ == "__main__":
    unittest.main()
