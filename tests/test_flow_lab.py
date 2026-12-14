"""Tests for flow-lab.

Reference values are textbook / hand-computed, noted inline:

* CLRS (Introduction to Algorithms, Fig. 26.1) network: max flow 23.
* Hungarian [[1,2,3],[2,4,6],[3,6,9]]: enumerating the 6 permutations
  of columns gives totals 14, 13, 13, 11, 11, 10, so the optimum is 10
  with rows -> cols (2, 1, 0), i.e. costs 3 + 4 + 3.
* Min-cost flow: a cheap route (per-unit cost 2, capacity 5) and an
  expensive route (per-unit cost 10, capacity 5); demand 7 forces
  5 units cheap + 2 units expensive = 5*2 + 2*10 = 30.
"""

import itertools
import json
import subprocess
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from flow_lab import (
    bipartite_matching,
    generate_bipartite,
    generate_network,
    hungarian,
    max_flow,
    min_cost_flow,
    min_cut,
    minimum_vertex_cover,
    parse_edges,
)
from flow_lab.cli import main as cli_main

CLRS_TEXT = """\
# CLRS Fig. 26.1 network
s v1 16
s v2 13
v1 v3 12
v2 v1 4
v2 v4 14
v3 v2 9
v3 t 20
v4 v3 7
v4 t 4
"""


def check_flow_conservation(test, edges, flows, source, sink, value):
    balance = {}
    caps = {}
    for u, v, cap, *_ in edges:
        if u != v:
            caps[(u, v)] = caps.get((u, v), 0) + cap
    for (u, v), flow in flows.items():
        test.assertGreaterEqual(flow, 0)
        test.assertLessEqual(flow, caps[(u, v)])
        balance[u] = balance.get(u, 0) - flow
        balance[v] = balance.get(v, 0) + flow
    for node, bal in balance.items():
        if node == source:
            test.assertEqual(bal, -value)
        elif node == sink:
            test.assertEqual(bal, value)
        else:
            test.assertEqual(bal, 0, "conservation violated at %s" % node)


class TestParseEdges(unittest.TestCase):
    def test_basic(self):
        self.assertEqual(
            parse_edges("s a 5\na t 3\n"),
            [("s", "a", 5, 0), ("a", "t", 3, 0)],
        )

    def test_cost_column(self):
        self.assertEqual(parse_edges("s a 5 2\n"), [("s", "a", 5, 2)])

    def test_comments_and_blank_lines(self):
        text = "# header\n\ns a 5  # inline\n   \na t 3\n"
        self.assertEqual(len(parse_edges(text)), 2)

    def test_float_capacity(self):
        self.assertEqual(parse_edges("s t 2.5\n"), [("s", "t", 2.5, 0)])

    def test_wrong_column_count_reports_line(self):
        with self.assertRaises(ValueError) as ctx:
            parse_edges("s a 5\nbroken line\n")
        self.assertIn("line 2", str(ctx.exception))

    def test_non_numeric_capacity(self):
        with self.assertRaises(ValueError) as ctx:
            parse_edges("s a lots\n")
        self.assertIn("line 1", str(ctx.exception))

    def test_negative_capacity_rejected(self):
        with self.assertRaises(ValueError):
            parse_edges("s a -1\n")

    def test_empty_text(self):
        self.assertEqual(parse_edges("\n# nothing\n"), [])


class TestMaxFlow(unittest.TestCase):
    def test_clrs_dinic(self):
        value, flows = max_flow(parse_edges(CLRS_TEXT), "s", "t")
        self.assertEqual(value, 23)

    def test_clrs_edmonds_karp(self):
        value, _ = max_flow(
            parse_edges(CLRS_TEXT), "s", "t", algorithm="edmonds-karp"
        )
        self.assertEqual(value, 23)

    def test_clrs_conservation(self):
        edges = parse_edges(CLRS_TEXT)
        value, flows = max_flow(edges, "s", "t")
        check_flow_conservation(self, edges, flows, "s", "t", value)

    def test_simple_chain(self):
        value, flows = max_flow([("s", "a", 5), ("a", "t", 3)], "s", "t")
        self.assertEqual(value, 3)
        self.assertEqual(flows[("s", "a")], 3)
        self.assertEqual(flows[("a", "t")], 3)

    def test_direct_edge(self):
        value, _ = max_flow([("s", "t", 7)], "s", "t")
        self.assertEqual(value, 7)

    def test_unreachable_sink(self):
        value, flows = max_flow([("s", "a", 5), ("b", "t", 5)], "s", "t")
        self.assertEqual(value, 0)
        self.assertTrue(all(f == 0 for f in flows.values()))

    def test_parallel_edges_summed(self):
        value, flows = max_flow(
            [("s", "t", 3), ("s", "t", 4)], "s", "t"
        )
        self.assertEqual(value, 7)
        self.assertEqual(flows[("s", "t")], 7)

    def test_self_loop_ignored(self):
        value, flows = max_flow(
            [("s", "s", 100), ("s", "t", 2), ("t", "t", 5)], "s", "t"
        )
        self.assertEqual(value, 2)
        self.assertNotIn(("s", "s"), flows)

    def test_source_equals_sink(self):
        with self.assertRaises(ValueError):
            max_flow([("s", "t", 1)], "s", "s")

    def test_unknown_algorithm(self):
        with self.assertRaises(ValueError):
            max_flow([("s", "t", 1)], "s", "t", algorithm="push-relabel")

    def test_negative_capacity_rejected(self):
        with self.assertRaises(ValueError):
            max_flow([("s", "t", -1)], "s", "t")

    def test_float_capacities(self):
        value, _ = max_flow(
            [("s", "a", 2.5), ("a", "t", 1.5)], "s", "t"
        )
        self.assertEqual(value, 1.5)

    def test_antiparallel_edges(self):
        # u->v and v->u both present; optimum by hand: s->u 10, u->t 10.
        edges = [("s", "u", 10), ("u", "v", 5), ("v", "u", 5),
                 ("v", "t", 5), ("u", "t", 10)]
        for algo in ("dinic", "edmonds-karp"):
            value, flows = max_flow(edges, "s", "t", algorithm=algo)
            self.assertEqual(value, 10)
            check_flow_conservation(self, edges, flows, "s", "t", value)

    def test_algorithms_agree_on_random_networks(self):
        for seed in range(20):
            edges = generate_network(12, 0.35, 20, seed=seed)
            dinic, flows = max_flow(edges, "s", "t", algorithm="dinic")
            ek, _ = max_flow(edges, "s", "t", algorithm="edmonds-karp")
            self.assertEqual(dinic, ek, "seed %d" % seed)
            check_flow_conservation(self, edges, flows, "s", "t", dinic)


class TestMinCut(unittest.TestCase):
    def test_clrs_cut(self):
        value, reachable, cut_edges = min_cut(parse_edges(CLRS_TEXT), "s", "t")
        self.assertEqual(value, 23)
        self.assertIn("s", reachable)
        self.assertNotIn("t", reachable)
        self.assertEqual(sum(c for _, _, c in cut_edges), 23)

    def test_chain_cut(self):
        value, reachable, cut_edges = min_cut(
            [("s", "a", 5), ("a", "t", 3)], "s", "t"
        )
        self.assertEqual(value, 3)
        self.assertEqual(reachable, {"s", "a"})
        self.assertEqual(cut_edges, [("a", "t", 3)])

    def test_cut_equals_flow_random(self):
        for seed in range(10):
            edges = generate_network(10, 0.4, 15, seed=100 + seed)
            flow_value, _ = max_flow(edges, "s", "t")
            cut_value, reachable, cut_edges = min_cut(edges, "s", "t")
            self.assertEqual(cut_value, flow_value)
            for u, v, _c in cut_edges:
                self.assertIn(u, reachable)
                self.assertNotIn(v, reachable)

    def test_unreachable_sink_cut_zero(self):
        value, reachable, cut_edges = min_cut([("s", "a", 5)], "s", "t")
        self.assertEqual(value, 0)
        self.assertEqual(cut_edges, [])


class TestMatching(unittest.TestCase):
    # Hand example: L1-{R1,R2}, L2-{R1}, L3-{R2,R3} -> matching of 3
    # (e.g. L2-R1, L1-R2, L3-R3); König cover also has size 3.
    ADJ = {"L1": ["R1", "R2"], "L2": ["R1"], "L3": ["R2", "R3"]}

    def test_hand_example_size(self):
        matching = bipartite_matching(self.ADJ)
        self.assertEqual(len(matching), 3)
        self.assertEqual(set(matching.values()), {"R1", "R2", "R3"})
        for left, right in matching.items():
            self.assertIn(right, self.ADJ[left])

    def test_pairs_input(self):
        pairs = [("a", "x"), ("a", "y"), ("b", "x")]
        matching = bipartite_matching(pairs)
        self.assertEqual(len(matching), 2)

    def test_no_edges(self):
        self.assertEqual(bipartite_matching({"L1": []}), {})
        self.assertEqual(bipartite_matching({}), {})

    def test_augmenting_path_needed(self):
        # Greedy L1->R1 would block L2; maximum matching has size 2.
        matching = bipartite_matching({"L1": ["R1", "R2"], "L2": ["R1"]})
        self.assertEqual(len(matching), 2)
        self.assertEqual(matching["L2"], "R1")

    def test_konig_cover_size_equals_matching(self):
        cover_left, cover_right = minimum_vertex_cover(self.ADJ)
        self.assertEqual(len(cover_left) + len(cover_right), 3)

    def test_cover_actually_covers_all_edges(self):
        for seed in range(10):
            adj = generate_bipartite(6, 6, 0.4, seed=seed)
            matching = bipartite_matching(adj)
            cover_left, cover_right = minimum_vertex_cover(adj, matching)
            self.assertEqual(
                len(cover_left) + len(cover_right), len(matching)
            )
            for left, rights in adj.items():
                for right in rights:
                    self.assertTrue(
                        left in cover_left or right in cover_right,
                        "edge %s-%s uncovered" % (left, right),
                    )

    def test_matching_is_valid_random(self):
        for seed in range(10):
            adj = generate_bipartite(8, 7, 0.35, seed=seed)
            matching = bipartite_matching(adj)
            self.assertEqual(len(set(matching.values())), len(matching))
            for left, right in matching.items():
                self.assertIn(right, adj[left])


class TestHungarian(unittest.TestCase):
    def test_reference_matrix(self):
        # Permutation totals: 14, 13, 13, 11, 11, 10 -> optimum 10.
        total, pairs = hungarian([[1, 2, 3], [2, 4, 6], [3, 6, 9]])
        self.assertEqual(total, 10)
        self.assertEqual(pairs, [(0, 2), (1, 1), (2, 0)])

    def test_single_cell(self):
        self.assertEqual(hungarian([[42]]), (42, [(0, 0)]))

    def test_identity_preferred(self):
        total, pairs = hungarian([[1, 100], [100, 1]])
        self.assertEqual(total, 2)
        self.assertEqual(pairs, [(0, 0), (1, 1)])

    def test_more_cols_than_rows(self):
        # Options: (0,1)+(1,0)=3, (0,2)+(1,1)=3, (0,0)+(1,1)=4, ... -> 3
        total, pairs = hungarian([[4, 1, 3], [2, 0, 5]])
        self.assertEqual(total, 3)
        self.assertEqual(len(pairs), 2)
        self.assertEqual(len({c for _, c in pairs}), 2)

    def test_more_rows_than_cols(self):
        # Best two assignments: (0,0)+(1,1) = 1+1 = 2, row 2 unassigned.
        total, pairs = hungarian([[1, 100], [100, 1], [50, 50]])
        self.assertEqual(total, 2)
        self.assertEqual(pairs, [(0, 0), (1, 1)])

    def test_maximize(self):
        total, pairs = hungarian([[10, 1], [1, 10]], maximize=True)
        self.assertEqual(total, 20)
        self.assertEqual(pairs, [(0, 0), (1, 1)])

    def test_maximize_rectangular(self):
        total, pairs = hungarian([[5, 9, 1], [9, 5, 1]], maximize=True)
        self.assertEqual(total, 18)
        self.assertEqual(len(pairs), 2)

    def test_negative_costs(self):
        # Permutations: -5+1=-4 vs 2+(-1)=1 -> optimum -4.
        total, pairs = hungarian([[-5, 2], [-1, 1]])
        self.assertEqual(total, -4)
        self.assertEqual(pairs, [(0, 0), (1, 1)])

    def test_empty_rejected(self):
        with self.assertRaises(ValueError):
            hungarian([])
        with self.assertRaises(ValueError):
            hungarian([[]])

    def test_ragged_rejected(self):
        with self.assertRaises(ValueError):
            hungarian([[1, 2], [3]])

    def test_against_brute_force(self):
        import random
        rng = random.Random(7)
        for n in (2, 3, 4, 5):
            for _ in range(10):
                matrix = [[rng.randint(0, 20) for _ in range(n)]
                          for _ in range(n)]
                total, pairs = hungarian(matrix)
                brute = min(
                    sum(matrix[i][perm[i]] for i in range(n))
                    for perm in itertools.permutations(range(n))
                )
                self.assertEqual(total, brute)
                self.assertEqual(
                    sum(matrix[r][c] for r, c in pairs), total
                )


class TestMinCostFlow(unittest.TestCase):
    # Cheap route s-a-t: capacity 5, per-unit cost 1+1=2.
    # Expensive route s-b-t: capacity 5, per-unit cost 5+5=10.
    EDGES = [
        ("s", "a", 5, 1), ("a", "t", 5, 1),
        ("s", "b", 5, 5), ("b", "t", 5, 5),
    ]

    def test_demand_forces_expensive_route(self):
        sent, cost, flows = min_cost_flow(self.EDGES, "s", "t", demand=7)
        self.assertEqual(sent, 7)
        self.assertEqual(cost, 5 * 2 + 2 * 10)  # 30
        self.assertEqual(flows[("s", "a")], 5)
        self.assertEqual(flows[("s", "b")], 2)

    def test_small_demand_uses_cheap_route_only(self):
        sent, cost, flows = min_cost_flow(self.EDGES, "s", "t", demand=3)
        self.assertEqual((sent, cost), (3, 6))
        self.assertEqual(flows[("s", "b")], 0)

    def test_no_demand_sends_max_flow(self):
        sent, cost, _ = min_cost_flow(self.EDGES, "s", "t")
        self.assertEqual(sent, 10)
        self.assertEqual(cost, 5 * 2 + 5 * 10)  # 60

    def test_unreachable_demand_sends_what_it_can(self):
        sent, cost, _ = min_cost_flow(self.EDGES, "s", "t", demand=99)
        self.assertEqual(sent, 10)
        self.assertEqual(cost, 60)

    def test_parallel_edges_different_costs(self):
        edges = [("s", "t", 4, 1), ("s", "t", 4, 3)]
        sent, cost, flows = min_cost_flow(edges, "s", "t", demand=6)
        self.assertEqual(sent, 6)
        self.assertEqual(cost, 4 * 1 + 2 * 3)  # 10
        self.assertEqual(flows[("s", "t")], 6)

    def test_negative_cost_edge(self):
        edges = [("s", "a", 5, -2), ("a", "t", 5, 3), ("s", "t", 5, 4)]
        sent, cost, _ = min_cost_flow(edges, "s", "t", demand=5)
        self.assertEqual(sent, 5)
        self.assertEqual(cost, 5 * 1)  # via a: -2 + 3 = 1 per unit

    def test_zero_demand(self):
        sent, cost, _ = min_cost_flow(self.EDGES, "s", "t", demand=0)
        self.assertEqual((sent, cost), (0, 0))

    def test_negative_demand_rejected(self):
        with self.assertRaises(ValueError):
            min_cost_flow(self.EDGES, "s", "t", demand=-1)

    def test_conservation(self):
        edges = parse_edges(
            "s a 4 1\ns b 6 2\na b 2 1\na t 5 2\nb t 7 1\n"
        )
        sent, cost, flows = min_cost_flow(edges, "s", "t", demand=8)
        self.assertEqual(sent, 8)
        check_flow_conservation(self, edges, flows, "s", "t", sent)


class TestGenerators(unittest.TestCase):
    def test_network_seed_reproducible(self):
        self.assertEqual(
            generate_network(10, 0.3, 20, seed=42),
            generate_network(10, 0.3, 20, seed=42),
        )

    def test_network_shape(self):
        edges = generate_network(8, 0.5, 10, seed=1)
        for u, v, cap in edges:
            self.assertTrue(1 <= cap <= 10)
            self.assertNotEqual(u, v)

    def test_network_full_probability_is_dag(self):
        edges = generate_network(5, 1.0, 9, seed=3)
        self.assertEqual(len(edges), 10)  # C(5, 2) forward pairs
        value, _ = max_flow(edges, "s", "t")
        self.assertGreater(value, 0)

    def test_network_invalid_args(self):
        with self.assertRaises(ValueError):
            generate_network(1)
        with self.assertRaises(ValueError):
            generate_network(5, edge_prob=1.5)

    def test_bipartite_seed_reproducible(self):
        self.assertEqual(
            generate_bipartite(4, 4, 0.5, seed=9),
            generate_bipartite(4, 4, 0.5, seed=9),
        )

    def test_bipartite_keys(self):
        adj = generate_bipartite(3, 2, 0.0, seed=0)
        self.assertEqual(adj, {"L1": [], "L2": [], "L3": []})


class TestCLI(unittest.TestCase):
    def run_cli(self, argv, stdin_text=None):
        proc = subprocess.run(
            [sys.executable, "-m", "flow_lab"] + argv,
            input=stdin_text,
            capture_output=True,
            text=True,
            cwd=str(Path(__file__).resolve().parent.parent),
        )
        return proc

    def test_maxflow_stdin(self):
        proc = self.run_cli(["maxflow", "-"], CLRS_TEXT)
        self.assertEqual(proc.returncode, 0)
        self.assertIn("max flow s -> t: 23", proc.stdout)

    def test_maxflow_both_json(self):
        proc = self.run_cli(
            ["maxflow", "-", "--algorithm", "both", "--json"], CLRS_TEXT
        )
        self.assertEqual(proc.returncode, 0)
        payload = json.loads(proc.stdout)
        self.assertEqual(payload["max_flow"], 23)
        self.assertEqual(payload["dinic"], 23)
        self.assertEqual(payload["edmonds_karp"], 23)

    def test_mincut_stdin(self):
        proc = self.run_cli(["mincut", "-"], CLRS_TEXT)
        self.assertEqual(proc.returncode, 0)
        self.assertIn("min cut s -> t: 23", proc.stdout)

    def test_matching_stdin(self):
        proc = self.run_cli(
            ["matching", "-"], "L1 R1\nL1 R2\nL2 R1\nL3 R2\nL3 R3\n"
        )
        self.assertEqual(proc.returncode, 0)
        self.assertIn("maximum matching: 3", proc.stdout)
        self.assertIn("minimum vertex cover (3)", proc.stdout)

    def test_assignment_stdin(self):
        proc = self.run_cli(["assignment", "-"], "1,2,3\n2,4,6\n3,6,9\n")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("minimum total: 10", proc.stdout)

    def test_assignment_maximize_json(self):
        proc = self.run_cli(
            ["assignment", "-", "--maximize", "--json"], "10,1\n1,10\n"
        )
        self.assertEqual(json.loads(proc.stdout)["total"], 20)

    def test_mincost_stdin(self):
        proc = self.run_cli(
            ["mincost", "-", "--demand", "7"],
            "s a 5 1\na t 5 1\ns b 5 5\nb t 5 5\n",
        )
        self.assertEqual(proc.returncode, 0)
        self.assertIn("flow sent s -> t: 7", proc.stdout)
        self.assertIn("total cost: 30", proc.stdout)

    def test_generate_then_maxflow(self):
        proc = self.run_cli(
            ["generate", "--nodes", "10", "--prob", "0.4", "--seed", "42"]
        )
        self.assertEqual(proc.returncode, 0)
        edges = parse_edges(proc.stdout)
        value, _ = max_flow(edges, "s", "t")
        proc2 = self.run_cli(["maxflow", "-"], proc.stdout)
        self.assertIn("max flow s -> t: %s" % value, proc2.stdout)

    def test_input_error_exit_2(self):
        proc = self.run_cli(["maxflow", "-"], "this is wrong\n")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("error:", proc.stderr)

    def test_missing_file_exit_2(self):
        proc = self.run_cli(["maxflow", "no-such-file.txt"])
        self.assertEqual(proc.returncode, 2)

    def test_main_returns_zero(self):
        # Direct call (not subprocess) for the generate path.
        self.assertEqual(
            cli_main(["generate", "--nodes", "4", "--seed", "1"]), 0
        )


if __name__ == "__main__":
    unittest.main()
