# flow-lab

![Python](https://img.shields.io/badge/python-%3E%3D3.9-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)
![Dependencies](https://img.shields.io/badge/dependencies-none-brightgreen)

**flow-lab** is a small, dependency-free Python toolkit and command-line
tool for classic network-flow and assignment problems: maximum flow
(Dinic and Edmonds–Karp), minimum s–t cut, maximum bipartite matching
(Hopcroft–Karp) with a minimum vertex cover (König's theorem), the
Hungarian assignment algorithm, and minimum-cost flow.

It is meant for teaching, prototyping, and quick sanity checks — the
input formats are plain text you can write by hand, every subcommand can
emit JSON, and the same algorithms are importable as a library.

## Features

- **Max flow, two ways** — Dinic's algorithm and Edmonds–Karp, with a
  `--algorithm both` mode that runs both and checks they agree.
- **Min cut** — recovered from the residual graph after a max flow
  (max-flow min-cut theorem), including the source-side vertex set and
  the cut edges.
- **Bipartite matching** — Hopcroft–Karp maximum matching, plus a
  minimum vertex cover of the same size via König's theorem.
- **Hungarian assignment** — minimum-cost or maximum-profit assignment
  for square *and* rectangular cost matrices.
- **Min-cost flow** — successive shortest augmenting paths
  (Bellman–Ford each round, so negative residual costs are handled);
  parallel edges with different costs are kept separate.
- **Random network generator** — seeded, reproducible synthetic
  networks for experiments and benchmarks.
- Pure Python standard library, zero third-party dependencies,
  Python ≥ 3.9.

## Installation

```bash
git clone https://github.com/zhengas2o3/flow-lab.git
cd flow-lab
pip install .
```

Or run it without installing, from the repository root:

```bash
python3 -m flow_lab --help
```

## Quickstart

### Max flow and min cut

The classic network from CLRS (*Introduction to Algorithms*, Fig. 26.1),
saved as `clrs.txt`:

```text
s v1 16
s v2 13
v1 v3 12
v2 v1 4
v2 v4 14
v3 v2 9
v3 t 20
v4 v3 7
v4 t 4
```

```console
$ flow-lab maxflow clrs.txt --algorithm both
max flow s -> t: 23
  dinic: 23
  edmonds-karp: 23
  s -> v1: 12
  s -> v2: 11
  v1 -> v3: 12
  v2 -> v4: 11
  v3 -> t: 19
  v4 -> t: 4
  v4 -> v3: 7

$ flow-lab mincut clrs.txt
min cut s -> t: 23
  source side: s, v1, v2, v4
  cut edge v1 -> v3 (capacity 12)
  cut edge v4 -> t (capacity 4)
  cut edge v4 -> v3 (capacity 7)
```

### Bipartite matching

`pairs.txt` lists acceptable assignments, one `left right` pair per line:

```text
alice compiler
bob compiler
bob database
carol database
carol testing
```

```console
$ flow-lab matching pairs.txt
maximum matching: 3
  alice -- compiler
  bob -- database
  carol -- testing
minimum vertex cover (3): alice, bob, carol
```

### Assignment

`cost.csv` is a cost matrix with no header:

```text
1,2,3
2,4,6
3,6,9
```

```console
$ flow-lab assignment cost.csv
minimum total: 10
  row 0 -> col 2 (cost 3)
  row 1 -> col 1 (cost 4)
  row 2 -> col 0 (cost 3)
```

Add `--maximize` to maximise the total instead (e.g. for profits).

### Min-cost flow

Edges gain a fourth column: the per-unit cost. Here a cheap route
(s→a→t, cost 2/unit, capacity 5) and an expensive route (s→b→t,
cost 10/unit, capacity 5); demanding 7 units forces 2 units onto the
expensive route, for a total of 5·2 + 2·10 = 30:

```console
$ flow-lab mincost routes.txt --demand 7
flow sent s -> t: 7
total cost: 30
  a -> t: 5
  b -> t: 2
  s -> a: 5
  s -> b: 2
```

### Generate a random network

```console
$ flow-lab generate --nodes 8 --prob 0.4 --seed 42
s v2 9
s v3 5
s t 14
v1 v2 3
v1 v3 17
v2 v5 1
v2 t 14
v3 v4 5
v3 v5 11
v3 v6 13
v3 t 12
v6 t 18

$ flow-lab generate --nodes 8 --prob 0.4 --seed 42 -o generated.txt
$ flow-lab maxflow generated.txt
max flow s -> t: 28
  s -> t: 14
  s -> v2: 9
  s -> v3: 5
  v2 -> t: 9
  v3 -> t: 5
```

## Input formats

- **Edge list** (`maxflow`, `mincut`, `mincost`): one edge per line,
  `u v capacity` plus an optional fourth column `cost` (per-unit cost,
  used by `mincost`). Node names are strings without whitespace.
  `#` starts a comment; blank lines are ignored. Capacities must be
  non-negative numbers (integers or floats). Parallel edges are summed
  for max-flow/min-cut; for min-cost flow they are kept separate
  internally (they may have different costs) and aggregated in the
  reported flows. Self-loops are ignored.
- **Matching pairs** (`matching`): one `left right` pair per line.
- **Cost matrix** (`assignment`): CSV numbers, no header, rectangular.
  Rows or columns beyond the smaller dimension are left unassigned.
- Use `-` as the file name to read from stdin.

Exit status is `0` on success and `2` on input errors, with the error
message (including the offending line number) on stderr.

## Subcommand reference

| Command | Description |
| --- | --- |
| `flow-lab maxflow FILE [--source s] [--sink t] [--algorithm dinic\|edmonds-karp\|both] [--json]` | Maximum s–t flow and per-edge flows (only flow > 0 shown). |
| `flow-lab mincut FILE [--source s] [--sink t] [--json]` | Minimum s–t cut, source-side set, and cut edges. |
| `flow-lab matching FILE [--json]` | Maximum bipartite matching and minimum vertex cover. |
| `flow-lab assignment FILE [--maximize] [--json]` | Hungarian assignment on a CSV cost matrix. |
| `flow-lab mincost FILE [--source s] [--sink t] [--demand N] [--json]` | Minimum-cost flow; without `--demand`, sends as much as possible. If the demand cannot be met, sends what it can and says so. |
| `flow-lab generate [--nodes N] [--prob P] [--max-capacity C] [--seed S] [-o FILE]` | Seeded random DAG network with source `s` and sink `t`. |

## Library use

```python
from flow_lab import max_flow, min_cut, hungarian, parse_edges

edges = parse_edges("s a 5\na t 3\n")
value, flows = max_flow(edges, "s", "t")          # (3, {...})
cut_value, reachable, cut_edges = min_cut(edges, "s", "t")
total, pairs = hungarian([[1, 2, 3], [2, 4, 6], [3, 6, 9]])  # (10, ...)
```

Also available: `bipartite_matching`, `minimum_vertex_cover`,
`min_cost_flow`, `generate_network`, and `generate_bipartite`.
See the docstrings in `flow_lab/core.py` for exact conventions.

## Project structure

```text
flow-lab/
├── flow_lab/
│   ├── __init__.py     # public API re-exports, __version__
│   ├── __main__.py     # python -m flow_lab
│   ├── core.py         # algorithms (Dinic, Edmonds-Karp, Hopcroft-Karp,
│   │                   #   Hungarian, min-cost flow, generators)
│   └── cli.py          # argparse command-line interface
├── tests/
│   └── test_flow_lab.py
├── pyproject.toml
├── LICENSE
└── README.md
```

## Tests

```bash
python3 -m unittest discover -s tests
```

The suite checks textbook reference values (e.g. the CLRS network's
max flow of 23), flow conservation and capacity constraints, agreement
between Dinic and Edmonds–Karp on seeded random networks,
max-flow = min-cut, König's theorem (|min vertex cover| = |max
matching|), the Hungarian algorithm against brute-force enumeration,
and the CLI end to end.

## Roadmap

- Push–relabel max flow as a third algorithm for comparison.
- Circulation / feasible-flow with lower bounds.
- DOT/Graphviz export of networks and flows.
- Benchmark harness comparing the algorithms on generated networks.

## License

MIT — see [LICENSE](LICENSE).
