"""Command-line interface for flow-lab.

Exit status is 0 on success and 2 on input errors (message on stderr).
Use ``-`` as the input file to read from stdin.
"""

from __future__ import annotations

import argparse
import json
import sys

from . import __version__
from .core import (
    bipartite_matching,
    generate_network,
    hungarian,
    max_flow,
    min_cost_flow,
    min_cut,
    minimum_vertex_cover,
    parse_edges,
)


def _read(path):
    if path == "-":
        return sys.stdin.read()
    with open(path, "r", encoding="utf-8") as handle:
        return handle.read()


def _fmt(value):
    if isinstance(value, float) and value == int(value):
        return str(int(value))
    return str(value)


def _parse_number(token, what):
    try:
        value = float(token)
    except ValueError:
        raise ValueError("%s %r is not a number" % (what, token)) from None
    return int(value) if value == int(value) else value


# --------------------------------------------------------------------------
# Subcommands
# --------------------------------------------------------------------------

def _cmd_maxflow(args):
    edges = parse_edges(_read(args.file))
    if args.algorithm == "both":
        results = {
            name: max_flow(edges, args.source, args.sink, algorithm=name)
            for name in ("dinic", "edmonds-karp")
        }
        if results["dinic"][0] != results["edmonds-karp"][0]:
            raise ValueError("internal error: algorithms disagree")
        value, flows = results["dinic"]
    else:
        value, flows = max_flow(
            edges, args.source, args.sink, algorithm=args.algorithm
        )
    used = {k: v for k, v in sorted(flows.items()) if v > 0}
    if args.json:
        payload = {
            "source": args.source,
            "sink": args.sink,
            "algorithm": args.algorithm,
            "max_flow": value,
            "flows": {"%s->%s" % k: v for k, v in used.items()},
        }
        if args.algorithm == "both":
            payload["dinic"] = results["dinic"][0]
            payload["edmonds_karp"] = results["edmonds-karp"][0]
        print(json.dumps(payload, indent=2, sort_keys=True))
    else:
        print("max flow %s -> %s: %s" % (args.source, args.sink, _fmt(value)))
        if args.algorithm == "both":
            print("  dinic: %s" % _fmt(results["dinic"][0]))
            print("  edmonds-karp: %s" % _fmt(results["edmonds-karp"][0]))
        for (u, v), flow in used.items():
            print("  %s -> %s: %s" % (u, v, _fmt(flow)))
    return 0


def _cmd_mincut(args):
    edges = parse_edges(_read(args.file))
    value, reachable, cut_edges = min_cut(edges, args.source, args.sink)
    if args.json:
        print(json.dumps({
            "source": args.source,
            "sink": args.sink,
            "min_cut": value,
            "source_side": sorted(reachable),
            "cut_edges": [
                {"from": u, "to": v, "capacity": cap}
                for u, v, cap in cut_edges
            ],
        }, indent=2, sort_keys=True))
    else:
        print("min cut %s -> %s: %s" % (args.source, args.sink, _fmt(value)))
        print("  source side: %s" % ", ".join(sorted(reachable)))
        for u, v, cap in cut_edges:
            print("  cut edge %s -> %s (capacity %s)" % (u, v, _fmt(cap)))
    return 0


def _parse_pairs(text):
    adjacency = {}
    for lineno, raw in enumerate(text.splitlines(), start=1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) != 2:
            raise ValueError(
                "line %d: expected 'left right', got %r"
                % (lineno, raw.strip())
            )
        adjacency.setdefault(parts[0], [])
        if parts[1] not in adjacency[parts[0]]:
            adjacency[parts[0]].append(parts[1])
    return adjacency


def _cmd_matching(args):
    adjacency = _parse_pairs(_read(args.file))
    matching = bipartite_matching(adjacency)
    cover_left, cover_right = minimum_vertex_cover(adjacency, matching)
    if args.json:
        print(json.dumps({
            "matching_size": len(matching),
            "matching": dict(sorted(matching.items())),
            "min_vertex_cover": {
                "left": sorted(cover_left),
                "right": sorted(cover_right),
                "size": len(cover_left) + len(cover_right),
            },
        }, indent=2, sort_keys=True))
    else:
        print("maximum matching: %d" % len(matching))
        for left in sorted(matching):
            print("  %s -- %s" % (left, matching[left]))
        cover = sorted(cover_left) + sorted(cover_right)
        print("minimum vertex cover (%d): %s"
              % (len(cover), ", ".join(cover) if cover else "(empty)"))
    return 0


def _parse_matrix(text):
    matrix = []
    for lineno, raw in enumerate(text.splitlines(), start=1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        row = []
        for token in line.split(","):
            token = token.strip()
            if not token:
                raise ValueError("line %d: empty cell in CSV row" % lineno)
            row.append(_parse_number(token, "line %d cell" % lineno))
        matrix.append(row)
    if not matrix:
        raise ValueError("cost matrix is empty")
    return matrix


def _cmd_assignment(args):
    matrix = _parse_matrix(_read(args.file))
    total, pairs = hungarian(matrix, maximize=args.maximize)
    label = "maximum" if args.maximize else "minimum"
    if args.json:
        print(json.dumps({
            "objective": label,
            "total": total,
            "assignment": [
                {"row": r, "col": c, "cost": matrix[r][c]}
                for r, c in pairs
            ],
        }, indent=2, sort_keys=True))
    else:
        print("%s total: %s" % (label, _fmt(total)))
        for r, c in pairs:
            print("  row %d -> col %d (cost %s)" % (r, c, _fmt(matrix[r][c])))
    return 0


def _cmd_mincost(args):
    edges = parse_edges(_read(args.file))
    demand = None
    if args.demand is not None:
        demand = _parse_number(args.demand, "demand")
    sent, total_cost, flows = min_cost_flow(
        edges, args.source, args.sink, demand=demand
    )
    used = {k: v for k, v in sorted(flows.items()) if v > 0}
    if args.json:
        print(json.dumps({
            "source": args.source,
            "sink": args.sink,
            "demand": demand,
            "flow_sent": sent,
            "total_cost": total_cost,
            "flows": {"%s->%s" % k: v for k, v in used.items()},
        }, indent=2, sort_keys=True))
    else:
        print("flow sent %s -> %s: %s"
              % (args.source, args.sink, _fmt(sent)))
        if demand is not None and sent < demand:
            print("  (demand %s could not be fully met)" % _fmt(demand))
        print("total cost: %s" % _fmt(total_cost))
        for (u, v), flow in used.items():
            print("  %s -> %s: %s" % (u, v, _fmt(flow)))
    return 0


def _cmd_generate(args):
    edges = generate_network(
        n_nodes=args.nodes,
        edge_prob=args.prob,
        max_capacity=args.max_capacity,
        seed=args.seed,
    )
    text = "".join("%s %s %s\n" % (u, v, _fmt(cap)) for u, v, cap in edges)
    if args.output:
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write(text)
        print("wrote %d edges to %s" % (len(edges), args.output),
              file=sys.stderr)
    else:
        sys.stdout.write(text)
    return 0


# --------------------------------------------------------------------------
# Argument parsing
# --------------------------------------------------------------------------

def build_parser():
    parser = argparse.ArgumentParser(
        prog="flow-lab",
        description="Network flow and assignment tools: max flow, "
                    "min cut, bipartite matching, Hungarian assignment, "
                    "and min-cost flow.",
    )
    parser.add_argument("--version", action="version",
                        version="flow-lab %s" % __version__)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("maxflow", help="maximum s-t flow")
    p.add_argument("file", help="edge list file ('-' for stdin)")
    p.add_argument("--source", default="s")
    p.add_argument("--sink", default="t")
    p.add_argument("--algorithm",
                   choices=["dinic", "edmonds-karp", "both"],
                   default="dinic")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_cmd_maxflow)

    p = sub.add_parser("mincut", help="minimum s-t cut")
    p.add_argument("file", help="edge list file ('-' for stdin)")
    p.add_argument("--source", default="s")
    p.add_argument("--sink", default="t")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_cmd_mincut)

    p = sub.add_parser("matching",
                       help="maximum bipartite matching + min vertex cover")
    p.add_argument("file", help="'left right' pair file ('-' for stdin)")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_cmd_matching)

    p = sub.add_parser("assignment", help="Hungarian assignment on a CSV matrix")
    p.add_argument("file", help="CSV cost matrix, no header ('-' for stdin)")
    p.add_argument("--maximize", action="store_true",
                   help="maximise total instead of minimising")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_cmd_assignment)

    p = sub.add_parser("mincost", help="minimum-cost flow")
    p.add_argument("file",
                   help="edge list with cost column ('-' for stdin)")
    p.add_argument("--source", default="s")
    p.add_argument("--sink", default="t")
    p.add_argument("--demand", default=None,
                   help="flow amount wanted (default: as much as possible)")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_cmd_mincost)

    p = sub.add_parser("generate", help="generate a random network (DAG)")
    p.add_argument("--nodes", type=int, default=10)
    p.add_argument("--prob", type=float, default=0.3)
    p.add_argument("--max-capacity", type=int, default=20)
    p.add_argument("--seed", type=int, default=None)
    p.add_argument("-o", "--output", default=None,
                   help="write to this file instead of stdout")
    p.set_defaults(func=_cmd_generate)

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, OSError) as exc:
        print("error: %s" % exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
