"""Time Tutte algorithms on a few named graphs.

The printed times depend on the machine, the Python build, and the cache
state. They are not a general speed claim.
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tuttepoly import evaluate_at, tutte_polynomial


def _graphs():
    return {
        "K_4": nx.complete_graph(4),
        "Petersen": nx.petersen_graph(),
        "K_6": nx.complete_graph(6),
        "C_8": nx.cycle_graph(8),
    }


def run(graph_names: list[str] | None = None) -> dict:
    selected = _graphs()
    if graph_names:
        selected = {name: selected[name] for name in graph_names}
    rows = []
    for name, graph in selected.items():
        jobs = [("deletion", lambda g=graph: tutte_polynomial(g, algorithm="deletion"))]
        if graph.number_of_edges() <= 12:
            jobs.append(("rank", lambda g=graph: tutte_polynomial(g, algorithm="rank")))
        if name.startswith("C_"):
            jobs.append(("treewidth", lambda g=graph: tutte_polynomial(g, algorithm="treewidth")))
        jobs.append(("evaluate_at", lambda g=graph: evaluate_at(g, 1, 1)))
        for algorithm, call in jobs:
            start = time.perf_counter()
            call()
            elapsed = time.perf_counter() - start
            rows.append({"graph": name, "algorithm": algorithm, "seconds": elapsed})
    return {
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "rows": rows,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Time Tutte polynomial algorithms.")
    parser.add_argument("--graphs", nargs="*", default=None)
    parser.add_argument("--json", default="benchmarks/last-run.json")
    args = parser.parse_args(argv)
    payload = run(args.graphs)
    print(f"Python {payload['python_version']} on {payload['platform']}")
    print(f"{'graph':<12} {'algorithm':<12} {'seconds':>10}")
    for row in payload["rows"]:
        print(f"{row['graph']:<12} {row['algorithm']:<12} {row['seconds']:10.6f}")
    target = Path(args.json)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print("Times depend on the machine and are not a general speed claim.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
