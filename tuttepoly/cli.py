"""Command-line interface for Tutte polynomial computations."""

from __future__ import annotations
from typing import Any

import argparse
import json
import sys

import sympy as sp

from tuttepoly.compute import evaluate_at, tutte_polynomial
from tuttepoly.inverse import InvalidTuttePolynomial, graphs_from_tutte
from tuttepoly.serialize import graph_from_json
from tuttepoly.specialize import (
    chromatic_polynomial,
    flow_polynomial,
    reliability_polynomial,
)


def main(argv: list[str] | None = None) -> int:
    """Run the ``tuttepoly`` command-line interface."""
    parser = argparse.ArgumentParser(prog="tuttepoly")
    parser.add_argument("--json", action="store_true", help="write JSON output")
    sub = parser.add_subparsers(dest="command", required=True)

    polynomial = sub.add_parser("polynomial", help="print the Tutte polynomial")
    polynomial.add_argument("graph")

    evaluate = sub.add_parser("evaluate", help="evaluate the Tutte polynomial")
    evaluate.add_argument("graph")
    evaluate.add_argument("--x", required=True)
    evaluate.add_argument("--y", required=True)

    specialize = sub.add_parser("specialize", help="print a specialization")
    specialize.add_argument("graph")
    specialize.add_argument(
        "--name",
        required=True,
        choices=["chromatic", "flow", "reliability"],
    )

    inverse = sub.add_parser("inverse", help="search for graphs with a given polynomial")
    inverse.add_argument("--poly", required=True)
    inverse.add_argument("--max-vertices", type=int, default=5)
    inverse.add_argument("--max-edges", type=int, default=6)

    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code) if isinstance(exc.code, int) else 1

    try:
        if args.command == "polynomial":
            graph = _read_graph(args.graph)
            result = tutte_polynomial(graph)
            _emit(args.json, {"polynomial": str(result.expression)}, str(result.expression))
        elif args.command == "evaluate":
            graph = _read_graph(args.graph)
            value = evaluate_at(graph, sp.sympify(args.x), sp.sympify(args.y))
            _emit(args.json, {"value": str(value)}, str(value))
        elif args.command == "specialize":
            graph = _read_graph(args.graph)
            if args.name == "chromatic":
                value = chromatic_polynomial(graph)
            elif args.name == "flow":
                value = flow_polynomial(graph)
            else:
                value = reliability_polynomial(graph)
            _emit(args.json, {"polynomial": str(value)}, str(value))
        elif args.command == "inverse":
            found = graphs_from_tutte(
                sp.sympify(args.poly),
                max_vertices=args.max_vertices,
                max_edges=args.max_edges,
            )
            payload = {
                "message": found.message,
                "families": found.families,
                "graphs": [
                    {
                        "vertices": list(graph.nodes()),
                        "edges": [list(edge) for edge in graph.edges()],
                    }
                    for graph in found.graphs
                ],
            }
            text = found.message + "\n" + "\n".join(
                str(sorted(graph.edges())) for graph in found.graphs
            )
            _emit(args.json, payload, text)
    except (OSError, ValueError, InvalidTuttePolynomial, json.JSONDecodeError) as exc:
        print(str(exc), file=sys.stderr)
        return 1
    return 0


def _read_graph(path: str) -> Any:
    with open(path, encoding="utf-8") as handle:
        return graph_from_json(handle.read())


def _emit(as_json: bool, payload: dict[Any, Any], text: str) -> None:
    if as_json:
        print(json.dumps(payload))
    else:
        print(text)


if __name__ == "__main__":
    raise SystemExit(main())
