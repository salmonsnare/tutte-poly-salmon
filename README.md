# tutte-poly-salmon

tutte-poly-salmon computes Tutte polynomials of finite undirected multigraphs,
including loops and parallel edges. It returns a SymPy polynomial and an
integer coefficient matrix, evaluates the usual specializations, and searches
for example graphs with a prescribed Tutte polynomial.

The project stays focused on those graph and matroid computations, a
NetworkX-friendly Python API, and the `tuttepoly` command-line interface.

Requires Python 3.10 or newer. Runtime dependencies are NetworkX, SymPy, and
NumPy.

## Documentation

- [HTML documentation](https://salmonsnare.github.io/tutte-poly-salmon/)
- [Changelog](CHANGELOG.md)

The sources are in [`docs/`](docs/index.rst). Build them with `bash docs/build.sh`.

## Installation

```bash
pip install -e .
pip install -e ".[test]"
pip install -e ".[docs]"
```

## Quickstart

```python
import networkx as nx
from tuttepoly import tutte_polynomial

result = tutte_polynomial(nx.cycle_graph(5))
assert str(result.expression) == "x**4 + x**3 + x**2 + x + y"
assert int(result.coefficients[0, 1]) == 1
```

The same function accepts `nx.MultiGraph` inputs with loops and parallel edges.
`algorithm="rank"` uses the subset expansion, `algorithm="activity"` uses
spanning-tree activities, and `algorithm="treewidth"` uses a tree
decomposition. `edge_selector` chooses the deletion-contraction edge, and
`evaluate_at` evaluates one point without building the coefficient matrix.

Release 0.2.0 also provides a reusable cache, JSON and graph6/sparse6
serialization, matroid input from a matrix, a multivariate Tutte polynomial,
the Jones polynomial of an alternating link, Tutte-equivalence classes, and
the `tuttepoly` command-line interface.

Release 0.3.0 adds ribbon graphs and the Bollobas-Riordan polynomial,
transfer-matrix strips, chromatic and flow roots, floating-point
random-cluster and Potts values, signed-graph polynomials, inequality
checks, parallel deletion-contraction, sparse coefficients, and self-dual
plane graphs. Plotting roots needs the optional `plot` extra.

```python
import networkx as nx
from tuttepoly import graphs_from_tutte, spanning_tree_count, tutte_polynomial

assert spanning_tree_count(nx.petersen_graph()) == 2000
found = graphs_from_tutte(tutte_polynomial(nx.cycle_graph(3)).expression, max_vertices=4, max_edges=5)
assert found.graphs and found.exhaustive
```

## Comparison

A fuller survey is in [`docs/comparison.rst`](docs/comparison.rst). The table
records tools that were checked against their documentation or source.

| Tool | Language | Multigraphs and loops | Inverse search | NetworkX interface |
| --- | --- | --- | --- | --- |
| NetworkX `tutte_polynomial` | Python | Accepted in NetworkX 3.7 | No | Native |
| SageMath graph and matroid methods | Python/Sage | Yes for graphs | No | Via conversion |
| Haggard–Pearce–Royle `tutte` | C++ | Yes | No | No |
| BHKK `tutte_bhkk` | C | Simple graphs only | No | Wrapper for simple graphs |
| Mathematica `TuttePolynomial` | Wolfram Language | Yes | No | No |
| Maple `GraphTheory[TuttePolynomial]` | Maple | Multiplicities as integer weights | No | No |
| tusc | Python | NetworkX graphs | No | Yes |
| pyrmathgraphinvariants | Rust/Python | Simple graphs, at most 24 edges | No | Own graph type |
| tutte-poly-salmon | Python | Yes | Yes, within limits | Yes |

Release 0.2.0 also includes a command-line interface, graph6 and sparse6
serialization, matroid input, edge weights, the Jones polynomial of an
alternating link, and a treewidth algorithm. Release 0.3.0 adds ribbon
graphs, strip recurrences, roots, numeric Potts values, signed graphs, and
inequality checks. Those features are described in the comparison notes.

On one Linux x86_64 run with CPython 3.12, deletion-contraction in this
package and NetworkX 3.7 took about 0.07 s and 1.37 s on the Petersen graph,
and about 0.10 s and 0.84 s on `K_6`. These timings are machine-specific and
are not a general speed claim.

## Examples

The scripts in `examples/` cover:

- `basic_computation.py`: NetworkX input, coefficient matrices, and algorithm agreement
- `specializations.py`: chromatic and flow polynomials, counts, reliability, and duality
- `inverse_search.py`: graphs recovered from a Tutte polynomial
- `equivalent_pairs.py`: non-isomorphic graphs with the same Tutte polynomial
- `release_features.py`: selectors, point evaluation, serialization, matroids,
  edge weights, the Jones polynomial, and equivalence classes
- `release_0_3.py`: ribbon graphs, strips, roots, numeric values, signed
  graphs, inequality checks, and sparse coefficients

Documentation examples are executed by `python docs/check_examples.py`.

## Development

```bash
pytest -W error
python -m mypy tuttepoly
python docs/check_examples.py
python -m sphinx -W --keep-going -b html docs docs/_build/html
python benchmarks/run_benchmarks.py
```

## Contributing, community, security, and support

- [Contributing](CONTRIBUTING.md): project scope, development setup, tests,
  documentation checks, and pull request guidelines
- [Code of Conduct](CODE_OF_CONDUCT.md): expected behavior and how to report
  a violation
- [Security](SECURITY.md): supported versions and private vulnerability
  reporting
- [Support](SUPPORT.md): questions, bugs, feature requests, and documentation

This is a volunteer project with a single maintainer. See CONTRIBUTING.md for
realistic response expectations.

## License

MIT. See [LICENSE](LICENSE).
