# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Community health files, issue and pull request templates, and Dependabot
  configuration.

## [0.3.0] - 2026-12-25

### Added

- Ribbon graphs and the Bollobas-Riordan polynomial.
- Grid-strip transfer matrices and strip Tutte polynomials for widths 1, 2,
  and 3.
- Chromatic and flow roots, with optional plotting through the `plot` extra.
- Floating-point random-cluster and Potts values. Exact partition functions
  keep their symbolic return type.
- Signed-graph Tutte polynomials. All-positive signs recover the ordinary
  Tutte polynomial.
- Tutte inequality checks and coefficient sequences. A passing check is not
  a proof of the open graph inequality.
- Parallel deletion-contraction through a `workers` argument.
- Sparse nonzero coefficients and integer evaluation.
- Plane duals from a rotation system and a self-duality check.
- Strict mypy checking, CI type checking, and a benchmark script.

## [0.2.0] - 2026-12-25

### Added

- Edge selectors for deletion-contraction.
- Point evaluation without building the coefficient matrix.
- The `tuttepoly` command-line interface.
- JSON serialization for graphs and polynomials, graph6 for simple graphs,
  and sparse6 for multigraphs with loops.
- A reusable Tutte cache that can be saved and loaded as JSON.
- Matroid Tutte polynomials from a matrix over the rationals or a prime
  field.
- Multivariate Tutte polynomials with one weight per edge.
- Jones polynomials of alternating links from a Tait graph and writhe.
- Tutte-equivalence classes and uniqueness checks within explicit limits.
- A treewidth algorithm that rejects graphs wider than `max_width`.

## [0.1.0] - 2026-12-24

### Added

- Tutte polynomials of finite undirected multigraphs, including loops and
  parallel edges.
- Deletion-contraction, rank expansion, and spanning-tree activity
  algorithms.
- SymPy expressions, integer coefficient matrices, and standard
  specializations.
- Inverse search for example graphs with a prescribed Tutte polynomial.
- Planar duality checks and a NetworkX interface.
- Tests, examples, and Sphinx documentation.

[Unreleased]: https://github.com/salmonsnare/tutte-poly-salmon/compare/b53cbc8181ea5ec162790df45e9d7af0ed8f1d21...HEAD
[0.3.0]: https://github.com/salmonsnare/tutte-poly-salmon/commit/b53cbc8181ea5ec162790df45e9d7af0ed8f1d21
[0.2.0]: https://github.com/salmonsnare/tutte-poly-salmon/commit/1ddcd92dc6eddfcd87f1d57766c5b65895839da7
[0.1.0]: https://github.com/salmonsnare/tutte-poly-salmon/commit/0a567b15a36cc1324930e1992dd3208b56dbb228
