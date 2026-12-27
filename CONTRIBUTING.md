# Contributing to tutte-poly-salmon

Thank you for considering a contribution. This file explains the project
scope, how to set up a development environment, and what to expect from
review.

## Vision and scope

tutte-poly-salmon computes Tutte polynomials of finite undirected
multigraphs, including loops and parallel edges. It returns a SymPy
polynomial and an integer coefficient matrix, evaluates standard
specializations, and searches for example graphs with a prescribed Tutte
polynomial.

In scope:

- Tutte polynomials, related graph and matroid polynomials, and documented
  specializations
- Inverse search and Tutte-equivalence checks within explicit size limits
- A NetworkX-friendly Python API, serialization, and the `tuttepoly` CLI
- Tests, type checks, examples, and Sphinx documentation for those features

Out of scope:

- General computer-algebra systems, interactive notebooks as a required
  interface, or replacements for NetworkX, SageMath, or specialized C/C++
  Tutte engines
- Features that need a different license, closed data, or unpublished
  algorithms without a public reference
- Unbounded performance claims; timings in this repository are
  machine-specific

Open an issue before a large change so the proposed work can be checked
against this scope.

## Development setup

Requires Python 3.10 or newer.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[test,docs]"
```

The optional `plot` extra installs matplotlib for `plot_roots`.

## Tests and documentation checks

Run the same checks that CI runs:

```bash
pytest -W error
python -m mypy tuttepoly
python docs/check_examples.py
python -m sphinx -W --keep-going -b html docs docs/_build/html
```

`bash docs/build.sh` runs the documentation examples and the Sphinx build.
Docstrings use NumPy style and are written in English. Add a guide section
when a new public operation needs a worked example, and add the symbol to
the corresponding API page.

## Pull requests

1. Fork the repository and create a branch from `main`.
2. Keep the change focused. Match the existing code style and public API
   conventions.
3. Add or update tests for behavior changes. Keep `pytest -W error` and
   `python -m mypy tuttepoly` passing.
4. Update documentation and examples when the public API or user-facing
   behavior changes. Run `python docs/check_examples.py` and the Sphinx
   build.
5. Fill in the pull request template, including the related issue if one
   exists.
6. Note any user-visible change in `CHANGELOG.md` under Unreleased.

Maintainers may decline a pull request that is out of scope, lacks tests,
or changes behavior without documentation. A declined patch is not a
judgment of the contributor.

## Issues

Use the GitHub issue forms:

- Bug reports: include the package version, Python version, a minimal
  reproduction, expected result, and actual result.
- Feature requests: describe the use case, how it fits the project scope,
  and any mathematical reference if the request is algorithmic.

Search existing issues before opening a new one. Keep discussion on the
issue tracker so later readers can find it.

Security reports do not belong in public issues. Follow [SECURITY.md](SECURITY.md).

## Maintainer response expectations

This is a volunteer project with a single maintainer. Review is part-time.

- You can usually expect a first response on an issue or pull request
  within 7 days.
- If there is no reply after 14 days, a short ping on the same thread is
  welcome.
- Complex reviews, releases, and out-of-scope requests may take longer.
- The maintainer may close issues that are duplicates, out of scope, or
  missing the information requested in the template.

These timelines are goals, not a support contract. See [SUPPORT.md](SUPPORT.md)
for where to ask questions.

## Code of conduct

Participation is governed by [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md).
