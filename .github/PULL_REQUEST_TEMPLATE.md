## Summary

<!-- What does this change do, and why? -->

## Related issue

<!-- Fixes #123, or "None". Open an issue first for large changes. -->

## Checklist

- [ ] The change fits the project scope in CONTRIBUTING.md
- [ ] `pytest -W error` passes
- [ ] `python -m mypy tuttepoly` passes
- [ ] `python docs/check_examples.py` passes
- [ ] `python -m sphinx -W --keep-going -b html docs docs/_build/html` passes
- [ ] Tests cover behavior changes
- [ ] Documentation and examples are updated when the public API changes
- [ ] CHANGELOG.md notes any user-visible change under Unreleased
