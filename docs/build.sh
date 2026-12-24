#!/usr/bin/env bash
# Build the English documentation into docs/_build/html.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
if command -v sphinx-build >/dev/null 2>&1; then
  SPHINX=(sphinx-build)
else
  SPHINX=(python3 -m sphinx)
fi
python3 docs/check_examples.py
"${SPHINX[@]}" -W --keep-going -b html docs docs/_build/html -d docs/_build/doctrees
echo "HTML: ${ROOT}/docs/_build/html/index.html"
