"""Execute every documentation example.

The HTML pages include the scripts in ``docs/examples`` with
``literalinclude``. The README examples are the fenced Python blocks in
``README.md``. A failure means a published snippet no longer matches the
library.
"""

from __future__ import annotations

import re
import runpy
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = Path(__file__).resolve().parent / "examples"
README = ROOT / "README.md"
PYTHON_BLOCK = re.compile(r"```python\n(.*?)```", re.DOTALL)


def _run_readme() -> list[str]:
    failures = []
    text = README.read_text(encoding="utf-8")
    blocks = PYTHON_BLOCK.findall(text)
    namespace: dict = {"__name__": "__main__"}
    for index, block in enumerate(blocks, start=1):
        print(f"== README block {index}")
        try:
            exec(compile(block, f"README.md:{index}", "exec"), namespace)
        except Exception as exc:  # noqa: BLE001 - report every example, then fail.
            failures.append(f"README block {index}: {exc}")
            print(f"FAILED README block {index}: {exc}", file=sys.stderr)
    return failures


def main() -> int:
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    scripts = sorted(EXAMPLES.glob("*.py"))
    failures = []
    for path in scripts:
        print(f"== {path.name}")
        try:
            runpy.run_path(str(path), run_name="__main__")
        except Exception as exc:  # noqa: BLE001 - report every example, then fail.
            failures.append(f"{path.name}: {exc}")
            print(f"FAILED {path.name}: {exc}", file=sys.stderr)
    failures.extend(_run_readme())
    if failures:
        return 1
    print(f"ok ({len(scripts)} examples, README blocks included)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
