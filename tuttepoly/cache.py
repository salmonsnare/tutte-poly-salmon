"""Reusable and persistent cache for deletion-contraction."""

from __future__ import annotations
from typing import Any

import json
from pathlib import Path

CACHE_VERSION = 1


class TutteCache:
    """Cache of Tutte coefficient tables keyed by canonical graph keys.

    Parameters
    ----------
    data : dict, optional
        Initial mapping from canonical keys to coefficient tables.
    """

    def __init__(self, data: dict[Any, Any] | None = None) -> None:
        self._data: dict[tuple[Any, ...], dict[tuple[int, int], int]] = dict(data or {})
        self.hits = 0
        self.misses = 0

    def lookup(self, key: tuple[Any, ...]) -> Any:
        """Return a cached table, or ``None`` on a miss."""
        if key in self._data:
            self.hits += 1
            return {tuple(item): coeff for item, coeff in self._data[key].items()}
        self.misses += 1
        return None

    def store_value(self, key: tuple[Any, ...], value: dict[Any, Any]) -> None:
        """Store a coefficient table."""
        self._data[key] = dict(value)

    def clear(self) -> None:
        """Remove every cached polynomial and reset the hit counters."""
        self._data.clear()
        self.hits = 0
        self.misses = 0

    def __len__(self) -> int:
        return len(self._data)

    def save(self, path: Any) -> None:
        """Write the cache to a JSON file."""
        payload = {
            "version": CACHE_VERSION,
            "entries": [
                {
                    "key": _encode_key(key),
                    "coefficients": [[i, j, coeff] for (i, j), coeff in table.items()],
                }
                for key, table in self._data.items()
            ],
        }
        Path(path).write_text(json.dumps(payload), encoding="utf-8")

    @classmethod
    def load(cls, path: Any) -> TutteCache:
        """Load a cache written by :meth:`save`.

        Raises
        ------
        ValueError
            If the file is not a cache of a supported version.
        """
        try:
            payload = json.loads(Path(path).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise ValueError(f"cannot read Tutte cache: {exc}") from exc
        if not isinstance(payload, dict) or payload.get("version") != CACHE_VERSION:
            raise ValueError("unsupported Tutte cache version")
        cache = cls()
        for entry in payload.get("entries", []):
            key = _decode_key(entry["key"])
            table = {(int(i), int(j)): int(coeff) for i, j, coeff in entry["coefficients"]}
            cache._data[key] = table
        return cache


def _encode_key(key: Any) -> Any:
    if isinstance(key, tuple):
        return [_encode_key(item) for item in key]
    if isinstance(key, list):
        return [_encode_key(item) for item in key]
    return key


def _decode_key(key: Any) -> Any:
    if isinstance(key, list):
        return tuple(_decode_key(item) for item in key)
    return key
