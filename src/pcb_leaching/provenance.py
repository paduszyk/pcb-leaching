"""Content hashing for definitions and provenance records."""

from __future__ import annotations

import hashlib
from importlib import resources
from importlib.resources.abc import Traversable
from pathlib import Path

_CHUNK = 1 << 20


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path | Traversable) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(_CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def builtin_definition_files() -> dict[str, Traversable]:
    root = resources.files("pcb_leaching.definitions")
    return {
        entry.name: entry
        for entry in sorted(root.iterdir(), key=lambda e: e.name)
        if entry.is_file() and entry.name.endswith((".csv", ".yaml"))
    }


def builtin_definition_hashes() -> dict[str, str]:
    """SHA-256 of every built-in definition file, keyed by file name."""
    return {name: sha256_file(entry) for name, entry in builtin_definition_files().items()}


def combined_hash(hashes: dict[str, str]) -> str:
    """Order-independent fingerprint of a set of named hashes."""
    joined = "\n".join(f"{k}={hashes[k]}" for k in sorted(hashes))
    return sha256_bytes(joined.encode("utf-8"))
