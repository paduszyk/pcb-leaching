"""Shared fixtures. Integration tests are opt-in even when licensed binaries are present."""

from __future__ import annotations

import pytest

from pcb_leaching.compositions.resolver import CompositionResolver, load_catalog
from pcb_leaching.library.loader import load_library


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--run-integration",
        action="store_true",
        default=False,
        help="Run tests marked 'integration' (requires configured licensed executables).",
    )


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    if config.getoption("--run-integration"):
        return
    skip = pytest.mark.skip(
        reason="integration test: opt in with --run-integration (unverified, not passed)"
    )
    for item in items:
        if "integration" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(scope="session")
def lib():
    return load_library()


@pytest.fixture(scope="session")
def resolver(lib):
    return CompositionResolver(load_catalog(), lib)
