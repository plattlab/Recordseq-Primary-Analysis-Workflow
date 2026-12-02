import os
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPTS = REPO / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))


@pytest.fixture
def scripts():
    return SCRIPTS


@pytest.fixture
def python_on_path(tmp_path, monkeypatch):
    """The runner scripts call `python`; make that the interpreter running the tests."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    (bindir / "python").symlink_to(sys.executable)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    return bindir
