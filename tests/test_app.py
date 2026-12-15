"""Smoke tests: every app page renders from the result files without raising."""

from pathlib import Path

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

APP = Path(__file__).resolve().parents[1] / "app"
PAGES = [APP / "Home.py", *sorted((APP / "pages").glob("*.py"))]


@pytest.mark.parametrize("page", PAGES, ids=[p.stem for p in PAGES])
def test_page_runs(page, monkeypatch):
    monkeypatch.syspath_prepend(str(APP))
    at = AppTest.from_file(str(page), default_timeout=60).run()
    assert not at.exception, [e.value for e in at.exception]


def test_rechallenge_page_states_unavailability(monkeypatch):
    monkeypatch.syspath_prepend(str(APP))
    at = AppTest.from_file(str(APP / "pages" / "5_Rechallenge.py"), default_timeout=60).run()
    assert any("unavailable" in i.value for i in at.info)


def test_app_requirements_cover_page_imports():
    """Community Cloud installs app/requirements.txt only, so every third-party import must be listed."""
    import ast
    import sys

    reqs = {
        line.split("==")[0].split(">=")[0].strip().lower()
        for line in (APP / "requirements.txt").read_text().splitlines()
        if line.strip() and not line.startswith("#")
    }
    local = {p.stem for p in APP.glob("*.py")}
    missing = set()
    for page in [*APP.glob("*.py"), *(APP / "pages").glob("*.py")]:
        for node in ast.walk(ast.parse(page.read_text())):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                names = [node.module]
            for n in names:
                top = n.split(".")[0]
                if top not in sys.stdlib_module_names and top not in local and top.lower() not in reqs:
                    missing.add(top)
    assert not missing, f"add to app/requirements.txt: {sorted(missing)}"
