"""Synthetic mismatch test for scripts/dev/check_report_numbers.py."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path


def _load_mod():
    path = Path("scripts/dev/check_report_numbers.py")
    spec = importlib.util.spec_from_file_location("check_report_numbers", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_synthetic_unmatched_number(tmp_path: Path) -> None:
    mod = _load_mod()
    facts = "Known fact value 47 appears here.\n"
    draft = (
        "# Draft\n\n"
        "| Item | Value | Source |\n"
        "|------|-------|--------|\n"
        "| Known | 47 | facts |\n"
        "| Bogus | 999001 |\n"
    )
    unmatched = mod.find_unmatched(draft, facts, repo=tmp_path)
    numbers = {str(row["number"]) for row in unmatched}
    assert "999001" in numbers
    assert "47" not in numbers


def test_real_draft_has_zero_unmatched() -> None:
    mod = _load_mod()
    draft = Path("docs/december_technical_report_DRAFT.md")
    facts = Path("docs/december_report_facts.md")
    if not draft.is_file() or not facts.is_file():
        import pytest

        pytest.skip("draft/facts missing")
    unmatched = mod.find_unmatched(
        draft.read_text(encoding="utf-8"),
        facts.read_text(encoding="utf-8"),
        repo=Path("."),
    )
    assert unmatched == []
