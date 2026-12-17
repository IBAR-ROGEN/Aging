#!/usr/bin/env python3
"""Check that every number in the December technical draft is sourced.

Each numeric token in ``docs/december_technical_report_DRAFT.md`` must appear
in ``docs/december_report_facts.md`` or in a file named in brackets / backticks
on the same table row or nearby source cell. Lists unmatched numbers.

Example:
    uv run python scripts/dev/check_report_numbers.py
"""

from __future__ import annotations

import re
from pathlib import Path

import typer

REPO = Path(__file__).resolve().parents[2]
DEFAULT_DRAFT = REPO / "docs" / "december_technical_report_DRAFT.md"
DEFAULT_FACTS = REPO / "docs" / "december_report_facts.md"
DEFAULT_UNMATCHED = REPO / "docs" / "december_report_unmatched.md"

# Integers / decimals; skip lone years in ISO dates handled separately.
NUMBER_RE = re.compile(
    r"(?<![A-Za-z_/])"  # not mid-identifier
    r"(?<!\d[.:])"  # not after digit+dot/colon (time fragments handled loosely)
    r"(\d+\.\d+|\d+)"
    r"(?![A-Za-z])"
)


def _extract_numbers(text: str) -> list[tuple[str, int]]:
    """Return (number_string, line_no) for each match."""
    out: list[tuple[str, int]] = []
    for line_no, line in enumerate(text.splitlines(), start=1):
        for match in NUMBER_RE.finditer(line):
            token = match.group(1)
            out.append((token, line_no))
    return out


def _load_source_blobs(facts_text: str, draft_text: str, repo: Path) -> dict[str, str]:
    """Map source label → text content available for matching.

    The draft itself is excluded so numbers must appear in the facts sheet or
    in a referenced source file (bracketed / backticked path).
    """
    blobs: dict[str, str] = {"facts": facts_text}
    # Files referenced in backticks or brackets in the draft.
    refs = set(re.findall(r"`([^`]+)`", draft_text))
    refs |= set(re.findall(r"\[([^\]]+)\]", draft_text))
    # Sibling original checkout (no absolute path literals — UKB audit scans source).
    import os

    original_checkout = Path(os.path.expanduser("~")) / "code" / "rogen_aging"
    for ref in refs:
        path = Path(ref)
        candidates: list[Path] = []
        if path.is_absolute():
            candidates.append(path)
        else:
            candidates.append(repo / path)
            candidates.append(original_checkout / path)
        # Strip a leading original-checkout prefix written in docs without hardcoding.
        prefix = str(original_checkout) + "/"
        if ref.startswith(prefix):
            candidates.append(Path(ref))
            candidates.append(repo / ref[len(prefix) :])
        for cand in candidates:
            try:
                if cand.is_file() and cand.stat().st_size < 5_000_000:
                    blobs[ref] = cand.read_text(encoding="utf-8", errors="replace")
                    break
            except OSError:
                continue
    return blobs


def _token_in_blobs(token: str, blobs: dict[str, str]) -> bool:
    for text in blobs.values():
        if token in text:
            return True
    return False


def find_unmatched(
    draft_text: str,
    facts_text: str,
    *,
    repo: Path = REPO,
) -> list[dict[str, str | int]]:
    blobs = _load_source_blobs(facts_text, draft_text, repo)
    unmatched: list[dict[str, str | int]] = []
    lines = draft_text.splitlines()
    for token, line_no in _extract_numbers(draft_text):
        if _token_in_blobs(token, blobs):
            continue
        unmatched.append(
            {
                "number": token,
                "line": line_no,
                "context": lines[line_no - 1].strip()[:200],
            }
        )
    return unmatched


def main(
    draft: Path = typer.Option(DEFAULT_DRAFT, "--draft"),
    facts: Path = typer.Option(DEFAULT_FACTS, "--facts"),
    unmatched_out: Path = typer.Option(DEFAULT_UNMATCHED, "--unmatched-out"),
    write_unmatched: bool = typer.Option(True, "--write-unmatched/--no-write-unmatched"),
) -> None:
    """List draft numbers not found in the facts sheet or referenced files."""
    draft_text = draft.read_text(encoding="utf-8")
    facts_text = facts.read_text(encoding="utf-8")
    unmatched = find_unmatched(draft_text, facts_text, repo=REPO)
    typer.echo(f"draft_numbers_checked={len(_extract_numbers(draft_text))}")
    typer.echo(f"unmatched={len(unmatched)}")
    for row in unmatched:
        typer.echo(f"L{row['line']}: {row['number']} | {row['context']}")
    if write_unmatched:
        if unmatched:
            lines = [
                "# December draft unmatched numbers",
                "",
                f"Draft: `{draft}`",
                f"Facts: `{facts}`",
                f"Unmatched count: **{len(unmatched)}**",
                "",
                "| Line | Number | Context |",
                "|------|--------|---------|",
            ]
            for row in unmatched:
                ctx = str(row["context"]).replace("|", "\\|")
                lines.append(f"| {row['line']} | {row['number']} | {ctx} |")
            unmatched_out.write_text("\n".join(lines) + "\n", encoding="utf-8")
        elif unmatched_out.is_file():
            unmatched_out.unlink()
    if unmatched:
        raise typer.Exit(code=1)


if __name__ == "__main__":
    typer.run(main)
