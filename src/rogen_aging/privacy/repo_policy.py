"""UK Biobank repository policy scan for identifiers, RAP paths, and notebooks.

The shell hooks call this module. Patterns are built so this file does not
contain a forbidden literal of its own.
"""

from __future__ import annotations

import csv
import io
import json
import os
import re
import subprocess
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import cast

import typer

_MNT_PROJECT = "/" + "mnt" + "/" + "project"
_DNANEXUS_RE = re.compile(r"\b(?:file|project|record)-[A-Za-z0-9]{24}\b")
_FIELD_P_RE = re.compile(r"(?<![A-Za-z0-9_])p[0-9]{2,}_i[0-9]+(?:_a[0-9]+)?\b")
_FIELD_F_RE = re.compile(r"(?<![A-Za-z0-9_])f\.[0-9]+\.[0-9]+\.[0-9]+\b")
_SEVEN_DIGIT_RE = re.compile(r"^[0-9]{7}$")
_ID_COLUMN_RE = re.compile(
    r"^(?:eid|f\.eid|participant|participant_id|participantid)$",
    re.IGNORECASE,
)
_UKB_OUTPUT_RE = re.compile(r"(?i)ukb")

_SKIP_DIR_NAMES = frozenset({".git", ".venv", "venv", "node_modules", "__pycache__", ".r-env"})
_SKIP_CONTENT_SUFFIXES = frozenset(
    {
        "src/rogen_aging/privacy/repo_policy.py",
        "scripts/dev/security_check.sh",
        "scripts/dev/ukbb_ci_compliance_audit.sh",
    }
)

app = typer.Typer(add_completion=False, help="UK Biobank repository policy scan.")


@dataclass(frozen=True)
class Finding:
    """One policy violation."""

    path: str
    reason: str

    def format(self) -> str:
        """Return a single report line."""
        return f"{self.path}: {self.reason}"


def is_participant_column(name: str) -> bool:
    """Return True for an eid or participant id column name."""
    normalized = re.sub(r"[\s\-]+", "_", name.strip().lower())
    return _ID_COLUMN_RE.fullmatch(normalized) is not None


def is_seven_digit_id(value: object) -> bool:
    """Return True when ``value`` is a 7-digit numeric id and nothing else."""
    if isinstance(value, bool) or isinstance(value, float):
        return False
    if isinstance(value, int):
        text = str(value)
    else:
        text = str(value).strip().strip('"').strip("'")
    return _SEVEN_DIGIT_RE.fullmatch(text) is not None


def scan_text_markers(text: str) -> list[str]:
    """Return reasons for RAP paths, DNAnexus ids, and UKB field-id names."""
    reasons: list[str] = []
    if _MNT_PROJECT in text:
        reasons.append("UKB-RAP mount path")
    if _DNANEXUS_RE.search(text):
        reasons.append("DNAnexus file, project, or record id")
    if _FIELD_P_RE.search(text) or _FIELD_F_RE.search(text):
        reasons.append("UKB field-id column name")
    return reasons


def scan_delimited_ids(text: str, delimiter: str) -> list[str]:
    """Return reasons for 7-digit ids in an eid or participant column."""
    kept: list[str] = []
    for line in text.splitlines():
        stripped = line.lstrip()
        if not stripped or stripped.startswith("#"):
            continue
        kept.append(line)
    if not kept:
        return []
    rows = list(csv.reader(io.StringIO("\n".join(kept) + "\n"), delimiter=delimiter))
    if not rows:
        return []
    header = rows[0]
    indexes = [i for i, name in enumerate(header) if is_participant_column(name)]
    if not indexes:
        return []
    reasons: list[str] = []
    for row_number, row in enumerate(rows[1:], start=2):
        for index in indexes:
            if index >= len(row):
                continue
            if is_seven_digit_id(row[index]):
                reasons.append(
                    f"7-digit id in participant column {header[index]!r} at data row {row_number}"
                )
    return reasons


def scan_vcf_sample_ids(text: str) -> list[str]:
    """Return reasons for 7-digit sample ids on the VCF ``#CHROM`` line."""
    reasons: list[str] = []
    for line in text.splitlines():
        if not line.startswith("#CHROM"):
            continue
        samples = line.split("\t")[9:]
        for sample in samples:
            if is_seven_digit_id(sample):
                reasons.append(f"7-digit sample id in VCF header: {sample}")
    return reasons


def _id_values(value: object, column: str) -> list[str]:
    if isinstance(value, list):
        return [
            f"7-digit id in participant column {column!r}"
            for item in value
            if is_seven_digit_id(item)
        ]
    if is_seven_digit_id(value):
        return [f"7-digit id in participant column {column!r}"]
    return []


def scan_json_ids(value: object) -> list[str]:
    """Return reasons for 7-digit ids stored under an eid or participant key."""
    reasons: list[str] = []
    if isinstance(value, dict):
        for key, item in value.items():
            key_text = str(key)
            if is_participant_column(key_text):
                reasons.extend(_id_values(item, key_text))
            reasons.extend(scan_json_ids(item))
    elif isinstance(value, list):
        for item in value:
            reasons.extend(scan_json_ids(item))
    return reasons


def _loads(text: str) -> object | None:
    try:
        return cast(object, json.loads(text))
    except json.JSONDecodeError:
        return None


def _cell_text(value: object) -> str:
    if isinstance(value, list):
        return "".join(str(part) for part in value)
    if isinstance(value, str):
        return value
    return ""


def _output_texts(outputs: Sequence[object]) -> str:
    chunks: list[str] = []
    for output in outputs:
        if not isinstance(output, dict):
            continue
        if output.get("output_type") == "stream":
            chunks.append(_cell_text(output.get("text")))
        data = output.get("data")
        if not isinstance(data, dict):
            continue
        for key, raw in data.items():
            if not isinstance(key, str) or key.startswith("image/"):
                continue
            if key.startswith("text/"):
                chunks.append(_cell_text(raw))
    return "\n".join(chunks)


def scan_notebook(path: Path, text: str) -> list[str]:
    """Return notebook policy reasons.

    Image payloads are ignored. Base64 can contain the letters ukb by chance.
    Notebooks under ``notebooks/05_ukb_exploration/`` fail on any saved output.
    Any notebook fails when saved text output contains ``ukb``.
    """
    payload = _loads(text)
    if not isinstance(payload, dict):
        return scan_text_markers(text)
    in_ukb_dir = "notebooks" in path.parts and "05_ukb_exploration" in path.parts
    reasons: list[str] = []
    source_chunks: list[str] = []
    cells = payload.get("cells")
    if not isinstance(cells, list):
        return scan_text_markers(text)
    for index, cell in enumerate(cells):
        if not isinstance(cell, dict):
            continue
        source_chunks.append(_cell_text(cell.get("source")))
        outputs = cell.get("outputs")
        if not isinstance(outputs, list):
            outputs = []
        if in_ukb_dir and outputs:
            reasons.append(
                "non-empty notebook outputs under notebooks/05_ukb_exploration " f"(cell {index})"
            )
        blob = _output_texts(outputs)
        if blob and _UKB_OUTPUT_RE.search(blob):
            reasons.append(f"notebook output references UKB (cell {index})")
        if blob:
            reasons.extend(scan_text_markers(blob))
            reasons.extend(scan_delimited_ids(blob, ","))
    source_text = "\n".join(source_chunks)
    reasons.extend(scan_text_markers(source_text))
    reasons.extend(scan_delimited_ids(source_text, ","))
    return reasons


def _skip_content(rel: str) -> bool:
    posix = rel.replace("\\", "/")
    if posix == "README.md" or posix.startswith("docs/"):
        return True
    return posix in _SKIP_CONTENT_SUFFIXES


def read_text_if_plain(path: Path) -> str | None:
    """Return UTF-8 text, or None for files that look binary."""
    data = path.read_bytes()
    if b"\x00" in data[:4096]:
        return None
    return data.decode("utf-8", errors="replace")


def scan_file(path: Path, *, repo_root: Path) -> list[Finding]:
    """Scan one file. Returns an empty list when the path is exempt or binary."""
    try:
        rel = path.resolve().relative_to(repo_root.resolve()).as_posix()
    except ValueError:
        rel = path.as_posix()
    if _skip_content(rel):
        return []
    text = read_text_if_plain(path)
    if text is None:
        return []
    suffix = path.suffix.lower()
    reasons: list[str] = []
    if suffix == ".ipynb":
        reasons.extend(scan_notebook(path, text))
    else:
        reasons.extend(scan_text_markers(text))
        if suffix in {".csv", ".txt"}:
            reasons.extend(scan_delimited_ids(text, ","))
        elif suffix == ".tsv":
            reasons.extend(scan_delimited_ids(text, "\t"))
        elif suffix == ".vcf":
            reasons.extend(scan_vcf_sample_ids(text))
        elif suffix == ".json":
            payload = _loads(text)
            if payload is not None:
                reasons.extend(scan_json_ids(payload))
    return [Finding(rel, reason) for reason in reasons]


def _ignored_paths(root: Path, rels: Sequence[str]) -> set[str]:
    if not rels or not (root / ".git").exists():
        return set()
    result = subprocess.run(
        ["git", "-C", str(root), "check-ignore", "--stdin"],
        input="\n".join(rels) + "\n",
        text=True,
        capture_output=True,
        check=False,
    )
    if result.returncode not in (0, 1):
        return set()
    return {line.strip() for line in result.stdout.splitlines() if line.strip()}


def iter_files(root: Path) -> Iterator[Path]:
    """Yield files under ``root``, skipping dependency and VCS directories."""
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [name for name in dirnames if name not in _SKIP_DIR_NAMES]
        for name in filenames:
            yield Path(dirpath) / name


def scan_tree(root: Path) -> list[Finding]:
    """Scan a working tree. Gitignored paths are skipped."""
    root = root.resolve()
    files = list(iter_files(root))
    rels = [path.relative_to(root).as_posix() for path in files]
    ignored = _ignored_paths(root, rels)
    findings: list[Finding] = []
    for path, rel in zip(files, rels, strict=True):
        if rel in ignored or not path.is_file():
            continue
        findings.extend(scan_file(path, repo_root=root))
    return findings


def _staged_names(root: Path) -> list[str]:
    result = subprocess.run(
        ["git", "-C", str(root), "diff", "--cached", "--name-only", "--diff-filter=ACMR"],
        text=True,
        capture_output=True,
        check=False,
    )
    if result.returncode != 0:
        return []
    return [line.strip() for line in result.stdout.splitlines() if line.strip()]


def scan_staged(root: Path) -> list[Finding]:
    """Scan the git index at ``root``."""
    root = root.resolve()
    findings: list[Finding] = []
    for name in _staged_names(root):
        path = root / name
        if path.is_file():
            findings.extend(scan_file(path, repo_root=root))
    return findings


def _emit(findings: Sequence[Finding]) -> None:
    for finding in findings:
        typer.echo(finding.format())
    if findings:
        raise typer.Exit(code=1)


@app.command("tree")
def tree_command(
    root: Path = typer.Option(Path("."), "--root", exists=True, file_okay=False),
) -> None:
    """Scan a working tree. Gitignored files are skipped."""
    _emit(scan_tree(root))


@app.command("staged")
def staged_command(
    root: Path = typer.Option(Path("."), "--root", exists=True, file_okay=False),
) -> None:
    """Scan staged files."""
    _emit(scan_staged(root))


if __name__ == "__main__":
    app()
