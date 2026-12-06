"""Regression tests for the UKB CI compliance audit script."""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parent.parent
_AUDIT = _REPO_ROOT / "scripts" / "dev" / "ukbb_ci_compliance_audit.sh"


@pytest.mark.skipif(not _AUDIT.is_file(), reason="audit script missing")
def test_ukbb_ci_compliance_audit_passes_on_repo() -> None:
    """Full-tree audit must exit 0 on the current working tree."""
    result = subprocess.run(
        [str(_AUDIT)],
        cwd=_REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + "\n" + result.stderr
    assert "No blocking violations" in result.stdout


@pytest.mark.skipif(not _AUDIT.is_file(), reason="audit script missing")
def test_ukbb_ci_compliance_audit_ignores_label_wrap_slash_fragments(
    tmp_path: Path,
) -> None:
    """Label-wrapping slash strings must not raise a false absolute-path FAIL.

    The historical CI failure matched ``"/\\n"``-style fragments inside
    ``str.replace`` helpers used for figure labels.
    """
    sample = tmp_path / "figure_labels.py"
    sample.write_text(
        'cluster = "A/B"\n'
        'cluster = cluster.replace("/", "/" + "\\n")\n'
        'other = "/\\n"\n'
        'allowed = "/tmp/scratch"\n',
        encoding="utf-8",
    )
    env = os.environ.copy()
    env["REPO_ROOT"] = str(tmp_path)
    result = subprocess.run(
        [str(_AUDIT)],
        cwd=_REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )
    assert result.returncode == 0, result.stdout + "\n" + result.stderr
    assert "disallowed absolute path" not in result.stdout
    assert "No blocking violations" in result.stdout


def test_ukbb_ci_compliance_audit_ignores_gitignored_vcf_and_flags_unignored(
    tmp_path: Path,
) -> None:
    """A gitignored VCF is not a violation. An unignored VCF still fails the audit."""
    subprocess.run(["git", "init"], cwd=tmp_path, check=True, capture_output=True, text=True)
    (tmp_path / ".gitignore").write_text("*.vcf\n", encoding="utf-8")
    ignored = tmp_path / "local_mock.vcf"
    ignored.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")
    env = os.environ.copy()
    env["REPO_ROOT"] = str(tmp_path)
    clean = subprocess.run(
        [str(_AUDIT)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )
    assert clean.returncode == 0, clean.stdout + "\n" + clean.stderr
    assert "local_mock.vcf" not in clean.stdout

    tracked_vcf = tmp_path / "committed.vcf"
    tracked_vcf.write_text("##fileformat=VCFv4.2\n", encoding="utf-8")
    subprocess.run(
        ["git", "add", "-f", "committed.vcf"], cwd=tmp_path, check=True, capture_output=True
    )
    dirty = subprocess.run(
        [str(_AUDIT)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )
    assert dirty.returncode == 1
    assert "committed.vcf" in dirty.stdout


def _audit(root: Path) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    env["REPO_ROOT"] = str(root)
    return subprocess.run(
        [str(_AUDIT)],
        cwd=root,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )


def test_ukbb_ci_compliance_audit_blocks_new_extensions_unless_allowlisted(
    tmp_path: Path,
) -> None:
    """bgen, bim, fam, parquet, rds, rdata, sas7bdat, and dta fail outside the allowlist."""
    subprocess.run(["git", "init"], cwd=tmp_path, check=True, capture_output=True, text=True)
    names = [
        "cohort.bgen",
        "cohort.bim",
        "cohort.fam",
        "cohort.parquet",
        "cohort.rds",
        "cohort.RData",
        "cohort.sas7bdat",
        "cohort.dta",
    ]
    for name in names:
        (tmp_path / name).write_bytes(b"not-a-real-extract")
    blocked = _audit(tmp_path)
    assert blocked.returncode == 1, blocked.stdout + blocked.stderr
    for name in names:
        assert name in blocked.stdout

    allow_dir = tmp_path / "config"
    allow_dir.mkdir()
    (allow_dir / "sensitive_extension_allowlist.txt").write_text(
        "\n".join(names) + "\n",
        encoding="utf-8",
    )
    allowed = _audit(tmp_path)
    assert allowed.returncode == 0, allowed.stdout + allowed.stderr
    assert "No blocking violations" in allowed.stdout


def test_ukbb_ci_compliance_audit_fails_on_participant_column(
    tmp_path: Path,
) -> None:
    subprocess.run(["git", "init"], cwd=tmp_path, check=True, capture_output=True, text=True)
    (tmp_path / "people.csv").write_text(
        "participant_id,age\n" + "7654321" + ",55\n",
        encoding="utf-8",
    )
    result = _audit(tmp_path)
    assert result.returncode == 1, result.stdout + result.stderr
    assert "7-digit id" in result.stdout
