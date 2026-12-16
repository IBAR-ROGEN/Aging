"""Tests for the UK Biobank repository policy scan."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from rogen_aging.privacy.repo_policy import scan_file, scan_tree

_REPO = Path(__file__).resolve().parent.parent
_SECURITY = _REPO / "scripts" / "dev" / "security_check.sh"

_EID = "1234567"
_RAP = "/" + "mnt" + "/" + "project"
_DX = "file-" + ("Ab" * 12)
_FIELD_P = "p21022" + "_i0"
_FIELD_F = "f." + "21022.0.0"


def _reasons(path: Path, root: Path) -> list[str]:
    return [item.reason for item in scan_file(path, repo_root=root)]


def test_repo_policy_scan_is_clean() -> None:
    findings = scan_tree(_REPO)
    assert findings == [], "\n".join(item.format() for item in findings)


def test_seven_digit_eid_column_fails_and_other_ids_do_not(tmp_path: Path) -> None:
    bad = tmp_path / "people.csv"
    bad.write_text("eid,age\n" + _EID + ",40\n", encoding="utf-8")
    assert any("7-digit id" in reason for reason in _reasons(bad, tmp_path))

    synthetic = tmp_path / "synthetic.csv"
    synthetic.write_text(
        "# synthetic: true\neid,age\nSYN_EID_00000001,40\n",
        encoding="utf-8",
    )
    assert _reasons(synthetic, tmp_path) == []

    eight = tmp_path / "eight.csv"
    eight.write_text("participant_id,age\n12345678,40\n", encoding="utf-8")
    assert _reasons(eight, tmp_path) == []

    other_column = tmp_path / "ages.csv"
    other_column.write_text("age,score\n" + _EID + ",1\n", encoding="utf-8")
    assert _reasons(other_column, tmp_path) == []


def test_json_participant_id_and_not_a_float(tmp_path: Path) -> None:
    bad = tmp_path / "row.json"
    bad.write_text(json.dumps({"participant": _EID}), encoding="utf-8")
    assert any("7-digit id" in reason for reason in _reasons(bad, tmp_path))

    ok = tmp_path / "flag.json"
    ok.write_text(json.dumps({"eid": True, "participant": 1.5}), encoding="utf-8")
    assert _reasons(ok, tmp_path) == []


def test_dnanexus_rap_path_and_field_ids_fail(tmp_path: Path) -> None:
    script = tmp_path / "pull.py"
    script.write_text(
        "dx = " + repr(_DX) + "\n"
        "root = " + repr(_RAP) + "\n"
        "cols = [" + repr(_FIELD_P) + ", " + repr(_FIELD_F) + "]\n",
        encoding="utf-8",
    )
    reasons = _reasons(script, tmp_path)
    assert any("DNAnexus" in reason for reason in reasons)
    assert any("UKB-RAP" in reason for reason in reasons)
    assert any("field-id" in reason for reason in reasons)


def test_vcf_sample_id_fails(tmp_path: Path) -> None:
    vcf = tmp_path / "samples.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + _EID
        + "\n",
        encoding="utf-8",
    )
    assert any("VCF header" in reason for reason in _reasons(vcf, tmp_path))


def test_ukb_exploration_notebook_outputs_fail(tmp_path: Path) -> None:
    folder = tmp_path / "notebooks" / "05_ukb_exploration"
    folder.mkdir(parents=True)
    path = folder / "look.ipynb"
    cell = {
        "cell_type": "code",
        "execution_count": 1,
        "metadata": {},
        "source": ["print(1)\n"],
        "outputs": [{"output_type": "stream", "name": "stdout", "text": ["1\n"]}],
    }
    path.write_text(
        json.dumps({"nbformat": 4, "nbformat_minor": 5, "metadata": {}, "cells": [cell]}),
        encoding="utf-8",
    )
    reasons = _reasons(path, tmp_path)
    assert any("05_ukb_exploration" in reason for reason in reasons)


def test_notebook_text_output_referencing_ukb_fails_and_image_bytes_do_not(
    tmp_path: Path,
) -> None:
    mentioned = tmp_path / "mentioned.ipynb"
    word = "UKB"
    mentioned_cell = {
        "cell_type": "code",
        "execution_count": 1,
        "metadata": {},
        "source": ["print('ok')\n"],
        "outputs": [
            {"output_type": "stream", "name": "stdout", "text": ["rows from " + word + "\n"]}
        ],
    }
    mentioned.write_text(
        json.dumps({"nbformat": 4, "nbformat_minor": 5, "metadata": {}, "cells": [mentioned_cell]}),
        encoding="utf-8",
    )
    assert any("references UKB" in reason for reason in _reasons(mentioned, tmp_path))

    image = tmp_path / "image.ipynb"
    image_cell = {
        "cell_type": "code",
        "execution_count": 1,
        "metadata": {},
        "source": ["show()\n"],
        "outputs": [
            {
                "output_type": "display_data",
                "data": {"image/png": "aaaa" + word + "bbbb"},
                "metadata": {},
            }
        ],
    }
    image.write_text(
        json.dumps({"nbformat": 4, "nbformat_minor": 5, "metadata": {}, "cells": [image_cell]}),
        encoding="utf-8",
    )
    assert _reasons(image, tmp_path) == []


def test_docs_directory_is_not_content_scanned(tmp_path: Path) -> None:
    docs = tmp_path / "docs"
    docs.mkdir()
    (docs / "note.md").write_text("see " + _RAP + " and " + _FIELD_P + "\n", encoding="utf-8")
    assert scan_tree(tmp_path) == []


def test_security_check_blocks_staged_eid_column(tmp_path: Path) -> None:
    subprocess.run(["git", "init"], cwd=tmp_path, check=True, capture_output=True)
    (tmp_path / "people.csv").write_text("eid,age\n" + _EID + ",40\n", encoding="utf-8")
    subprocess.run(["git", "add", "people.csv"], cwd=tmp_path, check=True, capture_output=True)
    result = subprocess.run(
        [str(_SECURITY)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 1, result.stdout + result.stderr
    assert "7-digit id" in result.stdout
