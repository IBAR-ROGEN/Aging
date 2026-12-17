"""Synthetic-fixture tests for sequencing intake.

Fixtures are created inside ``tmp_path``. No sequencing data is downloaded.
"""

from __future__ import annotations

import hashlib
import os
import shutil
import stat
import subprocess
from datetime import UTC, datetime
from pathlib import Path
from uuid import uuid4

import pytest
from typer.testing import CliRunner

from rogen_aging.cli.intake import app
from rogen_aging.config import find_repo_root
from rogen_aging.intake import IntakeError, make_key, pseudonym_for, run_intake
from rogen_aging.intake.key import KEY_ENV_VAR
from rogen_aging.intake.rewrite import rewrite_sam_header

_SAMPLE = "SMP-ALPHA-7Q"
_POD5_SAMPLE = "SMP-POD5-SCAN"
_COLUMNS = (
    "original_sample_id",
    "file_name",
    "file_type",
    "checksum_type",
    "checksum",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_manifest(path: Path, rows: list[dict[str, str]]) -> None:
    columns = list(_COLUMNS)
    if any("aliases" in row for row in rows):
        columns.append("aliases")
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(row.get(column, "") for column in columns))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _row(file_name: str, file_type: str, checksum: str) -> dict[str, str]:
    return {
        "original_sample_id": _SAMPLE,
        "file_name": file_name,
        "file_type": file_type,
        "checksum_type": "sha256",
        "checksum": checksum,
    }


def _place_key(path: Path, monkeypatch: pytest.MonkeyPatch) -> bytes:
    make_key(path)
    monkeypatch.setenv(KEY_ENV_VAR, str(path))
    return path.read_bytes()


def test_checksum_mismatch_writes_nothing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A bad checksum stops before any output or linkage file is created."""
    delivery = tmp_path / "delivery"
    delivery.mkdir()
    payload = delivery / "reads.fastq"
    payload.write_text("@READ\nACGT\n+\nFFFF\n", encoding="utf-8")
    manifest = tmp_path / "manifest.tsv"
    _write_manifest(manifest, [_row("reads.fastq", "fastq", "0" * 64)])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    _place_key(tmp_path / "pseudo.key", monkeypatch)

    with pytest.raises(IntakeError, match="checksum mismatch for reads.fastq"):
        run_intake(manifest, delivery, out_dir, custodian)

    assert not out_dir.exists()
    assert not custodian.exists()


def test_key_inside_repo_and_group_readable_key_are_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The key must sit outside the repo and must not be group- or world-readable."""
    repo = find_repo_root()
    forbidden = repo / "intake-test-do-not-commit.key"
    try:
        with pytest.raises(IntakeError, match="repository"):
            make_key(forbidden)
        assert not forbidden.exists()
    finally:
        if forbidden.exists():
            forbidden.unlink()

    delivery = tmp_path / "delivery"
    delivery.mkdir()
    payload = delivery / "reads.fastq"
    payload.write_text("@READ\nACGT\n+\nFFFF\n", encoding="utf-8")
    manifest = tmp_path / "manifest.tsv"
    _write_manifest(manifest, [_row("reads.fastq", "fastq", _sha256(payload))])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"

    monkeypatch.setenv(KEY_ENV_VAR, str(repo / "pyproject.toml"))
    with pytest.raises(IntakeError, match="repository"):
        run_intake(manifest, delivery, out_dir, custodian)
    assert not out_dir.exists()

    world_readable = tmp_path / "world.key"
    world_readable.write_bytes(b"k" * 32)
    world_readable.chmod(0o644)
    assert stat.S_IMODE(world_readable.stat().st_mode) & (stat.S_IRGRP | stat.S_IROTH)
    monkeypatch.setenv(KEY_ENV_VAR, str(world_readable))
    with pytest.raises(IntakeError, match="readable by group or others"):
        run_intake(manifest, delivery, out_dir, custodian)
    assert not out_dir.exists()
    assert not (custodian / "linkage.tsv").exists()


def test_pseudonym_is_stable_for_one_key_and_changes_with_the_key() -> None:
    """Same key and id always match; a different key does not."""
    first = b"a" * 32
    second = b"b" * 32
    again = pseudonym_for(first, _SAMPLE)
    assert again == pseudonym_for(first, _SAMPLE)
    assert again != pseudonym_for(second, _SAMPLE)
    assert again.startswith("RO-")
    assert len(again) == 15


def test_fastq_read_header_with_original_id_fails_leak_check(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """FASTQ is not rewritten; an original id in a read header deletes the output."""
    delivery = tmp_path / "delivery"
    delivery.mkdir()
    payload = delivery / "reads.fastq"
    payload.write_text(f"@{_SAMPLE}\nACGT\n+\nFFFF\n", encoding="utf-8")
    manifest = tmp_path / "manifest.tsv"
    _write_manifest(manifest, [_row("reads.fastq", "fastq", _sha256(payload))])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    _place_key(tmp_path / "pseudo.key", monkeypatch)

    with pytest.raises(IntakeError, match="FASTQ read header"):
        run_intake(manifest, delivery, out_dir, custodian)

    assert not out_dir.exists()
    assert not (custodian / "linkage.tsv").exists()


def test_vcf_sample_header_is_rewritten_and_report_has_no_original_id(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The VCF sample column becomes the pseudonym, and the report omits the original id."""
    delivery = tmp_path / "delivery"
    delivery.mkdir()
    payload = delivery / "calls.vcf"
    payload.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "##source=synthetic-fixture",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + _SAMPLE,
                "chr1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t0/1",
                "",
            ]
        ),
        encoding="utf-8",
    )
    manifest = tmp_path / "manifest.tsv"
    _write_manifest(manifest, [_row("calls.vcf", "vcf", _sha256(payload))])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    key = _place_key(tmp_path / "pseudo.key", monkeypatch)

    run_intake(manifest, delivery, out_dir, custodian)

    pseudonym = pseudonym_for(key, _SAMPLE)
    rewritten = (out_dir / f"{pseudonym}.vcf").read_text(encoding="utf-8")
    chrom_line = next(line for line in rewritten.splitlines() if line.startswith("#CHROM"))
    assert chrom_line.split("\t")[-1] == pseudonym
    assert _SAMPLE not in rewritten
    report = (out_dir / "intake_report.json").read_text(encoding="utf-8")
    assert _SAMPLE.lower() not in report.lower()
    linkage = (custodian / "linkage.tsv").read_text(encoding="utf-8")
    assert f"{_SAMPLE}\t{pseudonym}" in linkage


def test_bam_read_group_rewrite(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Rewrite @RG when samtools is available; otherwise skip."""
    if shutil.which("samtools") is None:
        pytest.skip("samtools is not installed")

    delivery = tmp_path / "delivery"
    delivery.mkdir()
    sam = delivery / "reads.sam"
    sam.write_text(
        "\n".join(
            [
                "@HD\tVN:1.6\tSO:unsorted",
                "@SQ\tSN:chr1\tLN:1000",
                f"@RG\tID:{_SAMPLE}\tSM:{_SAMPLE}\tLB:{_SAMPLE}",
                f"@PG\tID:bwa\tPN:bwa\tCL:bwa mem ref {_SAMPLE}.fastq",
                f"r1\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tF\tRG:Z:{_SAMPLE}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    bam = delivery / "reads.bam"
    built = shutil.which("samtools")
    assert built is not None
    proc = subprocess.run(
        [built, "view", "-b", "-o", str(bam), str(sam)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    manifest = tmp_path / "manifest.tsv"
    _write_manifest(manifest, [_row("reads.bam", "bam", _sha256(bam))])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    key = _place_key(tmp_path / "pseudo.key", monkeypatch)

    run_intake(manifest, delivery, out_dir, custodian)

    pseudonym = pseudonym_for(key, _SAMPLE)
    header = subprocess.run(
        [built, "view", "-H", str(out_dir / f"{pseudonym}.bam")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert header.returncode == 0, header.stderr
    assert _SAMPLE not in header.stdout
    assert f"SM:{pseudonym}" in header.stdout
    report = (out_dir / "intake_report.json").read_text(encoding="utf-8")
    assert _SAMPLE.lower() not in report.lower()


def test_pod5_without_package_is_not_described_as_clean(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A renamed POD5 file is not called clean when its metadata was not scanned."""
    import importlib.util

    if importlib.util.find_spec("pod5") is not None:
        pytest.skip("pod5 is installed; this fixture only covers the unscanned path")
    delivery = tmp_path / "delivery"
    delivery.mkdir()
    payload = delivery / "reads.pod5"
    payload.write_bytes(b"POD5-fixture-not-a-real-file")
    manifest = tmp_path / "manifest.tsv"
    _write_manifest(manifest, [_row("reads.pod5", "pod5", _sha256(payload))])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    _place_key(tmp_path / "pseudo.key", monkeypatch)

    run_intake(manifest, delivery, out_dir, custodian)

    report = (out_dir / "intake_report.json").read_text(encoding="utf-8")
    assert "pod5 metadata not scanned" in report
    assert "clean" not in report.lower()
    assert _SAMPLE.lower() not in report.lower()


def _write_synthetic_two_read_pod5(path: Path, sample_id: str) -> None:
    """Write a tiny synthetic two-read POD5 whose RunInfo.sample_id is ``sample_id``.

    Labelled synthetic: generated in-process for tests only. Not real sequencing.
    """
    import numpy as np
    from pod5 import (
        Calibration,
        EndReason,
        EndReasonEnum,
        Pore,
        Read,
        Reader,
        RunInfo,
        Writer,
    )

    if not hasattr(Reader, "run_info_table"):
        raise AssertionError(
            "installed pod5 Reader has no run_info_table " "(required for POD5 metadata scanning)"
        )

    started = datetime(2024, 1, 1, tzinfo=UTC)
    run_info = RunInfo(
        acquisition_id="acq-synthetic-1",
        acquisition_start_time=started,
        adc_max=2047,
        adc_min=-2048,
        context_tags={},
        experiment_name="synthetic-intake-test",
        flow_cell_id="SYNTHFLOW",
        flow_cell_product_code="FLO-SYNTH",
        protocol_name="synthetic-protocol",
        protocol_run_id="synthetic-protocol-run",
        protocol_start_time=started,
        sample_id=sample_id,
        sample_rate=4000,
        sequencing_kit="synthetic-kit",
        sequencer_position="1A",
        sequencer_position_type="MinION",
        software="rogen-aging-synthetic-test",
        system_name="synthetic-host",
        system_type="synthetic",
        tracking_id={"fixture": "synthetic"},
    )
    pore = Pore(channel=1, well=1, pore_type="synthetic")
    calibration = Calibration(offset=0.0, scale=1.0)
    end_reason = EndReason(reason=EndReasonEnum.SIGNAL_POSITIVE, forced=False)
    signal = np.arange(64, dtype=np.int16)
    with Writer(str(path)) as writer:
        for index in range(2):
            writer.add_read(
                Read(
                    read_id=uuid4(),
                    pore=pore,
                    calibration=calibration,
                    read_number=index + 1,
                    start_sample=index * 64,
                    median_before=0.0,
                    end_reason=end_reason,
                    run_info=run_info,
                    signal=signal,
                )
            )


def test_pod5_with_package_scans_run_metadata(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With ``pod5`` installed, run metadata is searched for the manifest sample id.

    Uses a tiny synthetic POD5. Intake either scrubbing the id out of run info
    (leak check passes) or stopping with a clear POD5 leak error is acceptable.
    Remaining on the unscanned path is not.
    """
    pod5 = pytest.importorskip("pod5")
    from pod5 import Reader

    if not hasattr(Reader, "run_info_table"):
        raise AssertionError(
            f"installed pod5 Reader has no run_info_table "
            f"(version={getattr(pod5, '__version__', 'unknown')})"
        )

    delivery = tmp_path / "delivery"
    delivery.mkdir()
    payload = delivery / "synthetic_reads.pod5"
    try:
        _write_synthetic_two_read_pod5(payload, _POD5_SAMPLE)
    except Exception as exc:  # noqa: BLE001 — skip only when Writer cannot build a real file
        pytest.skip(f"pod5 cannot write a synthetic POD5 fixture: {exc}")

    with Reader(str(payload)) as reader:
        table = reader.run_info_table.read_all()
        assert "sample_id" in table.column_names
        assert table.column("sample_id").to_pylist() == [_POD5_SAMPLE]
        samples = {record.run_info.sample_id for record in reader.reads()}
    assert samples == {_POD5_SAMPLE}

    manifest = tmp_path / "manifest.tsv"
    row = _row("synthetic_reads.pod5", "pod5", _sha256(payload))
    row["original_sample_id"] = _POD5_SAMPLE
    _write_manifest(manifest, [row])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    _place_key(tmp_path / "pseudo.key", monkeypatch)

    try:
        run_intake(manifest, delivery, out_dir, custodian)
    except IntakeError as exc:
        message = str(exc)
        assert "POD5 run metadata" in message
        assert "pod5 metadata not scanned" not in message
        assert not out_dir.exists()
        assert not (custodian / "linkage.tsv").exists()
        return

    report = (out_dir / "intake_report.json").read_text(encoding="utf-8")
    assert "pod5 metadata not scanned" not in report
    assert "scanned" in report
    assert _POD5_SAMPLE.lower() not in report.lower()
    published = next(out_dir.glob("*.pod5"))
    with Reader(str(published)) as reader:
        published_samples = {record.run_info.sample_id for record in reader.reads()}
    assert _POD5_SAMPLE not in published_samples


def test_alias_in_fastq_header_fails_leak_check(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An alias that is not the primary id is still a leak."""
    delivery = tmp_path / "delivery"
    delivery.mkdir()
    payload = delivery / "reads.fastq"
    payload.write_text("@NA24385\nACGT\n+\nFFFF\n", encoding="utf-8")
    manifest = tmp_path / "manifest.tsv"
    row = _row("reads.fastq", "fastq", _sha256(payload))
    row["original_sample_id"] = "HG002"
    row["aliases"] = "NA24385,GM24385"
    _write_manifest(manifest, [row])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    _place_key(tmp_path / "pseudo.key", monkeypatch)

    with pytest.raises(IntakeError, match="FASTQ read header"):
        run_intake(manifest, delivery, out_dir, custodian)

    assert not out_dir.exists()
    assert not (custodian / "linkage.tsv").exists()


def test_rg_sm_alias_is_rewritten_in_the_header() -> None:
    """@RG SM may be an alias. That string leaves the header, and so does a @PG path."""
    header = "\n".join(
        [
            "@HD\tVN:1.6\tSO:unsorted",
            "@SQ\tSN:chr20\tLN:64444167",
            "@RG\tID:HG002\tSM:NA24385\tLB:GM24385",
            "@PG\tID:novoalign\tPN:novoalign\tCL:novoalign -d ref NA24385_R1.fastq",
            "",
        ]
    )
    rewritten = rewrite_sam_header(header, ("HG002", "NA24385", "GM24385"), "RO-0123456789ab")
    assert "NA24385" not in rewritten
    assert "GM24385" not in rewritten
    assert "HG002" not in rewritten
    assert "SM:RO-0123456789ab" in rewritten
    assert "@PG" not in rewritten


def test_bam_read_group_sm_alias_is_rewritten(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Intake removes an alias stored in @RG SM when samtools can rewrite the BAM."""
    if shutil.which("samtools") is None:
        pytest.skip("samtools is not installed")

    delivery = tmp_path / "delivery"
    delivery.mkdir()
    sam = delivery / "reads.sam"
    sam.write_text(
        "\n".join(
            [
                "@HD\tVN:1.6\tSO:unsorted",
                "@SQ\tSN:chr20\tLN:64444167",
                "@RG\tID:HG002\tSM:NA24385\tLB:GM24385",
                "@PG\tID:novoalign\tPN:novoalign\tCL:novoalign -d ref NA24385.fastq",
                "r1\t0\tchr20\t1\t60\t1M\t*\t0\t0\tA\tF\tRG:Z:HG002",
                "",
            ]
        ),
        encoding="utf-8",
    )
    bam = delivery / "reads.bam"
    built = shutil.which("samtools")
    assert built is not None
    proc = subprocess.run(
        [built, "view", "-b", "-o", str(bam), str(sam)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    manifest = tmp_path / "manifest.tsv"
    row = _row("reads.bam", "bam", _sha256(bam))
    row["original_sample_id"] = "HG002"
    row["aliases"] = "NA24385,GM24385"
    _write_manifest(manifest, [row])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    key = _place_key(tmp_path / "pseudo.key", monkeypatch)

    run_intake(manifest, delivery, out_dir, custodian)

    pseudonym = pseudonym_for(key, "HG002")
    header = subprocess.run(
        [built, "view", "-H", str(out_dir / f"{pseudonym}.bam")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert header.returncode == 0, header.stderr
    assert "NA24385" not in header.stdout
    assert "GM24385" not in header.stdout
    assert "HG002" not in header.stdout
    assert f"SM:{pseudonym}" in header.stdout


def test_make_key_cli_does_not_print_the_key(tmp_path: Path) -> None:
    """``rogen-intake make-key`` writes 32 bytes and does not echo them."""
    dest = tmp_path / "cohort.key"
    result = CliRunner().invoke(app, ["make-key", "--out", str(dest)])
    assert result.exit_code == 0, result.output
    key = dest.read_bytes()
    assert len(key) == 32
    assert stat.S_IMODE(dest.stat().st_mode) == 0o600
    assert key.hex() not in result.output


def test_unexpected_manifest_file_types_are_rejected(tmp_path: Path) -> None:
    """Manifest file_type must stay inside fastq|bam|cram|vcf|pod5."""
    from rogen_aging.intake.manifest import load_manifest

    for unexpected in ("bed", "bedmethyl", "csv", "fastq.gz", "exe", "hdf5", "txt"):
        manifest = tmp_path / f"bad_{unexpected}.tsv"
        _write_manifest(
            manifest,
            [
                {
                    "original_sample_id": _SAMPLE,
                    "file_name": f"payload.{unexpected}",
                    "file_type": unexpected,
                    "checksum_type": "sha256",
                    "checksum": "0" * 64,
                }
            ],
        )
        with pytest.raises(IntakeError, match="file_type"):
            load_manifest(manifest)


def test_unexpected_file_type_stops_before_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An unexpected type in the manifest writes nothing under out_dir or custodian."""
    delivery = tmp_path / "delivery"
    delivery.mkdir()
    payload = delivery / "sites.bed"
    payload.write_text("chr1\t0\t1\n", encoding="utf-8")
    manifest = tmp_path / "manifest.tsv"
    _write_manifest(manifest, [_row("sites.bed", "bed", _sha256(payload))])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    _place_key(tmp_path / "pseudo.key", monkeypatch)

    with pytest.raises(IntakeError, match="file_type"):
        run_intake(manifest, delivery, out_dir, custodian)

    assert not out_dir.exists()
    assert not custodian.exists()


def test_oversized_allowed_fastq_is_still_accepted(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Intake has no delivery size gate; a large allowed FASTQ still publishes.

    Accept rules unchanged: file_type fastq remains allowed regardless of byte
    size. This test locks that behavior so a future size limit is an explicit
    accept-rule change, not an accidental side effect.
    """
    delivery = tmp_path / "delivery"
    delivery.mkdir()
    payload = delivery / "reads.fastq"
    # ~2 MiB of synthetic reads with no original sample id in headers.
    read = "@read_{i}\nACGTACGTACGTACGT\n+\nFFFFFFFFFFFFFFFF\n"
    chunk = "".join(read.format(i=i) for i in range(1024))
    target_bytes = 2 * 1024 * 1024
    repeats = (target_bytes // len(chunk.encode("utf-8"))) + 1
    payload.write_text(chunk * repeats, encoding="utf-8")
    assert payload.stat().st_size >= target_bytes

    manifest = tmp_path / "manifest.tsv"
    _write_manifest(manifest, [_row("reads.fastq", "fastq", _sha256(payload))])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    key = _place_key(tmp_path / "pseudo.key", monkeypatch)

    run_intake(manifest, delivery, out_dir, custodian)

    pseudonym = pseudonym_for(key, _SAMPLE)
    published = out_dir / f"{pseudonym}.fastq"
    assert published.is_file()
    assert published.stat().st_size == payload.stat().st_size
    assert (custodian / "linkage.tsv").is_file()


def _hide_samtools(monkeypatch: pytest.MonkeyPatch) -> None:
    """Force the pysam BAM rewrite path even when samtools is on PATH."""
    real_which = shutil.which

    def _which(cmd: str, mode: int = os.F_OK, path: str | None = None) -> str | None:
        if cmd == "samtools":
            return None
        return real_which(cmd, mode=mode, path=path)

    monkeypatch.setattr(shutil, "which", _which)


def _write_synthetic_bam_with_rg(
    path: Path,
    *,
    rg_id: str,
    sm: str,
    lb: str,
    contig: str = "chr1",
) -> None:
    """Write a tiny labelled-synthetic BAM via pysam (not real sequencing)."""
    pysam = pytest.importorskip("pysam")
    header = {
        "HD": {"VN": "1.6", "SO": "unsorted"},
        "SQ": [{"SN": contig, "LN": 1000}],
        "RG": [{"ID": rg_id, "SM": sm, "LB": lb}],
        "PG": [{"ID": "bwa", "PN": "bwa", "CL": f"bwa mem ref {sm}.fastq"}],
    }
    with pysam.AlignmentFile(str(path), "wb", header=header) as outbound:
        read = pysam.AlignedSegment()
        read.query_name = "r1"
        read.query_sequence = "A"
        read.flag = 0
        read.reference_id = 0
        read.reference_start = 0
        read.mapping_quality = 60
        read.cigar = ((0, 1),)
        read.query_qualities = pysam.qualitystring_to_array("F")
        read.set_tag("RG", rg_id, value_type="Z")
        outbound.write(read)


def test_bam_read_group_rewrite_via_pysam(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Same RG rewrite logic as the samtools skip test, using pysam + synthetic BAM."""
    _hide_samtools(monkeypatch)
    delivery = tmp_path / "delivery"
    delivery.mkdir()
    bam = delivery / "reads.bam"
    _write_synthetic_bam_with_rg(bam, rg_id=_SAMPLE, sm=_SAMPLE, lb=_SAMPLE)
    manifest = tmp_path / "manifest.tsv"
    _write_manifest(manifest, [_row("reads.bam", "bam", _sha256(bam))])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    key = _place_key(tmp_path / "pseudo.key", monkeypatch)

    run_intake(manifest, delivery, out_dir, custodian)

    pysam = pytest.importorskip("pysam")
    pseudonym = pseudonym_for(key, _SAMPLE)
    published = out_dir / f"{pseudonym}.bam"
    assert published.is_file()
    with pysam.AlignmentFile(str(published), "rb") as handle:
        header_text = str(handle.header)
        assert _SAMPLE not in header_text
        assert f"SM:{pseudonym}" in header_text
        records = list(handle.fetch(until_eof=True))
    assert len(records) == 1
    assert records[0].get_tag("RG") == pseudonym
    report = (out_dir / "intake_report.json").read_text(encoding="utf-8")
    assert _SAMPLE.lower() not in report.lower()


def test_bam_read_group_sm_alias_is_rewritten_via_pysam(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Alias SM values are scrubbed on the pysam path (mirrors samtools skip test)."""
    _hide_samtools(monkeypatch)
    delivery = tmp_path / "delivery"
    delivery.mkdir()
    bam = delivery / "reads.bam"
    _write_synthetic_bam_with_rg(bam, rg_id="HG002", sm="NA24385", lb="GM24385", contig="chr20")
    manifest = tmp_path / "manifest.tsv"
    row = _row("reads.bam", "bam", _sha256(bam))
    row["original_sample_id"] = "HG002"
    row["aliases"] = "NA24385,GM24385"
    _write_manifest(manifest, [row])
    out_dir = tmp_path / "out"
    custodian = tmp_path / "custodian"
    key = _place_key(tmp_path / "pseudo.key", monkeypatch)

    run_intake(manifest, delivery, out_dir, custodian)

    pysam = pytest.importorskip("pysam")
    pseudonym = pseudonym_for(key, "HG002")
    with pysam.AlignmentFile(str(out_dir / f"{pseudonym}.bam"), "rb") as handle:
        header_text = str(handle.header)
        assert "NA24385" not in header_text
        assert "GM24385" not in header_text
        assert "HG002" not in header_text
        assert f"SM:{pseudonym}" in header_text
        records = list(handle.fetch(until_eof=True))
    assert records[0].get_tag("RG") == pseudonym
