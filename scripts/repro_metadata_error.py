#!/usr/bin/env python3
"""Reproduce the long-read POD5 run-metadata reader mismatch.

Documented failure (docs/notes/pod5_run_info.md, pre-fix intake):
pod5 0.3.x ``Reader`` has no ``run_infos``. Access raises AttributeError.
The old intake path used ``getattr(reader, "run_infos", None)`` and treated
the missing attribute as ``pod5 metadata not scanned`` instead of scanning
``Reader.run_info_table``.

This script prints the exact AttributeError and the first five lines of the
intake reader module, then checks whether current ``_scan_pod5`` still fails
the same way (silent unscanned). Exit 0 only when the documented intake
failure is reproduced; otherwise exit 2 with what happened instead.
"""

from __future__ import annotations

import importlib
import importlib.metadata
import sys
import tempfile
from datetime import UTC, datetime
from pathlib import Path
from uuid import uuid4

REPO_ROOT = Path(__file__).resolve().parents[1]
LEAKCHECK = REPO_ROOT / "src" / "rogen_aging" / "intake" / "leakcheck.py"


def _print_header(path: Path, n: int = 5) -> None:
    lines = path.read_text(encoding="utf-8").splitlines()
    print(f"--- first {n} lines of {path} ---")
    for line in lines[:n]:
        print(line)
    print("--- end header ---")


def _write_synthetic_pod5(path: Path, sample_id: str) -> None:
    import numpy as np
    from pod5 import (
        Calibration,
        EndReason,
        EndReasonEnum,
        Pore,
        Read,
        RunInfo,
        Writer,
    )

    started = datetime(2024, 1, 1, tzinfo=UTC)
    run_info = RunInfo(
        acquisition_id="acq-repro-1",
        acquisition_start_time=started,
        adc_max=2047,
        adc_min=-2048,
        context_tags={},
        experiment_name="repro-metadata-error",
        flow_cell_id="REPROFLOW",
        flow_cell_product_code="FLO-REPRO",
        protocol_name="repro-protocol",
        protocol_run_id="repro-protocol-run",
        protocol_start_time=started,
        sample_id=sample_id,
        sample_rate=4000,
        sequencing_kit="repro-kit",
        sequencer_position="1A",
        sequencer_position_type="MinION",
        software="rogen-aging-repro",
        system_name="repro-host",
        system_type="synthetic",
        tracking_id={"fixture": "repro"},
    )
    with Writer(str(path)) as writer:
        writer.add_read(
            Read(
                read_id=uuid4(),
                pore=Pore(channel=1, well=1, pore_type="synthetic"),
                calibration=Calibration(offset=0.0, scale=1.0),
                read_number=1,
                start_sample=0,
                median_before=0.0,
                end_reason=EndReason(reason=EndReasonEnum.SIGNAL_POSITIVE, forced=False),
                run_info=run_info,
                signal=np.arange(64, dtype=np.int16),
            )
        )


def main() -> int:
    _print_header(LEAKCHECK, 5)

    version = importlib.metadata.version("pod5")
    module = importlib.import_module("pod5")
    reader_cls = getattr(module, "Reader")
    print(f"pod5_version={version}")
    print(f"hasattr(Reader, 'run_infos')={hasattr(reader_cls, 'run_infos')}")
    print(f"hasattr(Reader, 'run_info_table')={hasattr(reader_cls, 'run_info_table')}")

    exact_error: BaseException | None = None
    try:
        _ = reader_cls.run_infos
    except AttributeError as exc:
        exact_error = exc
        print(f"EXACT_ERROR={exc!r}")
        print(f"EXACT_ERROR_STR={exc}")
    else:
        print("STOP: expected AttributeError on Reader.run_infos; attribute exists")
        return 2

    sample_id = "REPRO-SAMPLE-ID"
    with tempfile.TemporaryDirectory(prefix="repro-pod5-") as tmp:
        pod5_path = Path(tmp) / "repro.pod5"
        _write_synthetic_pod5(pod5_path, sample_id)

        # Old intake pattern from docs/notes/pod5_run_info.md
        with reader_cls(str(pod5_path)) as reader:
            run_infos = getattr(reader, "run_infos", None)
            old_behavior = "pod5 metadata not scanned" if run_infos is None else "would_scan"
        print(f"old_getattr_run_infos={run_infos!r}")
        print(f"old_intake_behavior={old_behavior}")

        from rogen_aging.intake.errors import IntakeError
        from rogen_aging.intake.leakcheck import POD5_NOT_SCANNED, _scan_pod5

        try:
            result = _scan_pod5(pod5_path, [sample_id])
        except IntakeError as exc:
            print(f"current__scan_pod5_raised={exc}")
            print(
                "STOP CONDITION: current _scan_pod5 scans run_info_table and "
                "detects the sample id; it does not return "
                f"{POD5_NOT_SCANNED!r}. Documented silent-unscanned failure "
                "is not reproduced."
            )
            print(f"underlying_api_error_still_present={exact_error!r}")
            return 2

        print(f"current__scan_pod5_returned={result!r}")
        if result == POD5_NOT_SCANNED:
            print("REPRODUCED: current intake still reports metadata not scanned")
            return 0

        print(
            "STOP CONDITION: current _scan_pod5 returned "
            f"{result!r} instead of {POD5_NOT_SCANNED!r}; "
            "documented intake failure not reproduced."
        )
        return 2


if __name__ == "__main__":
    sys.exit(main())
