# January plan (ordered open items)

English plan from overnight open items. Fixed order. No schedule estimates.

## 1. Allele-direction curation (with X1 packets)

- **Blocker:** Curation alleles / comparison / source_pmid still empty; strand for A/T and C/G must not be inferred from letters; allele/direction only from original publications.
- **Input needed:** Human reading of `outputs/allele_direction_packets/<rsid>.md` candidates; publications that state the longevity-associated allele explicitly.
- **Acceptance test:** `data/curation/longevity_allele_direction.csv` has non-empty `longevity_associated_allele`, `comparison`, and `source_pmid` for rows that humans completed; `uv run python scripts/curation/validate_longevity_allele_direction.py` passes for those rows without inventing values; palindromes flagged `needs_human_strand_check` in the packet index are resolved only from paper strand/context.
- **Existing files:** `docs/allele_direction_packets_README.md`; `scripts/curation/build_allele_direction_packets.py`; `outputs/allele_direction_packets/index.csv` (gitignored); `data/curation/longevity_allele_direction.csv`; `docs/PENDING_ALLELES.md`; `docs/allele_direction_status.md`; `docs/overnight_stops/T6_STOP.md`.

## 2. eQTL run / reporting

- **Blocker:** None for the December live run on this branch (V5 DONE). Remaining work is reporting hygiene and any follow-up on the three manual-resolution / strand-ambiguous variants — not re-tuning thresholds.
- **Input needed:** Keep using panel + locked brain+blood GTEx-ge list; resume from disk cache if re-run.
- **Acceptance test:** `processed + manual + failed == 47`; three counts printed; `docs/eqtl_run_summary.md` matches `outputs/eqtl_run_manifest.json`; outputs stay uncommitted.
- **Existing files:** `scripts/eqtl/run_december_eqtl.py`; `docs/eqtl_run_summary.md`; `outputs/eqtl_run_manifest.json` (gitignored); `docs/eqtl_client_comparison.md`; `src/rogen_aging/eqtl/`.

## 3. mtDNA concordance (samples + NUMT)

- **Blocker:** No ≥10-row public `data/external/mtdna_validation_samples.csv`; NUMT mask `data/external/mtdna/numt_mask.bed` absent; MitoCarta workbook not readable with lockfile openpyxl (`.xls` needs xlrd — not installed).
- **Input needed:** Public sample table meeting U8 schema; NUMT BED; readable Human MitoCarta3.0 (or approved reader addition later).
- **Acceptance test:** `uv run validate_mtdna_samples` accepts the table; concordance path runs with NUMT flagging; chrM length checks stay tied to `.fai` evidence.
- **Existing files:** `src/rogen_aging/mtdna/`; `docs/mtdna_validation_samples_REQUEST.md`; `docs/mtdna_column_mapping.md`; `config/mtdna_calling.yaml`; `scripts/mtdna/extract_and_call_mtdna.py`; `docs/overnight_stops/X3_STOP.md`; `docs/mitocarta_input.md`.

## 4. Clock validation (X4 inputs)

- **Blocker:** In this worktree, Zhou manifest path and `data/methylation/HM450_probe_annotation.csv` are missing; `pyaging_data/` empty; fallback `models/methylation_clock_v1.joblib` absent here (present in original checkout only).
- **Input needed:** Zhou HM450 hg38 manifest at the script default (or explicit CLI path); probe annotation if evaluate script path is used; optional pyaging Hub fetch for `horvath2013` / `hannum` into the documented cache location.
- **Acceptance test:** Clock evaluation / ONT-vs-bisulfite scripts find required inputs; model remains `sklearn.pipeline.Pipeline` ending in `ElasticNetCV` with 8000 features for the Hannum retrain artifact; no threshold retuning.
- **Existing files:** `docs/clock_inputs_audit.md`; `models/gse40279_hannum450k_elasticnet.joblib`; `scripts/clock/evaluate_methylation_clock.py`; `scripts/clock/ont_vs_bisulfite_genomewide.py`; `analysis/dryrun/hg002_ont_methylation_metrics.json`.

## 5. UKB protocols

- **Blocker:** Stage 1 dictionary verification and Stage 2 RAP analysis are out of scope overnight; cost estimate file missing; many access/analysis details marked `NOT IN CHECKLIST`.
- **Input needed:** RAP data-dictionary confirmation for every `TO VERIFY` field; restored `outputs/ukb_cost_estimate.md` if cost ceilings are required; AMS process outside this repo.
- **Acceptance test:** Checklist items remain mapped in `docs/ukb_protocol_gap_review.md`; no invented field ids; local compliance scripts still exit 0; no participant-level UKB data in git.
- **Existing files:** `docs/UKB_POLICY_CHECKLIST.md`; `docs/ukb_protocol_gap_review.md`; protocols on `origin/docs/ukb-rap-protocols` @ `9833998` (`UKB_ANALYSIS_PROTOCOL.md`, `UKB_RAP_ACCESS_PROTOCOL.md`, `UKB_COST_LOG_PROTOCOL.md`).

## 6. Extraction benchmark (needs item 1)

- **Blocker:** Depends on allele-direction decisions from item 1; no benchmark script was added on this overnight branch.
- **Input needed:** Filled curation rows (or an agreed gold subset) plus whatever extraction tool/script the project adopts later without weakening tests.
- **Acceptance test:** Benchmark compares extracted allele/direction/PMID against human-curated worksheet cells; reports real counts; does not auto-fill curation.
- **Existing files:** Packet index and per-rsID markdown under `outputs/allele_direction_packets/`; empty curation worksheet; prior note that `benchmark_llm_extraction.py` was not found on this branch (`docs/where_is_what.md`).
