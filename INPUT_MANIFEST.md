# INPUT_MANIFEST

Inventory of this checkout on 2026-12-16, before this file was rewritten. No code or data files were modified to produce it. `uv run pytest --collect-only -q` was the only test command, and it did not run tests.

Sequencing and methylation-call files were not opened. For those, this file records names and sizes only. Table shapes below are header plus row count. Cell values were not copied, except threshold numbers in `config/mtdna_calling.yaml` and `min_depth` in the chr20 metrics JSON.

## 1. Git

Current branch: `docs/ukb-policy-alignment` (tracks `origin/docs/ukb-policy-alignment`).

`git status` before this write: **modified 0, untracked 0**.

Local branches:

- `backup-before-rewrite`
- `backup/fork-main-15`
- `chore/repo-public-hygiene`
- `chore/ruff-unify-tooling`
- `chore/sept-followup-to-main`
- `docs/ukb-policy-alignment` (current)
- `feature/july-clock-console-entries`
- `feature/sept-secure-pipeline`
- `feature/synthetic-methylation-preflight`
- `fix/ci-omitted-tests-mypy`
- `fix/ensembl-clock-eval-dedup`
- `main`
- `merge/upstream-into-fork` (checked out in another worktree)

Remote-tracking branches: `fork/main`, `fork/backup/fork-main-15`, `fork/merge/upstream-into-fork`; `origin/main`, `origin/chore/repo-public-hygiene`, `origin/chore/ruff-unify-tooling`, `origin/chore/sept-followup-to-main`, `origin/docs/ukb-policy-alignment`, `origin/feature/july-clock-console-entries`, `origin/feature/sept-secure-pipeline`, `origin/feature/synthetic-methylation-preflight`, `origin/fix/ci-omitted-tests-mypy`, `origin/fix/ensembl-clock-eval-dedup`. `fork/HEAD` points at `fork/main`. `origin/HEAD` points at `origin/main`.

## 2. Scripts

One line per file is the module docstring (or the cited function), not a paraphrase. Last-modified times are local filesystem mtimes.

| Category | Path | Last modified | What the code says |
|---|---|---|---|
| mtDNA variant calling; NUMT flagging | `scripts/mtdna/extract_and_call_mtdna.py` | 2026-11-24 11:13:56 EET | "Extract chrM reads, call with Mutect2 mitochondria mode, HaploGrep 3." NUMT handling is in this file (`load_numt_intervals`, `overlaps_numt`). There is no separate NUMT script. |
| mtDNA copy number | `scripts/mtdna/estimate_mtdna_copy_number.py` | 2026-11-24 11:13:36 EET | "Estimate relative mtDNA copy number from BAM depth via ``samtools coverage``." |
| Long-read methylation merging; long-read vs bisulfite | `scripts/clock/ont_clock_site_coverage.py` | 2026-10-28 14:26:18 EET | "ONT versus bisulfite methylation at covered chr20 clock CpGs." `merge_bismark_cpg_strands` merges Bismark strands. `sum_haplotype_bedmethyl` sums modkit counts across haplotype bedMethyl tables. |
| Long-read vs bisulfite; Bismark strand merge | `scripts/clock/ont_vs_bisulfite_genomewide.py` | 2026-11-24 14:28:22 EET | "Genome-wide ONT versus bisulfite agreement for the public HG002 / GM24385 sample." |
| eQTL Catalogue querying | `scripts/eqtl/query_eqtl_catalogue.py` | 2026-11-24 14:28:34 EET | "Query eQTL Catalogue sumstats via tabix (HTTPS), one region per panel variant × dataset." |
| eQTL Catalogue querying | `scripts/eqtl/map_qts_to_qtd.py` | 2026-11-24 14:28:22 EET | "Map locked QTD dataset IDs to QTS study folders via eQTL Catalogue HTTPS listings." |
| Effect-direction worksheet generation | `scripts/curation/make_curation_worksheet.py` | 2026-11-24 11:00:33 EET | "Build an empty longevity-allele curation worksheet for the 47-variant panel." |
| Effect-direction worksheet validation | `scripts/curation/validate_longevity_allele_direction.py` | 2026-11-24 11:00:42 EET | "Validate ``longevity_allele_direction.csv`` completeness for the 47-panel." |
| Mito-nuclear gene overlap | `scripts/mito/mitocarta_panel_overlap.py` | 2026-11-24 11:17:30 EET | "Panel gene overlap with Broad Human MitoCarta3.0 (descriptive only)." |
| Secure data intake | `src/rogen_aging/cli/intake.py` | 2026-09-27 11:47:27 EEST | "Checksum, pseudonymize, and leak-check a sequencing delivery." |
| Secure data intake | `src/rogen_aging/intake/run.py` | 2026-09-27 11:47:27 EEST | "Run checksum verification, pseudonymization, and the leak check." |
| Secure data intake | `src/rogen_aging/intake/manifest.py` | 2026-09-27 11:47:27 EEST | "Delivery manifest parsing and checksum verification." |
| Secure data intake | `src/rogen_aging/intake/rewrite.py` | 2026-10-28 10:50:51 EET | "Rewrite delivery files so output names and headers use pseudonyms." |
| Secure data intake; long-read run metadata | `src/rogen_aging/intake/leakcheck.py` | 2026-11-24 12:08:24 EET | "Search pseudonymized outputs for original sample identifiers." `_scan_pod5` reads `Reader.run_info_table`. |
| Secure data intake | `src/rogen_aging/intake/key.py` | 2026-09-27 10:24:38 EEST | "Pseudonym key loading and creation." |
| Secure data intake | `src/rogen_aging/intake/pseudonym.py` | 2026-09-27 10:24:19 EEST | "HMAC-SHA256 pseudonyms for original sample identifiers." |
| Secure data intake | `src/rogen_aging/intake/report.py` | 2026-09-27 10:27:57 EEST | "Intake report and custodian linkage table." |
| Secure data intake | `src/rogen_aging/intake/paths.py` | 2026-09-27 10:24:17 EEST | "Path checks that keep keys and linkage outside the repository." |
| Secure data intake | `src/rogen_aging/intake/__init__.py` | 2026-09-27 10:25:29 EEST | "Privacy-first sequencing intake." |
| Secure data intake | `src/rogen_aging/intake/errors.py` | 2026-09-27 10:24:15 EEST | "Errors for the sequencing intake layer." |

Checked and not in the querying category: `scripts/eqtl/verify_local_eqtl_tables.py` (mtime 2026-11-24 14:28:22 EET) says "Verify local eQTL Catalogue tables and re-run integrated evidence off-tree" and, at line 12, "Does not query the eQTL Catalogue."

`scripts/clock/pool_wf_mods_bedmethyl.py` is not in the tree. `scripts/clock/__pycache__/pool_wf_mods_bedmethyl.cpython-310.pyc` is present (6,054 bytes). It was not decompiled.

Intake has no default delivery manifest. `src/rogen_aging/cli/intake.py` lines 24–32 require `--manifest`. Calling the CLI also calls `load_cli_config` (line 54), which loads `config/default.yaml` (`src/rogen_aging/config/loader.py` line 137). The intake functions do not open the data paths written inside that YAML.

## 3. Inputs these scripts name

| Category | Where it is set | On disk |
|---|---|---|
| Variant panel | `data/processed/variants_47_input_v2.csv` in the curation, eQTL query, and MitoCarta scripts | yes |
| Curation worksheet | `data/curation/longevity_allele_direction.csv` | yes |
| Coverage threshold | `analysis/dryrun/hg002_ont_methylation_metrics.json` (`min_depth` on each `levels` entry) | yes |
| Depth and allele-frequency thresholds | `config/mtdna_calling.yaml` `thresholds.min_depth`, `thresholds.min_vaf` | yes |
| Chromosome-order file | no path in these scripts. Copy number uses a hardcoded `chr1`…`chr22` tuple | no file |
| Probe-to-CpG annotation read by the ONT scripts | `data/dryrun/reference/HM450.hg38.manifest.tsv.gz` | yes |
| Probe annotation path in `config/default.yaml` | `data/methylation/HM450_probe_annotation.csv` | no |
| Clock model read by the genome-wide comparison | `models/gse40279_hannum450k_elasticnet.joblib` | yes |
| pyaging clocks `horvath2013` and `hannum` | loaded into `pyaging_data` by name, not by a repo-relative file path | directory exists and is empty |

## 4. Tests

`uv run pytest --collect-only -q` collected **247** tests (exit code 0, 4.63s). Tests were not run. Collection printed two Click deprecation warnings from Typer.

## 5. EXISTS

Shape is rows × columns for tables whose headers were read. "Not opened" means the file bytes were not read.

| Path | Shape | Contents |
|---|---|---|
| `data/processed/variants_47_input_v2.csv` | 4,519 bytes; 47 × 9 | Variant panel. Columns: `chrom`, `pos`, `ref`, `alt`, `rsid`, `gene_symbol`, `alt_source`, `alt_evidence`, `alt_status`. Read by `make_curation_worksheet.py:29`, `validate_longevity_allele_direction.py:34`, `query_eqtl_catalogue.py:46`, `mitocarta_panel_overlap.py:42`. |
| `data/curation/longevity_allele_direction.csv` | 1,358 bytes; 47 × 7 | Curation worksheet. Columns: `rsid`, `gene`, `longevity_associated_allele`, `comparison`, `source_pmid`, `population`, `notes`. Identifiers are filled on all 47 rows. `longevity_associated_allele`, `comparison`, `source_pmid`, and `population` are empty on all 47 rows. `notes` is non-empty on 2 rows; those cells were not copied. Read by `make_curation_worksheet.py:30` and `validate_longevity_allele_direction.py:33`. |
| `docs/PENDING_ALLELES.md` | 5,354 bytes | Markdown titled "Pending allele decisions". Read by both curation scripts (`make_curation_worksheet.py:31`, `validate_longevity_allele_direction.py:35`). Allele rows were not copied. |
| `config/mtdna_calling.yaml` | 1,024 bytes | Depth and allele-frequency thresholds: `min_depth` 10, `min_vaf` 0.05, `contig_name` `chrM`, `haplogrep.tree` `phylotree-fu-rcrs@1.2`, `numt_mask` path below. Read by `extract_and_call_mtdna.py:35`. |
| `analysis/dryrun/hg002_ont_methylation_metrics.json` | 1,604 bytes | Chr20 dry-run metrics. `levels` has `all_cpgs`, `hm450`, and `hannum_nonzero`. Each has `min_depth` 10. Read by `ont_vs_bisulfite_genomewide.py:50`. |
| `data/dryrun/reference/HM450.hg38.manifest.tsv.gz` | 28,881,309 bytes; 485,577 × 57 | Zhou HM450 hg38 manifest. Columns include `CpG_chrm`, `CpG_beg`, `CpG_end`, `probeID` (the four columns `load_zhou_manifest` keeps) plus 53 others, through `MASK_general`. Default `--zhou-manifest` at `ont_vs_bisulfite_genomewide.py:52`. |
| `tests/fixtures/hm450_hg38_five_chr20.tsv` | 178 bytes; 5 × 4 | Fixture with columns `CpG_chrm`, `CpG_beg`, `CpG_end`, `probeID`. Referenced by `tests/test_ont_clock_site_coverage.py:15`, not by a script default. |
| `models/gse40279_hannum450k_elasticnet.joblib` | 205,581 bytes | Retrained Hannum model. Not unpickled. Default `--model` at `ont_vs_bisulfite_genomewide.py:53`. |
| `models/gse40279_hannum450k_elasticnet_coefficients.csv` | 314,214 bytes; 8,001 × 3 | Columns: `probe_id`, `coefficient`, `imputer_mean`. On disk. Not a path in the scripts in section 2. |
| `models/gse40279_hannum450k_elasticnet_cpgs.csv` | 71,283 bytes; 2,314 × 2 | Columns: `cpg`, `weight`. On disk. Not a path in the scripts in section 2. |
| `models/gse40279_hannum450k_elasticnet.provenance.json` | 1,518 bytes | Provenance JSON beside the joblib. Not opened for this inventory. Not a path in the scripts in section 2. |
| `models/gse40279_hannum450k_elasticnet_noXY.provenance.json` | 1,619 bytes | Provenance JSON. Not opened. Not a path in the scripts in section 2. |
| `models/methylation_clock_v1.joblib` | 14,324 bytes | Joblib file. Not unpickled. Path string is `config/default.yaml:11` (`paths.models.clock_joblib_fallback`). Not opened by the scripts in section 2. |
| `models/fixtures/fixture_clock_cg_test.pkl` | 13,978 bytes | Pickle. Not unpickled. Not a path in the scripts in section 2. |
| `pyaging_data/` | directory, 0 files | Cache directory named at `ont_vs_bisulfite_genomewide.py:54`. Empty. |
| `config/default.yaml` | 4,800 bytes | Pipeline YAML loaded when the intake CLI starts. It records paths; intake does not open those paths. |
| `analysis/eqtl/eqtl_datasets_used.tsv` | 151 bytes; 14 × 1 | Column: `dataset_id`. Default `--datasets` for `map_qts_to_qtd.py:43`. |
| `tests/fixtures/eqtl_catalogue_synthetic/eqtl_datasets_used_with_qts.synthetic.tsv` | 476 bytes; 14 × 3 | Columns: `dataset_id`, `qts_id`, `file_type`. Dry-run input at `query_eqtl_catalogue.py:56`. |
| `tests/fixtures/eqtl_catalogue_synthetic/html/` | 17 HTML files, 411–1,215 bytes each | Saved listings used by `map_qts_to_qtd.py:46`. `cache_seed/` next to this directory is empty. |
| `results/eqtl_associations_full.csv` | 221,152 bytes; 1,650 × 14 | Columns: `canonical_rsid`, `eqtl_alt_allele`, `tissue`, `dataset_id`, `n_samples`, `gene_id`, `egene_symbol`, `is_cis_to_annotated_gene`, `beta`, `se`, `pvalue`, `fdr_bh`, `maf`, `median_tpm`. Read by `query_eqtl_catalogue.py:50` and `mitocarta_panel_overlap.py:44`. |
| `analysis/longevity/longevity_gwas_lookup.csv` | 37,869 bytes; 141 × 26 | Variant × trait table. Columns start `rsid`, `gene_symbol`, `chrom_grch38`, `pos_grch38`, `panel_ref`, `panel_alt`, `alt_status`, `trait` and end `q_bh`, `bonferroni_sig`, `nominal_p_lt_0_05`. Read by `mitocarta_panel_overlap.py:43`. |
| `analysis/longevity/integrated_evidence.csv` | 14,847 bytes; 47 × 30 | One row per panel variant. Columns start `rsid`, `panel_alt`, `gene` and end `evidence_labels`, `n_evidence_labels`, `label_gwas_support`, `label_eqtl_support`, `label_population_difference`. Read by `mitocarta_panel_overlap.py:45`. |
| `data/dryrun/ont_vs_bisulfite/CpG.gz.bismark.cov.gz` | 511,283,761 bytes | Default `--bisulfite-cov` at `ont_vs_bisulfite_genomewide.py:51`. Not opened. |
| `data/dryrun/ont_vs_bisulfite/modkit_cpg_chr20.bed` | 13,128,348 bytes | Named at `ont_vs_bisulfite_genomewide.py:442` as the chr20 window file that must not be passed as `--ont-bedmethyl`. Not opened. |
| `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.1.bedmethyl.gz` | 610,668,625 bytes | On disk. Basename pattern is in the `sum_haplotype_bedmethyl` docstring (`ont_clock_site_coverage.py:227`). No script assigns this repo path. Not opened. |
| `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.2.bedmethyl.gz` | 607,044,178 bytes | Same as the `.1` file. Not opened. |
| `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.ungrouped.bedmethyl.gz` | 264,743,609 bytes | Same as the `.1` file. Not opened. |
| `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.pooled.bedmethyl.gz` | 729,361,507 bytes | On disk beside a 1,339-byte `SAMPLE.wf_mods.pooled.bedmethyl.gz.provenance.json`. Neither file is a default path in the scripts in section 2. Not opened. |
| `data/dryrun/ont_vs_bisulfite/modkit.log` | 512 bytes | On disk. Not a path in the scripts in section 2. Not opened. |
| `data/dryrun/ont_vs_bisulfite/delivery_manifest.tsv` | 188 bytes | On disk. Intake does not hardcode this path. Not opened. |
| `data/dryrun/ont_vs_bisulfite/delivery/SAMPLE.region.cram` | 328,378,591 bytes | On disk, with `SAMPLE.region.cram.crai` (2,036 bytes). Not opened. |
| `data/dryrun/ont_vs_bisulfite/intake_out/RO-015dc23c75bb.cram` | 327,582,398 bytes | On disk. Not opened. |
| `data/dryrun/ont_vs_bisulfite/intake_out/RO-015dc23c75bb.bam` | 553,642,518 bytes | On disk, with `RO-015dc23c75bb.bam.bai` (179,336 bytes). Not opened. |
| `data/dryrun/ont_vs_bisulfite/intake_out/intake_report.json` | 608 bytes | On disk. Not opened. |
| `data/dryrun/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna` | 3,144,230,986 bytes | Reference FASTA on disk. Not a default of `--reference`. Not opened. |
| `data/dryrun/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai` | 7,804 bytes; 195 contigs | FASTA index. Contig order starts `chr1`…`chr22` at indexes 0–21, then `chrX`, `chrY`, `chrM` at index 24. `chrMT` and `MT` are absent. `extract_and_call_mtdna.py:178` reads `<reference>.fai` for whatever FASTA is passed on the CLI. This path is not hardcoded. A second copy of the same FASTA and `.fai` is at `data/dryrun/hg002_shortread/`. |
| `data/dryrun/hg002_shortread/chr20.fa` | 65,364,805 bytes | On disk, with `chr20.fa.fai` (23 bytes, contig name `chr20`). Not a default path in the scripts in section 2. FASTA not opened. |
| `analysis/mtdna/` | directory, 0 files | Default output directory for both mtDNA scripts. Empty. |

## 6. DOES NOT EXIST

Paths and categories the scripts name that are not on disk. Line numbers are the assignment or the config line that contains the path.

| Item | Referenced from | Line | Note |
|---|---|---|---|
| `data/external/mtdna_validation_samples.csv` | `scripts/mtdna/extract_and_call_mtdna.py` | 34 | Default `--samples`. Code requires columns `sample_id`, `path_or_url`, `published_haplogroup`, `source_citation`. |
| `data/external/mtdna_validation_samples.csv` | `scripts/mtdna/estimate_mtdna_copy_number.py` | 38 | Same missing path. This script requires columns `sample_id`, `bam_path`. |
| `data/external/mtdna/numt_mask.bed` | `config/mtdna_calling.yaml` | 25 | NUMT mask path. The directory `data/external/mtdna/` is also absent. Loaded at `extract_and_call_mtdna.py:139`. No `*numt*` file was found in the checkout. |
| `--reference` FASTA default | `scripts/mtdna/extract_and_call_mtdna.py` | 533 | Required option with no default path. A GRCh38 FASTA is on disk (see EXISTS); the script does not point at it. |
| Chromosome-order file | `scripts/mtdna/estimate_mtdna_copy_number.py` | 50 | No path. `AUTOSOMES` is the hardcoded tuple `chr1`…`chr22`. No chromosome-order file was found by name. |
| `data/external/Human.MitoCarta3.0.xlsx` | `scripts/mito/mitocarta_panel_overlap.py` | 41 | Default MitoCarta workbook. Sheet name in code is `A Human MitoCarta3.0`, columns `Symbol` and `MitoPathways`. |
| `analysis/eqtl/eqtl_datasets_used_with_qts.tsv` | `scripts/eqtl/query_eqtl_catalogue.py` | 47 | Default dataset table for a live query. The synthetic stand-in under `tests/fixtures/eqtl_catalogue_synthetic/` does exist. |
| `data/cache/eqtl_catalogue/` | `scripts/eqtl/query_eqtl_catalogue.py` | 48 | Default tabix cache directory. Absent. |
| Genome-wide ONT bedMethyl default path | `scripts/clock/ont_vs_bisulfite_genomewide.py` | 414 | `--ont-bedmethyl` is required and has no default. The only local bed path in that script is the chr20 file it refuses. |
| `data/methylation/HM450_probe_annotation.csv` | `config/default.yaml` | 15 | `paths.methylation.probe_annotation`. `scripts/clock/evaluate_methylation_clock.py:63` reads that config key. None of the scripts in section 2 contain this path. The Zhou manifest they do read is on disk. |
| pyaging clock files for `horvath2013` and `hannum` | `scripts/clock/ont_vs_bisulfite_genomewide.py` | 47 | Names passed to `pyaging` `load_clock` (line 231). `pyaging_data/` contains no files. |
| POD5 file | `src/rogen_aging/intake/leakcheck.py` | 127 | `_scan_pod5` reads `Reader.run_info_table` from a caller-supplied path. No `.pod5` file was found in the checkout. |
| `scripts/clock/pool_wf_mods_bedmethyl.py` | — | — | Source file absent. Only the cpython-310 bytecode cache remains. No current `.py` file imports that name. |
| Default intake delivery manifest | `src/rogen_aging/cli/intake.py` | 24 | `--manifest` is required. No default path. |
