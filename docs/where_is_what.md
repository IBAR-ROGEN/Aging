# Where is what — overnight search (T3)

**Generated:** 2026-12-17 (Asia/Jerusalem)  
**Worktree:** `/Users/mityatoren/code/rogen-overnight` branch `overnight/2026-12-17`  
**Commands:** `git branch -a`; `git worktree list`; `git stash list`; `git log --all --oneline --name-status -- <paths>`; `git branch -a --contains <commit>`; `git cat-file -e HEAD:<path>`.

## Environment snapshot

| Fact | Value |
|------|-------|
| Local + remote branches | See `git branch -a` output captured this run (includes `origin/docs/ukb-rap-protocols`, `origin/feature/eqtl-tabix-client`, `origin/feature/allele-direction-worklist`, `origin/feature/mtdna-validation-samples`, `origin/chore/sept-followup-to-main`, others) |
| Worktrees | `/Users/mityatoren/code/rogen_aging` @ `a90cae9` (`docs/december-report-facts`); `/Users/mityatoren/code/rogen-overnight` @ this branch; `/Users/mityatoren/code/rogen_aging-merge-upstream` @ `8006d5c` (`merge/upstream-into-fork`) |
| Stashes | none (`git stash list` empty) |

## Item table

| Item | On `overnight/2026-12-17` HEAD | Found where |
|------|--------------------------------|-------------|
| `docs/UKB_ANALYSIS_PROTOCOL.md` | no | commit `9833998` (“Add UKB RAP analysis, access, and cost-log protocols.”); branch `origin/docs/ukb-rap-protocols` |
| `docs/UKB_RAP_ACCESS_PROTOCOL.md` | no | commit `9833998`; branch `origin/docs/ukb-rap-protocols` |
| `docs/UKB_COST_LOG_PROTOCOL.md` | no | commit `9833998`; branch `origin/docs/ukb-rap-protocols` |
| `docs/templates/ukb_cost_log_template.csv` | no | **not found** in any branch history |
| `outputs/allele_direction_worklist.csv` | no | commit `5c00471` (“Add allele-direction curation worklist without inferring effects.”); branch `origin/feature/allele-direction-worklist` |
| `outputs/allele_direction_status.json` | no | commits `f329275`, `5c00471`; branch `origin/feature/allele-direction-worklist` |
| `outputs/allele_direction_validator_report.json` | no | commit `5c00471`; branch `origin/feature/allele-direction-worklist` |
| `scripts/curation/build_allele_direction_worklist.py` | no | commit `5c00471`; branch `origin/feature/allele-direction-worklist` |
| `docs/allele_direction_status.md` | no | **not found** in any branch history (checked via `git log --all -- <path>`) |
| `outputs/mtdna_validation_samples_REQUEST.md` | no | commit `7d9d77d` (“Document missing public mtDNA haplogroup validation samples.”); branch `origin/feature/mtdna-validation-samples` |
| `docs/mtdna_validation_samples_REQUEST.md` | no | **not found** in any branch history |
| `scripts/clock/pool_wf_mods_bedmethyl.py` | no | commit `82623fd` (“Add bedMethyl pooling script and saved eQTL Catalogue HTML indexes.”); branches `chore/sept-followup-to-main`, `origin/chore/sept-followup-to-main` (still present on that tip: `git cat-file -e` succeeded). Also local bytecode only in original checkout: `scripts/clock/__pycache__/pool_wf_mods_bedmethyl.cpython-310.pyc` |
| `scripts/clock/pool_bedmethyl_haplotypes.py` | no | **not found** |
| `scripts/benchmark_llm_extraction.py` | no | **not found** |
| `src/rogen_aging/eqtl/client.py` (`EqtlTabixClient`) | no | commit `7f4bff0` (“Add EqtlTabixClient for eQTL Catalogue FTP sumstats access.”); branch `origin/feature/eqtl-tabix-client` |
| `scripts/eqtl/query_eqtl_catalogue.py` | yes (present on this HEAD from earlier history) | also touched on `7f4bff0` / `origin/feature/eqtl-tabix-client` |
| `docs/eqtl_smoke_test.md` | no | **not found** |

## Consequences for later tasks (no cherry-pick)

- **T4:** UKB protocol trio exists on `origin/docs/ukb-rap-protocols` @ `9833998` → T4 records location and does **not** write duplicate protocol docs. Template CSV remains missing (`not found`).
- **T5:** `EqtlTabixClient` exists on `origin/feature/eqtl-tabix-client` @ `7f4bff0`. Do not cherry-pick; prefer honest re-implementation on this branch within 90 minutes, else STOP with location.
- **T6:** Worklist artifacts exist on `origin/feature/allele-direction-worklist`. Do not duplicate those outputs; `docs/allele_direction_status.md` is still missing if T6 produces a short committed status note.
- **T7:** Request note exists under `outputs/` on `origin/feature/mtdna-validation-samples`; `docs/mtdna_validation_samples_REQUEST.md` not found.
- **T8:** Source `pool_wf_mods_bedmethyl.py` recoverable from git on `chore/sept-followup-to-main` @ `82623fd` (not decompile `.pyc`).

No files were copied or cherry-picked in T3.
