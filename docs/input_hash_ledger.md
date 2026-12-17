# Input hash ledger

Every path named in `INPUT_MANIFEST.md` sections **5. EXISTS** and **6. DOES NOT EXIST**
(first column). No `data/` contents committed. Participant-level alignment files: SHA-256 only.
Files >5 GiB: size recorded, hash skipped (`not hashed, size`).

Recorded (Asia/Jerusalem): 2026-12-17.

| Path | Kind | Size (bytes) | SHA-256 | Notes |
|------|------|-------------:|---------|-------|
| `data/processed/variants_47_input_v2.csv` | file | 4519 | `c3d1393a18943d2f99227f90186ed88a1ef896a5df451b77cc0d6432ec7be4e5` |  |
| `data/curation/longevity_allele_direction.csv` | file | 1358 | `90e140dd65055d441bd0a84f09e0783e4a3e26cfa53d37e4f260f5fa4afa8ac8` |  |
| `docs/PENDING_ALLELES.md` | file | 5354 | `534ef8782784050cc28bd5e20d67e482738545104f4587749c05dd9de19c86af` |  |
| `config/mtdna_calling.yaml` | file | 1024 | `8a500983d4838cbaaeec38940546d1ab3c92460fbe5fc16892f26c9abc91c5e1` |  |
| `analysis/dryrun/hg002_ont_methylation_metrics.json` | file | 1604 | `f4164d6dd55eca81b5671883780d6b84775de48b15bb7453bad86a04f5cc9721` |  |
| `data/dryrun/reference/HM450.hg38.manifest.tsv.gz` | file | 28881309 | `668a11ea624b3e645aab963dca048bdd4628ae5d297732867c91525c831cf191` |  |
| `tests/fixtures/hm450_hg38_five_chr20.tsv` | file | 178 | `d0a090f9b75eb39fa5d2a6810842b1ad64fccabe33cdb686fa929425d0c17417` |  |
| `models/gse40279_hannum450k_elasticnet.joblib` | file | 205581 | `8fcc189466afee6ff8599bc3a29c26e6c660718c3b03f8fe345060626d9e5c21` |  |
| `models/gse40279_hannum450k_elasticnet_coefficients.csv` | file | 314214 | `6bb68b36bf3d8f21cdc3283e27b40f631dc5b94bdf094bc1569bc07ed629e8ca` |  |
| `models/gse40279_hannum450k_elasticnet_cpgs.csv` | file | 71283 | `49201f5de7f8c72bd054a38fcb6cc434d1a1ba896c3c51777608321c6c5ab265` |  |
| `models/gse40279_hannum450k_elasticnet.provenance.json` | file | 1518 | `21f126535a18923231cef270dd3d14774c0f4a45ecabb2be3c45c8b359c68fd7` |  |
| `models/gse40279_hannum450k_elasticnet_noXY.provenance.json` | file | 1619 | `2645f02019cfc207b6a99dec2dbd067d09806136a57c44b03c1920d0944a0b98` |  |
| `models/methylation_clock_v1.joblib` | missing |  | `` | path not on disk |
| `models/fixtures/fixture_clock_cg_test.pkl` | file | 13978 | `51f1dc2dbf3d65f72c5602b728bed275f298d6e4c6b6c1d9aa6ed5c6f517bf0c` |  |
| `pyaging_data` | missing |  | `` | path not on disk |
| `config/default.yaml` | file | 4800 | `df6ccf06df66b1b44572f5098da790ee2ff59bb26be5cbac4fc26fdd50140398` |  |
| `analysis/eqtl/eqtl_datasets_used.tsv` | file | 151 | `cbdd03ea30c80b80006a199564107e4e845c4fd87c4b32a6ad391bd687296cb7` |  |
| `tests/fixtures/eqtl_catalogue_synthetic/eqtl_datasets_used_with_qts.synthetic.tsv` | file | 476 | `e1d85972b20a9fc216da0ddb604863b4d97ffee5f1b93568f56f169674bcc4da` |  |
| `tests/fixtures/eqtl_catalogue_synthetic/html` | directory | 9724 | `not hashed (directory)` |  |
| `results/eqtl_associations_full.csv` | missing |  | `` | path not on disk |
| `analysis/longevity/longevity_gwas_lookup.csv` | file | 37869 | `2dad8b60ae654d7ff9697aa9e335fd264ed7c18a504d9589756c4b55e7518a6c` |  |
| `analysis/longevity/integrated_evidence.csv` | file | 14847 | `acd3d716ccad4eb397d620422a7bb53014eb0f5b200b11e16adf31c05019a8a5` |  |
| `data/dryrun/ont_vs_bisulfite/CpG.gz.bismark.cov.gz` | file | 511283761 | `eea6eb17723467e778a25a2fa4fb442ffc1accefb1fd7f8f1750e3525f74d89e` |  |
| `data/dryrun/ont_vs_bisulfite/modkit_cpg_chr20.bed` | file | 13128348 | `04d617ac7a4e8e21dfda71bb376d976c6c18d52cbdb4ca0e484b752546bdf49d` |  |
| `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.1.bedmethyl.gz` | file | 610668625 | `e26c679321de3e034c5be804c480d146e9aa89e8dca993d59cf95f8eae40c137` |  |
| `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.2.bedmethyl.gz` | file | 607044178 | `becbb04b352b5c1af3619de154b9ff5ce265f906f7c8b0c7ff678b401646b0bb` |  |
| `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.ungrouped.bedmethyl.gz` | file | 264743609 | `df083f13c5efdf24bccb9eb226bc93de9874eb6e35008277453fffdf61d277ad` |  |
| `data/dryrun/ont_vs_bisulfite/SAMPLE.wf_mods.pooled.bedmethyl.gz` | file | 729361507 | `b7c2d6752738291c12eb086240a79badc0777027961f0c98d65d96e1fe3ccfb7` |  |
| `data/dryrun/ont_vs_bisulfite/modkit.log` | file | 512 | `aea63445d40989fdb92a408ac2983a80f5d2b031b641acd74aa40c6f5e5a3ae2` |  |
| `data/dryrun/ont_vs_bisulfite/delivery_manifest.tsv` | file | 188 | `85a0b527afccf8d00b9c8681d21051ecda2b7d7118dec51ab1440468b5d5b6b3` |  |
| `data/dryrun/ont_vs_bisulfite/delivery/SAMPLE.region.cram` | file | 328378591 | `5aed50a1629a00ed2c26db34fec62859577ea06a6afcea1adf27bb3751d8e3b3` | participant-level: hash only |
| `data/dryrun/ont_vs_bisulfite/intake_out/RO-015dc23c75bb.cram` | file | 327582398 | `9795903438b29c3ccf8064877017cb26f2503b7faf05d78c6fef2b7a89460fd4` | participant-level: hash only |
| `data/dryrun/ont_vs_bisulfite/intake_out/RO-015dc23c75bb.bam` | file | 553642518 | `8b4188e0cd44c12fe122ac4ebee7638acdf99b0a9cf42b028a70d67b90905661` | participant-level: hash only |
| `data/dryrun/ont_vs_bisulfite/intake_out/intake_report.json` | file | 608 | `3454fe072535be57ff6628cdd1272f72d21c7f9a48e497eccfc4b8719a52eaa8` | participant-level: hash only |
| `data/dryrun/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna` | file | 3144230986 | `9cce8b926416dd96b152deea85188495b75f7ac8d634cc723a017067be8702b7` |  |
| `data/dryrun/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai` | file | 7804 | `502a1b8fb73ccd53285c28a0f12df90c818b4fe3de1e862ef47c593ef1a0a4b4` |  |
| `data/dryrun/hg002_shortread/chr20.fa` | file | 65364805 | `61eba5b05ef7d9ae5310e756c1143fa48072de3856d36871bb14e57aa2435ff3` |  |
| `analysis/mtdna` | missing |  | `` | path not on disk |
| `data/external/mtdna_validation_samples.csv` | missing |  | `` | path not on disk |
| `data/external/mtdna/numt_mask.bed` | missing |  | `` | path not on disk |
| `data/external/Human.MitoCarta3.0.xlsx` | missing |  | `` | path not on disk |
| `analysis/eqtl/eqtl_datasets_used_with_qts.tsv` | missing |  | `` | path not on disk |
| `data/cache/eqtl_catalogue` | directory | 3354711 | `not hashed (directory)` |  |
| `data/methylation/HM450_probe_annotation.csv` | missing |  | `` | path not on disk |
| `scripts/clock/pool_wf_mods_bedmethyl.py` | file | 5625 | `be60e9890a4d02ce529b3e06052a7f53dde98bd3e2431f7251240001aeeb9908` |  |

