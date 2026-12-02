# AI Agent Execution Plan: gut-microbiota-cvd-gsea

## Mission
Build and verify a reproducible R pipeline replicating and methodologically upgrading a GWAS-based gut microbiota GSEA study (7 CVD traits × MiBioGen gut microbiota taxa), including GWAS QC, SNP-to-gene mapping, GSEA, Type I error control, and GO/KEGG enrichment.

## Strict Engineering Rules
1. Use R >= 4.2 with `data.table`, `GenomicRanges`, `yaml`, `ggplot2`, `clusterProfiler`, `org.Hs.eg.db`, `testthat`, and `renv`.
2. Never hard-code file paths or thresholds; read all settings from `config/datasets.yaml` and `config/params.yaml`.
3. Every stochastic step must set an explicit seed from `config/params.yaml`.
4. Do NOT download full multi-GB GWAS files until Phase 3 (Smoke Test & Unit Tests) passes with 0 errors.

## Phase 1: Scaffold & Documentation
- Verify the starter directory structure (`config/`, `data/`, `R/`, `scripts/`, `tests/testthat/`, `results/`, `docs/`).
- Confirm `.gitignore` ignores large raw/processed data while keeping `data/synthetic_smoke/` and `data/legacy_reference/`.
- Verify `config/datasets.yaml` and `config/params.yaml` load cleanly.
- Initialize `renv` and verify all required CRAN/Bioconductor packages load cleanly.

## Phase 2: Complete Remaining Core Modular R Functions (`R/02` and `R/05`) & Pipeline Scripts
- Keep existing `R/01_io_gwas.R`, `R/03_gsea_engine.R`, and `R/04_multiple_testing.R` intact unless unit tests reveal a bug.
- Implement `R/02_gene_mapping.R`: Vectorized `GenomicRanges::findOverlaps()` for ±500 kb and ±50 kb windows. Output both `raw_pairs` (Track A diagnostic) and `dedup_pairs` (Track B) with a duplication audit table.
- Implement `R/05_ora_annotation.R`: Automated `clusterProfiler::enrichGO()` and `enrichKEGG()` with BH adjustment, plus a locus-collapse check (1 gene per 500 kb LD window) to detect tandem gene-cluster artifacts (e.g., chr17 MYH cluster).
- Implement `scripts/00_download_data.R` through `scripts/06_benchmark_vs_thesis.R` and `run_all.R`.

## Phase 3: Synthetic Smoke Test & `testthat` Verification Gate (MANDATORY STOP-CHECK)
- Write a generator creating `data/synthetic_smoke/` (10,000 SNPs across 3 chromosomes, 500 genes, 10 synthetic microbiota taxa: 1 planted true positive with elevated gene Z-scores, 1 duplicated-pair trap taxon, 8 pure null taxa).
- Write unit tests in `tests/testthat/` (`test-zscore.R`, `test-gsea.R`, `test-fdr.R`).
- Run:
  1. `Rscript -e "testthat::test_dir('tests/testthat')"`
  2. `Rscript run_all.R --mode smoke`
- **Exit Criteria for Phase 3:** All unit tests pass; the planted signal is recovered at `fdr_bh_studywide < 0.05`; the duplicated-pair trap clearly demonstrates NES inflation in Track A vs. controlled NES in Track B; outputs are written to `results/smoke/tables/` and `results/smoke/figures/`.
- **STOP and report Phase 3 verification logs to the user before proceeding to Phase 4.**

## Phase 4: Real Data Acquisition & Full Run (After User Approval)
- Run `scripts/00_download_data.R` to fetch GENCODE `v34lift37`, MiBioGen summary statistics, and the 7(+2) CVD GWAS datasets.
- Run `scripts/01` through `scripts/06` via `Rscript run_all.R --mode full`.
- Audit `data/legacy_reference/pathwaymapKEGG.txt` against freshly rebuilt Track A & Track B gene sets.

## Phase 5: Report & Handoff
- Render `docs/reproduction_report.qmd`.
- Summarize concordance with original thesis Tables 2 & 3, list which signals survive study-wide FDR and circular permutation, and verify `git status` contains zero large raw data files.
