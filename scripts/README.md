# Executable Pipeline Scripts (`scripts/`)

Run sequentially via `run_all.R` or individually from the repository root. Every script reads configuration from `config/` and logs input/output row counts and runtime.

1. `00_download_data.R` — Downloads raw GWAS datasets and GENCODE `v34lift37` GTF with SHA-256 checksum verification.
2. `01_qc_and_harmonize_gwas.R` — Cleans SNPs (removes missing/duplicate rsIDs, invalid $P$/SE, checks build consistency) and outputs standardized GWAS `.rds` files plus `qc_summary.tsv`.
3. `02_build_microbiota_sets.R` — Builds gut microbiota gene sets under Track A (legacy benchmark) and Track B (deduplicated, multi-window, coding-only).
4. `03_run_microbiota_gsea.R` — Executes GSEA across all CVD traits × microbiota gene sets with fixed seeds and parallel workers.
5. `04_type1_error_control.R` — Consolidates empirical $P$-values, applies multi-level FDR/FWER control, and evaluates null calibration.
6. `05_run_go_kegg_enrichment.R` — Runs automated R GO (BP/CC/MF) and KEGG enrichment on host genes of significant taxa, plus positional-clustering sensitivity checks.
7. `06_benchmark_vs_thesis.R` — Compares Track A and Track B outputs against archived 2023 thesis Tables 2 & 3, generating comparison tables and summary figures.
