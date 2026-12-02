# Data Directory (`data/`)

Raw multi-gigabyte GWAS summary statistics are **never committed to Git**.

## Subdirectories
- `raw/` *(git-ignored)*: Downloaded original files (GENCODE `v34lift37`, MiBioGen summary files, MEGASTROKE `.h.tsv`, HERMES `.txt`, and OpenGWAS `.vcf` files). Generated via `scripts/00_download_data.R`.
- `legacy_reference/`: Small archived artifacts from the original 2023 undergraduate thesis used strictly for benchmarking (`thesis_table2_results.csv`, `thesis_table3_genes.csv`, and the legacy `pathwaymapKEGG.txt` for diagnosing duplication effects).
- `synthetic_smoke/`: Lightweight synthetic GWAS + GENCODE + microbiota dataset (~10,000 SNPs, 500 genes, 10 taxa) with 1 planted true-positive enrichment signal and 9 null taxa. Enables rapid CI checks and Agent dry-runs.
- `processed/` *(git-ignored)*: Harmonized `.rds` objects, cleaned gene sets, and intermediate gene-level statistics.
