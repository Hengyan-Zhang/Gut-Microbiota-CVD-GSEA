# Gut Microbiota–Cardiovascular & Cerebrovascular Disease GSEA (Reproducible R Pipeline)

[![R](https://img.shields.io/badge/R-%3E%3D4.2.2-276DC3?logo=r)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

## Overview

This repository provides a fully reproducible, R-based implementation and methodological audit of my 2023 BMed undergraduate thesis (*"Identifying cardiovascular and cerebrovascular diseases-associated gut microbiota using microbiota-related gene set enrichment analysis"*, Soochow University).

Using publicly available GWAS summary statistics from **MiBioGen**, **GWAS Catalog**, and **IEU OpenGWAS**, the pipeline tests whether host genes mapped to gut microbiota-associated SNPs are enriched among genetic susceptibility signals for seven cardiovascular and cerebrovascular phenotypes (stroke, ischemic stroke, small-vessel stroke, cardioembolic stroke, heart failure, chronic ischemic heart disease, and coronary heart disease), followed by rigorous **Type I error control** and automated **GO/KEGG functional enrichment**.

## Dual-Track Design: Reproduction + Methodological Audit

Rather than blindly re-running legacy scripts, this repository implements a **two-track architecture** to explicitly evaluate reproducibility and statistical robustness:

| Component | Track A: Legacy Baseline | Track B: Rigorous Re-analysis |
| :--- | :--- | :--- |
| **Z-score Derivation** | `qnorm(1 - P/2)` (prone to floating-point underflow when $P < 10^{-16}$) | `abs(beta / se)` or `qnorm(P/2, lower.tail = FALSE)` |
| **Genome Build** | Implicit GRCh37/hg19 matching | Explicit build verification (GRCh37 harmonization across VCF & `.h.tsv`) |
| **Gene Set Construction** | Raw SNP-to-gene pairs (±500 kb, retaining duplicates across LD blocks) | Deduplicated `(Gene, Microbe)` pairs; sensitivity analyses at ±50 kb & protein-coding genes only |
| **GSEA & Null Model** | Max-SNP-per-gene + weighted KS ($p=1$) + gene-label permutation | Added gene-length / SNP-count adjustment & LD-preserving circular genomic permutation |
| **Type I Error Control** | Nominal empirical $P < 0.05$ | Within-trait BH-FDR, study-wide BH-FDR, Bonferroni FWER, empirical permutation FDR, and QQ calibration |
| **GO / KEGG Annotation** | Manual web-based DAVID (EASE = 0.1) | Automated `clusterProfiler` (`org.Hs.eg.db`, BH-adjusted $q < 0.05$) + positional gene-cluster sensitivity check |

## Data Sources

All datasets are publicly available (large raw files are excluded from Git via `.gitignore` and fetched reproducibly via `scripts/00_download_data.R`):

- **Gut Microbiota GWAS:** MiBioGen Consortium (Kurilshikov et al., *Nature Genetics* 2021; `P.weightedSumZ < 5e-8`).
- **Disease GWAS Summary Statistics:**
  - Stroke & Ischemic Stroke subtypes: MEGASTROKE (`ebi-a-GCST006906`, `GCST006908`, `GCST005841`, `GCST006910`, PMID 29531354).
  - Heart Failure: HERMES (`ebi-a-GCST009541`, PMID 31919418).
  - Chronic Ischemic Heart Disease: UK Biobank Neale Lab (`ukb-a-534`, ICD-10 I25).
  - Coronary Heart Disease: CARDIoGRAMplusC4D (`ieu-a-7`, PMID 26343387; mixed-ancestry cohort).
- **Gene Annotation:** GENCODE `v34lift37` (GRCh37/hg19, feature type `gene`).

## Quick Start

### 1. Restore the R Environment
```bash
git clone https://github.com/<your-username>/gut-microbiota-cvd-gsea.git
cd gut-microbiota-cvd-gsea
Rscript -e "renv::restore()"
```

### 2. Run Smoke Test (Synthetic Data, < 30 seconds)
Verify the entire end-to-end pipeline without downloading multi-gigabyte GWAS files:
```bash
Rscript run_all.R --mode smoke
```

### 3. Run Full Analysis
```bash
Rscript scripts/00_download_data.R
Rscript run_all.R --mode full
```

### 4. Run Unit Tests
```bash
Rscript -e "testthat::test_dir('tests/testthat')"
```

## Repository Structure

See each folder's `README.md` for detailed documentation:
- [`config/`](config/README.md) — Declarative dataset manifests and analysis parameters
- [`data/`](data/README.md) — Data provenance, legacy benchmarks, and synthetic smoke-test fixtures
- [`R/`](R/README.md) — Core modular R functions (I/O, mapping, GSEA, FDR, ORA)
- [`scripts/`](scripts/README.md) — Numbered executable pipeline scripts (`00` to `06`)
- [`tests/`](tests/README.md) — `testthat` unit & statistical calibration tests
- [`results/`](results/README.md) — Generated summary tables and publication-ready figures
- [`docs/`](docs/README.md) — Methodological audit notes and Quarto report

## Limitations & Scientific Scope

- **Non-causal Association:** Gene-set enrichment on GWAS summary statistics detects shared host genetic architecture, not causal microbial effects (for causal inference, see Mendelian Randomization frameworks).
- **Positional Clustering & LD:** Wide SNP-to-gene windows (±500 kb) can group physically adjacent genes (e.g., *LCT/MCM6* on chr2, *MYH* cluster on chr17) driven by a single GWAS locus, inflating downstream GO/KEGG over-representation results. Track B explicitly quantifies this bias.

## Citation & License

Released under the [MIT License](LICENSE). Original thesis completed at Soochow University (2023); methodological refactoring and R pipeline developed for open reproducible research.
