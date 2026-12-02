# Methodological Audit & Full Reproduction Report

**Project:** `gut-microbiota-cvd-gsea`  
**Baseline Reference:** 2023 BMed Undergraduate Thesis (*Identifying cardiovascular and cerebrovascular diseases-associated gut microbiota using microbiota-related gene set enrichment analysis*, Soochow University)  
**Target Genome Build:** GRCh37 / hg19 (`gencode.v34lift37`)

---

## 1. Executive Summary

This report documents the end-to-end R reproduction and methodological audit of my 2023 undergraduate thesis across **9 cardiovascular and cerebrovascular GWAS summary datasets** (7 core thesis phenotypes plus 2 sensitivity phenotypes from lab notes) and **27 gut microbiota gene sets** (`pathwaymapKEGG.txt` reference benchmark).

Key takeaways from the full run (`10,000` permutations per track and trait; `74,318,516` total analyzable SNPs across all 9 cohorts):

1. **Genome Build & Z-Score Stability Confirmed:** All 9 OpenGWAS VCF datasets passed automated header verification (`##contig=<ID=1,length=249250621>`, GRCh37) with `0` legacy `Inf` underflow cases after robust Z-score calculation.
2. **Legacy NES Inflation & Nominal-vs-FDR Convergence:** Across all `810` trait × taxon × track tests, **0** entries passed study-wide Benjamini–Hochberg FDR (`BH-FDR < 0.05`), and **1** entry (`heart_failure × Intestinibacter` in `trackA_legacy`, `NES = 2.323`, `p_emp = 0.0003`, `Perm FDR = 0.0039`) passed study-wide empirical permutation FDR (`0` in Track B). Original thesis NES values (`median = 4.888`) were substantially higher than Track A (`median = 1.248`) and Track B (`median = 1.029`).
3. **Positional Clustering Artifact in Functional Enrichment:** Collapsing physically adjacent genes within a `±500 kb` locus (`1` representative gene per locus) reduced `Erysipelatoclostridium` from `31` genes to `1` representative gene (`DHRS7C`) and eliminated all `18` muscle/myosin/sarcomere enrichment terms driven by the chromosome 17 `MYH` gene cluster (`MYH1/2/3/4/8/13`).

---

## 2. Dataset & Gene Set Audit

### 2.1 Disease GWAS Quality Control & Build Alignment

All 9 disease datasets were read from GRCh37 OpenGWAS VCF files (`vcf_contig1_header_present = TRUE`, `vcf_contig1_length = 249250621`, `vcf_build_grch37 = TRUE`, `n_legacy_z_inf = 0`):

| Trait ID | Role | Analyzable SNPs | Max Robust \|Z\| |
| :--- | :--- | ---: | ---: |
| `stroke` | Primary | 8,194,650 | 7.505 |
| `ischemic_stroke` | Primary | 8,279,235 | 7.777 |
| `small_vessel_stroke` | Primary | 6,135,822 | 5.960 |
| `cardioembolic_stroke` | Primary | 8,254,026 | 13.477 |
| `heart_failure` | Primary | 7,766,759 | 9.139 |
| `chronic_ihd` | Primary | 10,877,936 | 15.027 |
| `coronary_heart_disease` | Primary | 8,479,692 | 21.050 |
| `essential_hypertension` | Sensitivity | 8,354,540 | 13.017 |
| `large_artery_stroke` | Sensitivity | 7,975,856 | 7.861 |

*Note on ancestry metadata:* Consistent with OpenGWAS metadata for `ieu-a-7` (CARDIoGRAMplusC4D), ancestry is documented as `Mixed` rather than strictly `European` as listed in original thesis Table 1.

### 2.2 Microbiota Gene Sets, Redundancy & Coverage

- **Base set:** 27 microbial taxa comprising 675 unique taxon–gene pairs (457 total unique genes across the reference gene set).
- **Nested taxonomic redundancy:** 9 identical-member relationships across 5 gene-set fingerprints were identified (for example, `family.Bifidobacteriaceae == genus.Bifidobacterium == order.Bifidobacteriales` with 42 genes, and `family.unknownfamily == genus.unknowngenus == order.Gastranaerophilales` with 23 genes). A nested-deduplicated sensitivity set retaining 22 taxa was generated alongside `microbiota_sets_trackB.gmt`, and `unknownfamily` / `unknowngenus` were explicitly flagged (`is_unknown_taxon = TRUE`) rather than silently dropped before testing.
- **Per-trait gene coverage:**
  - **Track A:** 411–439 of 457 genes covered per trait (`89.9%–96.1%`).
  - **Track B:** 219–226 of 457 genes covered per trait (`47.9%–49.5%`), reflecting stricter filtering toward protein-coding/harmonized gene symbols and leaving some small sets (such as `Intestinibacter` under Track B gene scoring) with zero overlap in the Track B scored gene universe (`untestable`).

---

## 3. Six Methodological Findings & Fixes

1. **SNP-level threshold discrepancy (`P < 0.05` in text vs. `P.weightedSumZ < 5e-8` in workflow):** The thesis text stated `P < 0.05` for microbiota SNP selection, whereas the operational workflow filtered on `P.weightedSumZ < 5e-8`.
2. **Duplicate `(taxon, gene)` pairs in legacy `pathwaymapKEGG.txt`:** Multiple SNPs within shared LD blocks mapped to the same gene without deduplication, inflating gene weights and extreme NES values in the original report.
3. **Floating-point underflow in legacy Z-score formula:** Computing `qnorm(1 - p/2)` can underflow to `Inf` for very small $P$-values; computing Z from `|ES/SE|` or `qnorm(..., log.p = TRUE)` prevents underflow.
4. **Genome build awareness (`GRCh37` vs. `GRCh38`):** Harmonized VCF files were verified to use GRCh37 (`contig1 = 249,250,621` bp) to match `gencode.v34lift37`.
5. **Multiple testing across 810 tests:** Nominal $P < 0.05$ yielded 36 hits in Track A (and 5, 4, and 7 hits across the three Track B variants), whereas study-wide BH-FDR `< 0.05` yielded 0 hits across all 810 tests, and only `heart_failure × Intestinibacter` in Track A (`NES = 2.323`, `p_emp = 0.0003`, `Perm FDR = 0.0039`) remained below `0.05` on study-wide empirical permutation FDR.
6. **Positional clustering in GO/KEGG enrichment:** In `Erysipelatoclostridium` (31 genes), collapsing `±500 kb` windows to 1 representative gene per locus left `DHRS7C` and removed all 18 muscle/myosin/sarcomere terms (such as `muscle myosin complex`, `myosin filament`, and KEGG `Cytoskeleton in muscle cells` driven by `MYH1/2/3/4/8/13`), leaving `DHRS7C`-linked terms (retinol metabolism, dehydrogenase activity, sarcoplasmic reticulum) among the remaining 38 rows.

---

## 4. Benchmark Comparison Against 2023 Thesis (Tables 2 & 3)

- **Table 2 (49 trait–taxon pairs):** 45 were testable in Track A (8 nominally significant) and 28 in Track B (0 significant after study-wide BH or permutation FDR). Median NES was `4.888` in the thesis vs. `1.248` (Track A) and `1.029` (Track B). For `heart_failure × Intestinibacter`, the direction agreed with the thesis (`NES = 3.402`, `p = 0.001` in thesis; `NES = 2.323`, `p_emp = 0.0003` in Track A), while it was untestable under the Track B filtered gene universe.
- **Table 3 (10 gene sets):** 47 of 55 thesis genes overlapped with the 172 Track B reconstructed genes (median Jaccard index `0.215`, no exact set-level match). For `Erysipelatoclostridium`, all 12 thesis genes were present within the 31 Track B genes (`Jaccard = 0.387`).

---

## 5. Limitations & Future Directions

- **Non-causal & summary-level scope:** Enrichment on GWAS summary statistics evaluates shared genetic signal rather than direct causal mediation by gut microbes; causal inference requires dedicated frameworks such as Mendelian randomization.
- **Missing raw MiBioGen hierarchy files:** Full raw per-taxon MiBioGen summary files across all taxonomic ranks were not present in `data/raw/mibiogen/`, so gene-set construction relied on `pathwaymapKEGG.txt` as the baseline reference.
- **Potential extension (`gsMap`):** Future work can pair CVD GWAS summary statistics with spatially resolved transcriptomics via `gsMap` (`JianYang-Lab/gsMap`) as a separate extension module to examine spatial tissue/cell specificity and putative causal genes.