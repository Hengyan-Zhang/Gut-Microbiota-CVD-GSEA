# Core R Function Library (`R/`)

Pure, unit-tested helper functions sourced by the numbered pipeline scripts. No script in `R/` executes side effects on load.

- `01_io_gwas.R`: Standardized readers for GWAS Catalog `.h.tsv`, HERMES `.txt`, and IEU OpenGWAS `.vcf` files; computes numerically stable `Z` statistics (`abs(beta/se)` and `qnorm(p/2, lower.tail = FALSE)`) and enforces GRCh37 coordinate harmonization.
- `02_gene_mapping.R`: Parses GENCODE GTF (`type == "gene"`) into `GRanges`, performs vectorized `±window` SNP-to-gene mapping via `GenomicRanges::findOverlaps()`, deduplicates `(Gene, Microbe)` pairs, and supports biotype filtering (`protein_coding`).
- `03_gsea_engine.R`: Implements GWAS-adapted GSEA: SNP-to-gene aggregation (`max(|Z|)`, Simes $P$, and gene-length residualized scores), weighted Kolmogorov–Smirnov running sum (`ES`), size-normalized `NES`, and both standard gene-label permutation and LD-preserving circular genomic permutation.
- `04_multiple_testing.R`: Computes within-trait BH-FDR, study-wide BH-FDR, Bonferroni FWER, and Subramanian empirical permutation FDR; calculates genomic/pathway inflation $\lambda$ and produces calibration QQ-plots.
- `05_ora_annotation.R`: Maps gene symbols to Entrez IDs via `org.Hs.eg.db`, executes `clusterProfiler::enrichGO()` and `enrichKEGG()`, and runs a locus-collapse sensitivity test (retaining 1 representative gene per 500 kb genomic locus to flag positional clustering artifacts).
