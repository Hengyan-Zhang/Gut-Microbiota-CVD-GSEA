# Configuration Files (`config/`)

All pipeline paths, GWAS metadata, and statistical hyperparameters are externalized here to eliminate hard-coded magic numbers in R scripts.

- `datasets.yaml`: Registry of all GWAS summary statistics (trait ID, source repository, download URL, file format `tsv`/`txt`/`vcf`, genome build, column mapping, case/control counts, and ancestry notes).
- `params.yaml`: Statistical parameters for both Track A and Track B:
  - Microbiota SNP threshold (`5e-8`, plus sensitivity threshold `1e-5`)
  - Mapping windows (`500000` bp baseline; `50000` bp and `10000` bp sensitivity)
  - GSEA weight exponent `p = 1`, number of permutations `B = 10000`, and fixed RNG seed (`20230502`)
  - Type I error thresholds (`alpha = 0.05`, BH-FDR, Bonferroni, empirical FDR)
  - `clusterProfiler` GO/KEGG cutoffs (`pvalueCutoff`, `qvalueCutoff`, `minGSSize`)
