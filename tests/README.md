# Automated Unit & Statistical Tests (`tests/`)

Implemented with `testthat` to guarantee mathematical correctness before running full-scale GWAS analyses:

- `test-zscore.R`: Verifies no `Inf`/`NaN` underflow for $P = 10^{-300}$, exact `-log10(P)` VCF parsing, and agreement between `abs(beta/se)` and `qnorm(p/2, lower.tail = FALSE)`.
- `test-gsea.R`: Checks weighted KS score (`ES`) against hand-calculated reference values, ensures deduplication eliminates NES inflation, and confirms the planted signal in `data/synthetic_smoke/` ranks #1.
- `test-fdr.R`: Verifies empirical Type I error rate under global null simulations stays calibrated (~0.05) and confirms BH/Bonferroni/empirical-FDR monotonicity.
