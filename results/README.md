# Analysis Outputs (`results/`)

Generated programmatically by `scripts/03`–`06`. Never hand-edit files in this folder.

- `tables/`:
  - `gwas_qc_summary.tsv`: SNP counts before/after QC and genome build audit per trait.
  - `gene_set_audit.tsv`: Comparison of raw vs. deduplicated gene counts across the 27 MiBioGen taxa.
  - `gsea_results_full.tsv`: Complete `ES`, `NES`, `p_emp`, `fdr_within_trait`, `fdr_studywide`, `p_bonf`, and `fdr_emp` for both Track A and Track B.
  - `go_kegg_enrichment.tsv`: `clusterProfiler` GO/KEGG terms before and after locus-collapse sensitivity filtering.
  - `benchmark_vs_thesis.tsv`: Side-by-side concordance with original thesis Tables 2 & 3.
- `figures/`:
  - `fig1_gsea_heatmap_trackA_vs_trackB.pdf`: Microbe × CVD NES & significance heatmap comparing nominal vs. FDR-controlled hits.
  - `fig2_qq_calibration.pdf`: Null distribution & QQ diagnostics across permutation schemes.
  - `fig3_go_kegg_dotplot.pdf`: Automated GO/KEGG dotplot with positional-clustering annotations.
