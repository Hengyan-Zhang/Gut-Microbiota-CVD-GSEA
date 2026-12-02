test_that("GENCODE parser reads the synthetic gene annotation", {
  syn_cfg <- TEST_CONFIG$datasets$synthetic_smoke
  genes <- read_gencode_genes(
    file.path(SYNTHETIC_DATA_ROOT, syn_cfg$files$genes_gtf),
    feature_type = "gene"
  )
  coding <- read_gencode_genes(
    file.path(SYNTHETIC_DATA_ROOT, syn_cfg$files$genes_gtf),
    feature_type = "gene",
    keep_biotypes = TEST_CONFIG$datasets$reference_annotation$keep_biotypes_trackB
  )

  expect_equal(length(genes), syn_cfg$n_genes)
  expect_equal(length(coding), syn_cfg$n_genes)
  expect_setequal(
    c("gene_id", "gene_name", "gene_biotype"),
    colnames(GenomicRanges::mcols(genes))
  )
})

test_that("findOverlaps mapping honors zero and symmetric windows", {
  genes <- genes_to_granges(data.table(
    chr = c("1", "1", "2"),
    start = c(1000L, 5000L, 1000L),
    end = c(2000L, 6000L, 2000L),
    gene_id = c("g1", "g2", "g3"),
    gene_name = c("G1", "G2", "G3")
  ))
  snps <- data.table(
    microbe = c("m1", "m1", "m2"),
    rsid = c("rs1", "rs2", "rs3"),
    chr = c("1", "1", "2"),
    pos = c(1500L, 4000L, 1000L)
  )

  body <- map_snps_to_genes(snps, genes, window_bp = 0L)
  wide <- map_snps_to_genes(snps, genes, window_bp = 1000L)
  expect_equal(body$raw_pairs[rsid == "rs1", gene_name], "G1")
  expect_equal(nrow(body$raw_pairs[rsid == "rs2"]), 0L)
  expect_true("G2" %in% wide$raw_pairs[rsid == "rs2", gene_name])
  expect_equal(nrow(body$dedup_pairs), nrow(body$raw_pairs))
})

