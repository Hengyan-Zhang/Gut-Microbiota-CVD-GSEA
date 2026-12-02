test_that("locus collapse retains one representative per 500 kb window", {
  genes <- data.table(
    gene_name = c("A", "B", "C"),
    chr = c("17", "17", "17"),
    start = c(1000000L, 1200000L, 2000000L),
    end = c(1010000L, 1210000L, 2010000L),
    score = c(1.0, 5.0, 2.0)
  )
  collapsed <- collapse_loci_by_window(
    genes,
    window_bp = TEST_CONFIG$params$functional_enrichment$locus_collapse_window_bp,
    score_col = "score"
  )

  expect_equal(collapsed$gene_name, c("B", "C"))
  expect_equal(collapsed$locus_size, c(2L, 1L))
})

test_that("symbol-to-Entrez mapping and empty Ora output are typed", {
  mapped <- map_symbols_to_entrez(
    c("TP53", "BRCA1", "not_a_real_symbol"),
    TEST_CONFIG$params$functional_enrichment$organism_db
  )
  empty <- empty_enrichment_table("GO", "taxon", "BP")

  expect_true(all(c("SYMBOL", "ENTREZID") %in% names(mapped)))
  expect_gte(nrow(mapped), 2L)
  expect_equal(nrow(empty), 1L)
  expect_true(all(c("p.adjust", "qvalue", "Description") %in% names(empty)))
})

