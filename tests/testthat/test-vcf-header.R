test_that("OpenGWAS contig header is audited as GRCh37", {
  vcf_path <- tempfile(fileext = ".vcf.gz")
  connection <- gzfile(vcf_path, open = "wt")
  writeLines(
    c(
      "##fileformat=VCFv4.2",
      "##contig=<ID=1,length=249250621>",
      "##contig=<ID=2,length=243199373>",
      paste(
        "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
        "INFO", "FORMAT", "SAMPLE", sep = "\t"
      ),
      paste(
        "1", "1000", "rs_test", "A", "G", ".", "PASS", ".",
        "ES:SE:LP:AF:SS:ID", "NA:NA:300:0.2:1000:rs_test",
        sep = "\t"
      )
    ),
    connection
  )
  close(connection)

  audit <- audit_vcf_contig_header(vcf_path)
  parsed <- parse_opengwas_vcf(vcf_path, n_threads = 1L)
  parsed_qc <- attr(parsed, "vcf_header_qc")

  expect_true(audit$contig_header_present)
  expect_equal(audit$contig_length, 249250621)
  expect_true(audit$build_grch37)
  expect_true(is.na(parsed$p[[1L]]))
  expect_true(is.finite(compute_gwas_z(
    beta = parsed$beta[[1L]],
    se = parsed$se[[1L]],
    neg_log10_p = parsed$neg_log10_p[[1L]]
  )))
  expect_equal(parsed_qc$contig_length, 249250621)
  expect_true(parsed_qc$build_grch37)
})
