# ==============================================================================
# Reproducible Synthetic Smoke Fixture Generator
# 10,000 disease SNPs x 3 chromosomes x 500 genes x 10 microbiota taxa
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

cli_value <- function(flag, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  idx <- match(flag, args)
  if (is.na(idx) || idx == length(args)) return(default)
  args[[idx + 1L]]
}

write_gene_gtf <- function(genes, path) {
  gene_lines <- sprintf(
    paste0(
      "%s\tsynthetic\tgene\t%d\t%d\t.\t+\t.\t",
      "gene_id \"%s\"; gene_name \"%s\"; gene_type \"protein_coding\";"
    ),
    genes$chr,
    genes$start,
    genes$end,
    genes$gene_id,
    genes$gene_name
  )
  writeLines(
    c(
      "##description: synthetic GRCh37-like gene annotation",
      "##format: gtf",
      gene_lines
    ),
    con = path,
    useBytes = TRUE
  )
}

#' Generate the Phase 3 Synthetic Fixture
#'
#' @param data_root Output directory.
#' @param datasets_cfg Parsed datasets.yaml; generated from repository config
#'   when omitted.
#' @param params_cfg Parsed params.yaml; generated from repository config when
#'   omitted.
#' @param seed Explicit RNG seed. Defaults to params$project$seed.
#' @param overwrite Whether to replace existing fixture files.
#' @return Invisibly, a list of generated files and truth metadata.
generate_synthetic_data <- function(data_root = NULL,
                                    datasets_cfg = NULL,
                                    params_cfg = NULL,
                                    seed = NULL,
                                    overwrite = TRUE) {
  if (is.null(datasets_cfg)) {
    datasets_cfg <- yaml::read_yaml("config/datasets.yaml")
  }
  if (is.null(params_cfg)) {
    params_cfg <- yaml::read_yaml("config/params.yaml")
  }

  syn <- datasets_cfg$synthetic_smoke
  if (is.null(data_root)) data_root <- syn$data_root
  if (is.null(seed)) seed <- params_cfg$project$seed
  set.seed(as.integer(seed))
  dir.create(data_root, recursive = TRUE, showWarnings = FALSE)

  paths <- lapply(syn$files, function(x) file.path(data_root, x))
  names(paths) <- names(syn$files)
  if (!isTRUE(overwrite) && all(vapply(paths, file.exists, logical(1L)))) {
    return(invisible(paths))
  }

  chromosomes <- as.character(syn$chromosomes)
  n_genes <- as.integer(syn$n_genes)
  n_snps <- as.integer(syn$n_snps)
  snps_per_gene <- as.integer(syn$snps_per_gene)
  if (n_genes * snps_per_gene != n_snps) {
    stop("synthetic n_snps must equal n_genes * snps_per_gene")
  }

  genes_per_chr <- as.integer(table(
    cut(
      seq_len(n_genes),
      breaks = length(chromosomes),
      labels = FALSE,
      include.lowest = TRUE
    )
  ))
  genes <- rbindlist(lapply(seq_along(chromosomes), function(i) {
    n_chr <- genes_per_chr[[i]]
    idx <- seq.int(
      if (i == 1L) 1L else cumsum(genes_per_chr)[[i - 1L]] + 1L,
      cumsum(genes_per_chr)[[i]]
    )
    data.table(
      chr = chromosomes[[i]],
      start = 5000000L + (seq_len(n_chr) - 1L) * as.integer(syn$gene_spacing_bp),
      gene_index = idx
    )
  }))
  genes[, end := start + as.integer(syn$gene_length_bp)]
  genes[, `:=`(
    gene_id = sprintf("ENSG_SYNTH_%04d", gene_index),
    gene_name = sprintf("SYNGENE%04d", gene_index)
  )]
  data.table::setcolorder(
    genes, c("chr", "start", "end", "gene_id", "gene_name", "gene_index")
  )

  disease_rows <- rbindlist(lapply(seq_len(nrow(genes)), function(i) {
    positions <- unique(as.integer(seq(
      from = genes$start[[i]] + 100L,
      to = genes$end[[i]] - 100L,
      length.out = snps_per_gene
    )))
    base_z <- abs(stats::rnorm(snps_per_gene, mean = 0.7, sd = 0.9))
    if (i <= syn$signal_gene_count) {
      base_z <- base_z + syn$signal_z_shift
    }
    data.table(
      rsid = sprintf("syn_rs_%06d", (i - 1L) * snps_per_gene + seq_along(positions)),
      chr = genes$chr[[i]],
      pos = positions,
      beta = base_z,
      se = 1.0,
      p = pmax(2.0 * stats::pnorm(-base_z), 1e-300),
      gene_name = genes$gene_name[[i]],
      gene_index = i
    )
  }))
  disease_rows <- disease_rows[order(gene_index, pos)]
  data.table::fwrite(
    disease_rows[, .(rsid, chr, pos, beta, se, p)],
    paths$disease_gwas,
    sep = "\t",
    quote = FALSE
  )

  gene_z <- disease_rows[, .(disease_max_z = max(beta)), by = gene_index]
  genes <- gene_z[genes, on = "gene_index"]
  signal_indices <- seq_len(as.integer(syn$signal_gene_count))
  null_indices <- setdiff(seq_len(nrow(genes)), signal_indices)
  top_null_index <- genes[gene_index %in% null_indices][
    which.max(disease_max_z),
    gene_index
  ]
  n_per_taxon <- as.integer(syn$taxa$genes_per_taxon)

  taxon_gene_map <- list()
  taxon_gene_map[[syn$taxa$signal]] <- signal_indices
  trap_others <- sample(
    setdiff(null_indices, top_null_index),
    size = n_per_taxon - 1L,
    replace = FALSE
  )
  taxon_gene_map[[syn$taxa$trap]] <- c(top_null_index, trap_others)
  for (i in seq_len(as.integer(syn$taxa$n_null))) {
    taxon_gene_map[[sprintf("%s_%02d", syn$taxa$null_prefix, i)]] <- sample(
      null_indices,
      size = n_per_taxon,
      replace = FALSE
    )
  }

  mibiogen_rows <- list()
  rs_counter <- 0L
  for (taxon in names(taxon_gene_map)) {
    for (gene_idx in taxon_gene_map[[taxon]]) {
      repetitions <- 1L
      if (
        identical(taxon, syn$taxa$trap) &&
          identical(as.integer(gene_idx), as.integer(top_null_index))
      ) {
        repetitions <- as.integer(syn$trap_top_gene_multiplicity)
      }
      offsets <- 1000L + seq_len(repetitions) * 200L
      target_gene <- genes[gene_index == as.integer(gene_idx)]
      rs_counter <- rs_counter + 1L
      mibiogen_rows[[length(mibiogen_rows) + 1L]] <- data.table(
        bac = taxon,
        chr = target_gene$chr,
        bp = target_gene$start + offsets,
        rsID = sprintf("mb_rs_%06d", rs_counter + seq_along(offsets) - 1L),
        ref.allele = "A",
        eff.allele = "G",
        beta = 0.08 * if (taxon == syn$taxa$signal) 1 else -1,
        SE = 0.012,
        Z.weightedSumZ = if (taxon == syn$taxa$signal) 7.1 else -6.8,
        P.weightedSumZ = 1e-12,
        N = 18340L
      )
      rs_counter <- rs_counter + repetitions - 1L
    }
  }
  mibiogen <- rbindlist(mibiogen_rows)
  mibiogen <- mibiogen[order(bac, chr, bp)]
  data.table::fwrite(
    mibiogen,
    paths$mibiogen_summary,
    sep = "\t",
    quote = FALSE
  )

  write_gene_gtf(genes, paths$genes_gtf)

  truth <- data.table(
    metric = c(
      "seed", "n_snps", "n_genes", "n_chromosomes", "n_taxa",
      "signal_taxon", "trap_taxon", "top_trap_gene",
      "trap_top_gene_multiplicity", "truth_version"
    ),
    value = c(
      as.character(seed), as.character(nrow(disease_rows)),
      as.character(nrow(genes)), as.character(length(chromosomes)),
      as.character(length(taxon_gene_map)),
      syn$taxa$signal, syn$taxa$trap,
      genes[gene_index == as.integer(top_null_index), gene_name],
      as.character(syn$trap_top_gene_multiplicity), "1"
    )
  )
  data.table::setnames(truth, "metric", "key")
  data.table::fwrite(truth, paths$truth, sep = "\t", quote = FALSE)

  invisible(list(
    files = paths,
    truth = truth,
    signal_indices = signal_indices,
    trap_top_gene = genes[gene_index == as.integer(top_null_index), gene_name]
  ))
}

if (sys.nframe() == 0L) {
  result <- generate_synthetic_data(
    data_root = cli_value("--data-root"),
    seed = cli_value("--seed"),
    overwrite = TRUE
  )
  message(
    "Synthetic smoke fixture written to ",
    dirname(result$files$disease_gwas)
  )
}
