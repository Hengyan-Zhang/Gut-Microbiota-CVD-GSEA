find_project_root <- function() {
  candidates <- unique(c(
    normalizePath(".", mustWork = TRUE),
    normalizePath("..", mustWork = FALSE),
    normalizePath("../..", mustWork = FALSE)
  ))
  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "R", "01_io_gwas.R"))) {
      return(candidate)
    }
  }
  stop("Could not locate project root for testthat.")
}

PROJECT_ROOT <- find_project_root()
if (normalizePath(".", mustWork = TRUE) != PROJECT_ROOT) {
  setwd(PROJECT_ROOT)
}

source(file.path(PROJECT_ROOT, "scripts", "utils.R"))
source_core_modules(file.path(PROJECT_ROOT, "R"))

TEST_CONFIG <- load_project_config(file.path(PROJECT_ROOT, "config"))
TEST_MODE_CFG <- get_mode_config(TEST_CONFIG$params, "smoke")
SYNTHETIC_DATA_ROOT <- file.path(
  PROJECT_ROOT,
  TEST_CONFIG$datasets$synthetic_smoke$data_root
)

source(
  file.path(
    PROJECT_ROOT,
    "data", "synthetic_smoke", "generate_synthetic_data.R"
  ),
  local = TRUE
)
generate_synthetic_data(
  data_root = SYNTHETIC_DATA_ROOT,
  datasets_cfg = TEST_CONFIG$datasets,
  params_cfg = TEST_CONFIG$params,
  seed = TEST_CONFIG$params$project$seed,
  overwrite = TRUE
)

build_synthetic_gsea <- function(n_perm = 500L) {
  datasets_cfg <- TEST_CONFIG$datasets
  params_cfg <- TEST_CONFIG$params
  syn_cfg <- datasets_cfg$synthetic_smoke

  mibiogen_cfg <- datasets_cfg$microbiota_gwas
  mibiogen_cfg$local_dir <- SYNTHETIC_DATA_ROOT
  microbial_snps <- read_mibiogen_snps(
    mibiogen_cfg,
    p_threshold = params_cfg$gene_set_construction$mibiogen_p_primary,
    autosomes_only = params_cfg$project$autosomes_only,
    n_threads = 1L
  )

  genes_gr <- read_gencode_genes(
    file.path(SYNTHETIC_DATA_ROOT, syn_cfg$files$genes_gtf),
    feature_type = "gene",
    keep_biotypes = NULL
  )
  track_a_obj <- construct_microbiota_gene_sets(
    microbial_snps,
    genes_gr,
    window_bp = params_cfg$gene_set_construction$windows_bp$trackA_baseline,
    min_set_size = params_cfg$gene_set_construction$min_gene_set_size,
    max_set_size = params_cfg$gene_set_construction$max_gene_set_size
  )
  track_b_obj <- construct_microbiota_gene_sets(
    microbial_snps,
    genes_gr,
    window_bp = params_cfg$gene_set_construction$windows_bp$trackB_primary,
    min_set_size = params_cfg$gene_set_construction$min_gene_set_size,
    max_set_size = params_cfg$gene_set_construction$max_gene_set_size
  )

  trait_cfg <- synthetic_disease_config(datasets_cfg, SYNTHETIC_DATA_ROOT)
  disease <- read_disease_gwas(
    trait_cfg,
    params_cfg$gwas_qc,
    autosomes_only = params_cfg$project$autosomes_only,
    n_threads = 1L
  )$data
  gene_table <- as.data.table(as.data.frame(genes_gr))
  body_hits <- map_snps_to_genes(
    disease[, .(rsid, chr, pos)],
    genes_gr,
    window_bp = 0L
  )$raw_pairs
  body_hits[gene_table, on = "gene_id", `:=`(start = i.start, end = i.end)]
  body_hits[disease, on = "rsid", `:=`(z = i.z_robust, p = i.p)]
  snp_gene_dt <- body_hits[
    is.finite(z) & is.finite(p) & p > 0 & p <= 1,
    .(gene_name, chr, start, end, z, p)
  ]

  gene_scores_maxz <- aggregate_snps_to_genes(snp_gene_dt, method = "max_z")
  gene_scores_simes <- aggregate_snps_to_genes(snp_gene_dt, method = "simes_z")
  track_a <- run_microbiota_gsea(
    gene_scores_maxz,
    track_a_obj$trackA_gene_sets,
    trait_id = "synthetic_cvd",
    n_perm = n_perm,
    perm_type = "gene_label",
    p_weight = params_cfg$gsea$weight_p,
    min_set_size = params_cfg$gene_set_construction$min_gene_set_size,
    allow_duplicates = TRUE,
    seed = params_cfg$project$seed
  )
  track_b <- run_microbiota_gsea(
    gene_scores_simes,
    track_b_obj$trackB_gene_sets,
    trait_id = "synthetic_cvd",
    n_perm = n_perm,
    perm_type = "circular",
    p_weight = params_cfg$gsea$weight_p,
    min_set_size = params_cfg$gene_set_construction$min_gene_set_size,
    allow_duplicates = FALSE,
    seed = params_cfg$project$seed
  )
  truth <- read_truth_metrics(SYNTHETIC_DATA_ROOT)
  list(
    track_a = track_a,
    track_b = track_b,
    truth = truth,
    track_a_obj = track_a_obj,
    track_b_obj = track_b_obj,
    gene_scores_maxz = gene_scores_maxz,
    gene_scores_simes = gene_scores_simes
  )
}

