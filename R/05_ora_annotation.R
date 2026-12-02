# ==============================================================================
# R/05_ora_annotation.R
# Automated GO/KEGG ORA and Locus-Collapse Sensitivity Analysis
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

#' Collapse Genes Within a Positional LD Window
#'
#' Genes on the same chromosome are grouped when the gap between consecutive
#' starts is no larger than `window_bp`. One representative gene is retained
#' per locus; the highest available score wins when `score_col` is supplied.
#'
#' @param gene_dt data.frame/data.table with gene_name, chr, and start columns.
#' @param window_bp Locus-collapse window in base pairs.
#' @param score_col Optional numeric column used to choose the representative.
#' @return data.table with one row per retained locus and a locus_size column.
collapse_loci_by_window <- function(gene_dt,
                                    window_bp = 500000L,
                                    score_col = NULL) {
  dt <- copy(as.data.table(gene_dt))
  required <- c("gene_name", "chr", "start")
  missing <- setdiff(required, names(dt))
  if (length(missing) > 0L) {
    stop("Missing gene annotation columns: ", paste(missing, collapse = ", "))
  }
  if (length(window_bp) != 1L || is.na(window_bp) || window_bp < 0) {
    stop("window_bp must be one non-negative integer.")
  }

  dt[, chr := sub("^chr", "", as.character(chr), ignore.case = TRUE)]
  dt[, start := suppressWarnings(as.integer(start))]
  dt <- dt[!is.na(chr) & !is.na(start) & start > 0L]
  if (nrow(dt) == 0L) return(dt[, locus_size := integer()])

  if (!is.null(score_col)) {
    if (!score_col %in% names(dt)) {
      stop("score_col not found in gene_dt: ", score_col)
    }
    dt[, representative_score := suppressWarnings(as.numeric(get(score_col)))]
  } else {
    dt[, representative_score := NA_real_]
  }

  data.table::setorder(dt, chr, start, gene_name)
  previous_chr <- shift(dt$chr, 1L, type = "lag")
  previous_start <- shift(dt$start, 1L, type = "lag")
  locus_break <- is.na(previous_chr) |
    dt$chr != previous_chr |
    (dt$start - previous_start) > as.numeric(window_bp)
  dt[, locus_id := cumsum(locus_break)]
  dt[, locus_size := .N, by = locus_id]

  representative <- dt[, {
    ord <- order(-representative_score, start, gene_name, na.last = TRUE)
    .SD[ord[1L]]
  }, by = locus_id]

  data.table::setorder(representative, chr, start, gene_name)
  representative[, representative_score := NULL]
  representative[]
}

#' Map Gene Symbols to Entrez IDs
#'
#' @param gene_symbols Character vector of HGNC symbols.
#' @param orgdb OrgDb package name or object.
#' @return data.table with SYMBOL and ENTREZID; unmapped symbols are absent.
map_symbols_to_entrez <- function(gene_symbols, orgdb = "org.Hs.eg.db") {
  symbols <- unique(
    toupper(trimws(as.character(gene_symbols)))
  )
  symbols <- symbols[!is.na(symbols) & nzchar(symbols)]
  if (length(symbols) == 0L) {
    return(data.table(SYMBOL = character(), ENTREZID = character()))
  }

  db <- if (is.character(orgdb) && length(orgdb) == 1L) {
    if (!requireNamespace(orgdb, quietly = TRUE)) {
      stop("Required OrgDb package is not installed: ", orgdb)
    }
    getExportedValue(orgdb, orgdb)
  } else {
    orgdb
  }

  valid_symbols <- AnnotationDbi::keys(db, keytype = "SYMBOL")
  symbols <- intersect(symbols, valid_symbols)
  if (length(symbols) == 0L) {
    return(data.table(SYMBOL = character(), ENTREZID = character()))
  }

  mapped <- suppressMessages(suppressWarnings(
    AnnotationDbi::select(
      db,
      keys = symbols,
      keytype = "SYMBOL",
      columns = c("SYMBOL", "ENTREZID")
    )
  ))
  mapped <- as.data.table(mapped)[
    !is.na(ENTREZID) & nzchar(as.character(ENTREZID))
  ]
  unique(mapped[, .(
    SYMBOL = as.character(SYMBOL),
    ENTREZID = as.character(ENTREZID)
  )])
}

empty_enrichment_table <- function(source = character(), taxon = character(),
                                   ontology = character()) {
  data.table(
    taxon = rep(as.character(taxon), length(source)),
    source = as.character(source),
    ontology = rep(as.character(ontology), length(source)),
    ID = character(length(source)),
    Description = character(length(source)),
    GeneRatio = character(length(source)),
    BgRatio = character(length(source)),
    pvalue = numeric(length(source)),
    p.adjust = numeric(length(source)),
    qvalue = numeric(length(source)),
    geneID = character(length(source)),
    Count = integer(length(source))
  )
}

#' Run GO Over-Representation Analysis
#'
#' @param gene_symbols Character vector of HGNC symbols.
#' @param ontology One of BP, CC, or MF.
#' @param enrichment_cfg functional_enrichment configuration.
#' @return data.table of clusterProfiler GO results, or an empty typed table.
run_go_enrichment <- function(gene_symbols,
                              ontology,
                              enrichment_cfg) {
  ontology <- match.arg(ontology, c("BP", "CC", "MF"))
  mapping <- map_symbols_to_entrez(gene_symbols, enrichment_cfg$organism_db)
  if (nrow(mapping) == 0L) {
    return(empty_enrichment_table("GO", "all", ontology))
  }

  orgdb <- getExportedValue(enrichment_cfg$organism_db, enrichment_cfg$organism_db)
  result <- suppressMessages(suppressWarnings(
    clusterProfiler::enrichGO(
      gene = unique(mapping$ENTREZID),
      OrgDb = orgdb,
      keyType = "ENTREZID",
      ont = ontology,
      pvalueCutoff = enrichment_cfg$pvalue_cutoff,
      qvalueCutoff = enrichment_cfg$qvalue_cutoff,
      minGSSize = enrichment_cfg$min_gs_size,
      readable = TRUE
    )
  ))
  out <- as.data.table(as.data.frame(result))
  if (nrow(out) == 0L) return(empty_enrichment_table("GO", "all", ontology))
  out[, `:=`(source = "GO", ontology = ontology)]
  out[]
}

#' Run KEGG Over-Representation Analysis
#'
#' @param gene_symbols Character vector of HGNC symbols.
#' @param enrichment_cfg functional_enrichment configuration.
#' @return data.table of clusterProfiler KEGG results, or an empty typed table.
run_kegg_enrichment <- function(gene_symbols, enrichment_cfg) {
  mapping <- map_symbols_to_entrez(gene_symbols, enrichment_cfg$organism_db)
  if (nrow(mapping) == 0L) {
    return(empty_enrichment_table("KEGG", "all", "KEGG"))
  }

  result <- suppressMessages(suppressWarnings(
    clusterProfiler::enrichKEGG(
      gene = unique(mapping$ENTREZID),
      organism = enrichment_cfg$kegg_organism,
      keyType = "kegg",
      pvalueCutoff = enrichment_cfg$pvalue_cutoff,
      qvalueCutoff = enrichment_cfg$qvalue_cutoff,
      minGSSize = enrichment_cfg$min_gs_size
    )
  ))
  out <- as.data.table(as.data.frame(result))
  if (nrow(out) == 0L) return(empty_enrichment_table("KEGG", "all", "KEGG"))
  out[, `:=`(source = "KEGG", ontology = "KEGG")]
  out[]
}

#' Run GO/KEGG ORA with a 500 kb Locus-Collapse Sensitivity Check
#'
#' @param gene_sets Named list of HGNC symbol vectors, keyed by taxon.
#' @param gene_annotation Gene table with gene_name, chr, start, end, and
#'   optionally a score column used as the locus representative criterion.
#' @param enrichment_cfg functional_enrichment configuration.
#' @param output_dir Optional directory for TSV outputs.
#' @param run_kegg Logical; attempt KEGG retrieval when TRUE.
#' @return List with enrichment, locus_collapse_audit, mapped_genes, and errors.
run_ora_annotation <- function(gene_sets,
                               gene_annotation,
                               enrichment_cfg,
                               output_dir = NULL,
                               run_kegg = TRUE) {
  annotation <- copy(as.data.table(gene_annotation))
  if (!"chr" %in% names(annotation) && "seqnames" %in% names(annotation)) {
    setnames(annotation, "seqnames", "chr")
  }
  score_col <- if ("score" %in% names(annotation)) "score" else NULL
  collapse_window <- enrichment_cfg$locus_collapse_window_bp

  enrichment_list <- list()
  collapsed_rows <- list()
  mapped_rows <- list()
  errors <- character()

  for (taxon in names(gene_sets)) {
    genes <- unique(as.character(gene_sets[[taxon]]))
    genes <- genes[!is.na(genes) & nzchar(genes)]
    if (length(genes) == 0L) next

    annotation_subset <- annotation[gene_name %in% genes]
    collapsed <- collapse_loci_by_window(
      annotation_subset,
      window_bp = collapse_window,
      score_col = score_col
    )
    if (nrow(collapsed) > 0L) {
      collapsed[, `:=`(taxon = taxon, collapse_window_bp = collapse_window)]
      collapsed_rows[[taxon]] <- collapsed
    }

    mapping <- map_symbols_to_entrez(genes, enrichment_cfg$organism_db)
    if (nrow(mapping) > 0L) {
      mapping[, taxon := taxon]
      mapped_rows[[taxon]] <- mapping
    }

    for (ontology in enrichment_cfg$go_ontologies) {
      go_out <- run_go_enrichment(genes, ontology, enrichment_cfg)
      if (nrow(go_out) > 0L) {
        go_out[, taxon := taxon]
        enrichment_list[[paste(taxon, "GO", ontology, sep = "__")]] <- go_out
      }
    }

    if (isTRUE(run_kegg)) {
      kegg_out <- tryCatch(
        run_kegg_enrichment(genes, enrichment_cfg),
        error = function(e) {
          errors <<- c(errors, sprintf("%s: %s", taxon, conditionMessage(e)))
          NULL
        }
      )
      if (!is.null(kegg_out) && nrow(kegg_out) > 0L) {
        kegg_out[, taxon := taxon]
        enrichment_list[[paste(taxon, "KEGG", sep = "__")]] <- kegg_out
      }
    }
  }

  enrichment <- if (length(enrichment_list) > 0L) {
    rbindlist(enrichment_list, use.names = TRUE, fill = TRUE)
  } else {
    empty_enrichment_table()
  }
  collapse_audit <- if (length(collapsed_rows) > 0L) {
    rbindlist(collapsed_rows, use.names = TRUE, fill = TRUE)
  } else {
    data.table()
  }
  mapped_genes <- if (length(mapped_rows) > 0L) {
    rbindlist(mapped_rows, use.names = TRUE, fill = TRUE)
  } else {
    data.table(
      SYMBOL = character(), ENTREZID = character(), taxon = character()
    )
  }

  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(
      enrichment,
      file.path(output_dir, "go_kegg_enrichment.tsv"),
      sep = "\t"
    )
    data.table::fwrite(
      collapse_audit,
      file.path(output_dir, "locus_collapse_audit.tsv"),
      sep = "\t"
    )
  }

  if (length(errors) > 0L) {
    warning("KEGG enrichment failures: ", paste(errors, collapse = " | "))
  }

  list(
    enrichment = enrichment,
    locus_collapse_audit = collapse_audit,
    mapped_genes = mapped_genes,
    errors = errors
  )
}
