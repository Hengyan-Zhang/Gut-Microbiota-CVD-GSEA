# ==============================================================================
# Stage 00: Prepare synthetic fixtures or acquire full public datasets
# ==============================================================================

options(timeout = 3600)

suppressPackageStartupMessages({
  library(data.table)
})

source("scripts/utils.R")
args <- parse_cli_args()
raw_args <- commandArgs(trailingOnly = TRUE)
if (!any(grepl("^--mode|^-m$", raw_args))) {
  # This script is the explicit downloader when run directly. run_all.R still
  # passes --mode smoke/full and therefore keeps its requested mode.
  args$mode <- "full"
}
config <- load_project_config()
mode_cfg <- get_mode_config(config$params, args$mode)
ensure_pipeline_dirs(mode_cfg)

format_file_size <- function(bytes) {
  if (length(bytes) == 0L || is.na(bytes) || bytes < 0) return("NA")
  units <- c("B", "KB", "MB", "GB", "TB")
  idx <- min(floor(log(max(bytes, 1), base = 1024)) + 1L, length(units))
  sprintf("%.1f %s", bytes / 1024^(idx - 1L), units[[idx]])
}

file_size_or_zero <- function(path) {
  info <- file.info(path)
  if (nrow(info) == 0L || is.na(info$size)) return(0)
  as.numeric(info$size)
}

download_resumable <- function(url, destination, force = FALSE) {
  current_size <- file_size_or_zero(destination)
  if (current_size > 0 && !force) {
    return(list(
      ok = TRUE,
      action = "skipped_existing",
      status = "present",
      bytes = current_size,
      message = "Existing non-empty file retained."
    ))
  }

  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  part_path <- paste0(destination, ".part")
  part_size <- file_size_or_zero(part_path)
  handle <- curl::new_handle(
    followlocation = TRUE,
    failonerror = FALSE,
    connecttimeout = 120
  )
  if (part_size > 0) {
    handle <- curl::handle_setopt(handle, resume_from = part_size)
  }

  pipeline_log(
    "Downloading ", basename(destination),
    if (part_size > 0) paste0(" (resuming at ", format_file_size(part_size), ")") else "",
    "."
  )
  connection <- file(part_path, open = if (part_size > 0) "ab" else "wb")
  stream_error <- tryCatch(
    {
      curl::curl_fetch_stream(
        url,
        function(chunk) writeBin(chunk, connection),
        handle = handle
      )
      NULL
    },
    error = function(e) e,
    finally = close(connection)
  )
  if (inherits(stream_error, "error")) {
    return(list(
      ok = FALSE,
      action = "failed",
      status = "missing",
      bytes = file_size_or_zero(part_path),
      message = conditionMessage(stream_error)
    ))
  }
  response <- curl::handle_data(handle)
  if (isTRUE(response$status_code >= 400L)) {
    if (part_size > 0) {
      file.truncate(part_path, part_size)
    } else {
      unlink(part_path)
    }
    return(list(
      ok = FALSE,
      action = "failed",
      status = "missing",
      bytes = file_size_or_zero(part_path),
      message = paste0("HTTP ", response$status_code)
    ))
  }
  if (part_size > 0 && identical(as.integer(response$status_code), 200L)) {
    # The server ignored the Range request. Discard the duplicate stream and
    # restart from zero rather than returning a corrupted concatenated file.
    unlink(part_path)
    return(download_resumable(url, destination, force = TRUE))
  }
  downloaded <- file_size_or_zero(part_path)
  if (downloaded <= 0) {
    return(list(
      ok = FALSE,
      action = "failed",
      status = "missing",
      bytes = 0,
      message = "Download produced an empty file."
    ))
  }
  if (part_size > 0 && downloaded < part_size) {
    return(list(
      ok = FALSE,
      action = "failed",
      status = "missing",
      bytes = downloaded,
      message = "Resumed download produced a smaller partial file."
    ))
  }
  if (!file.rename(part_path, destination)) {
    return(list(
      ok = FALSE,
      action = "failed",
      status = "missing",
      bytes = downloaded,
      message = "Could not move completed .part file into place."
    ))
  }
  list(
    ok = TRUE,
    action = "downloaded",
    status = "present",
    bytes = file_size_or_zero(destination),
    message = "Download complete."
  )
}

new_status_row <- function(id, category, path, status, bytes,
                           official_url = NA_character_,
                           action = status, message = "") {
  data.table(
    id = id,
    category = category,
    local_path = path,
    status = status,
    size_bytes = as.numeric(bytes),
    size_human = format_file_size(as.numeric(bytes)),
    official_url = official_url,
    action = action,
    message = message
  )
}

get_opengwas_vcf_url <- function(opengwas_id, token) {
  if (!nzchar(token)) {
    return(list(
      ok = FALSE,
      message = paste(
        "OPENGWAS_JWT is not set; sign in at https://api.opengwas.io",
        "and download the VCF from the dataset page."
      )
    ))
  }

  body <- sprintf('{"id":["%s"]}', opengwas_id)
  response <- tryCatch(
    httr::POST(
      "https://api.opengwas.io/api/gwasinfo/files",
      httr::add_headers(
        Authorization = paste("Bearer", token),
        `X-Api-Source` = "gut-microbiota-cvd-gsea"
      ),
      body = body,
      encode = "raw",
      httr::timeout(120)
    ),
    error = function(e) e
  )
  if (inherits(response, "error")) {
    return(list(ok = FALSE, message = conditionMessage(response)))
  }
  if (httr::status_code(response) < 200L || httr::status_code(response) >= 300L) {
    return(list(
      ok = FALSE,
      message = paste0("OpenGWAS API HTTP ", httr::status_code(response))
    ))
  }

  parsed <- tryCatch(
    jsonlite::fromJSON(
      httr::content(response, as = "text", encoding = "UTF-8"),
      simplifyVector = FALSE
    ),
    error = function(e) e
  )
  if (inherits(parsed, "error")) {
    return(list(ok = FALSE, message = conditionMessage(parsed)))
  }
  strings <- unlist(parsed, recursive = TRUE, use.names = FALSE)
  strings <- as.character(strings)
  vcf_urls <- strings[
    grepl("\\.vcf\\.gz(?:[?#].*)?$", strings, ignore.case = TRUE)
  ]
  if (length(vcf_urls) == 0L) {
    return(list(
      ok = FALSE,
      message = "OpenGWAS API returned no VCF download URL."
    ))
  }
  list(ok = TRUE, url = vcf_urls[[1L]], message = "Signed URL resolved.")
}

if (args$mode == "smoke") {
  source("data/synthetic_smoke/generate_synthetic_data.R", local = TRUE)
  generated <- generate_synthetic_data(
    data_root = mode_cfg$data_root,
    datasets_cfg = config$datasets,
    params_cfg = config$params,
    seed = config$params$project$seed,
    overwrite = TRUE
  )
  pipeline_log(
    "Synthetic fixture ready: 10,000 disease SNPs, 500 genes, 10 taxa; seed = ",
    config$params$project$seed
  )
} else {
  status_rows <- list()

  annotation_cfg <- config$datasets$reference_annotation
  annotation_download <- download_resumable(
    annotation_cfg$url,
    annotation_cfg$local_file,
    force = args$force
  )
  status_rows[[length(status_rows) + 1L]] <- new_status_row(
    id = annotation_cfg$id,
    category = "reference_annotation",
    path = annotation_cfg$local_file,
    status = annotation_download$status,
    bytes = annotation_download$bytes,
    official_url = annotation_cfg$url,
    action = annotation_download$action,
    message = annotation_download$message
  )

  opengwas_token <- Sys.getenv("OPENGWAS_JWT")
  for (trait_cfg in config$datasets$disease_gwas) {
    destination <- trait_cfg$local_file
    official_url <- trait_cfg$download_url
    if (is.null(official_url)) official_url <- trait_cfg$download_portal

    if (file_size_or_zero(destination) > 0 && !args$force) {
      result <- list(
        ok = TRUE,
        action = "skipped_existing",
        status = "present",
        bytes = file_size_or_zero(destination),
        message = "Existing non-empty file retained."
      )
    } else if (!is.null(trait_cfg$download_url)) {
      result <- download_resumable(
        trait_cfg$download_url,
        destination,
        force = args$force
      )
    } else if (identical(trait_cfg$format, "opengwas_vcf")) {
      resolved <- get_opengwas_vcf_url(trait_cfg$opengwas_id, opengwas_token)
      if (isTRUE(resolved$ok)) {
        result <- download_resumable(
          resolved$url,
          destination,
          force = args$force
        )
      } else {
        result <- list(
          ok = FALSE,
          action = "manual_required",
          status = "missing",
          bytes = file_size_or_zero(destination),
          message = resolved$message
        )
      }
    } else {
      result <- list(
        ok = FALSE,
        action = "manual_required",
        status = "missing",
        bytes = file_size_or_zero(destination),
        message = "No direct download URL is available."
      )
    }

    status_rows[[length(status_rows) + 1L]] <- new_status_row(
      id = trait_cfg$trait_id,
      category = trait_cfg$format,
      path = destination,
      status = result$status,
      bytes = result$bytes,
      official_url = official_url,
      action = result$action,
      message = result$message
    )
  }

  mibiogen_cfg <- config$datasets$microbiota_gwas
  mibiogen_files <- list.files(
    mibiogen_cfg$local_dir,
    pattern = mibiogen_cfg$file_pattern,
    recursive = TRUE,
    full.names = TRUE
  )
  mibiogen_bytes <- if (length(mibiogen_files) > 0L) {
    sum(file_size_or_zero(mibiogen_files))
  } else {
    0
  }
  status_rows[[length(status_rows) + 1L]] <- new_status_row(
    id = mibiogen_cfg$id,
    category = "microbiota_gwas",
    path = mibiogen_cfg$local_dir,
    status = if (length(mibiogen_files) > 0L) "present" else "missing",
    bytes = mibiogen_bytes,
    official_url = mibiogen_cfg$manual_url,
    action = if (length(mibiogen_files) > 0L) "present" else "manual_required",
    message = if (length(mibiogen_files) > 0L) {
      sprintf("%d summary file(s) detected.", length(mibiogen_files))
    } else {
      "Full MiBioGen summary statistics archive must be downloaded from the portal and extracted here."
    }
  )

  status_dt <- rbindlist(status_rows, use.names = TRUE, fill = TRUE)
  data.table::setcolorder(
    status_dt,
    c(
      "id", "category", "local_path", "status", "size_bytes",
      "size_human", "official_url", "action", "message"
    )
  )
  data.table::fwrite(
    status_dt,
    table_path(mode_cfg, "real_data_status.tsv"),
    sep = "\t",
    quote = FALSE
  )

  cat("\nReal data status:\n")
  print(
    status_dt[, .(
      id, category, local_path, status, size_human, action
    )],
    row.names = FALSE
  )

  unresolved <- status_dt[status != "present"]
  if (nrow(unresolved) > 0L) {
    cat("\nManual action required for missing files:\n")
    for (i in seq_len(nrow(unresolved))) {
      cat(
        sprintf(
          "- %s\n  official: %s\n  target: %s\n  note: %s\n",
          unresolved$id[[i]],
          unresolved$official_url[[i]],
          unresolved$local_path[[i]],
          unresolved$message[[i]]
        )
      )
    }
  }
  pipeline_log(
    "Stage 00 complete: ",
    sum(status_dt$status == "present"),
    "/",
    nrow(status_dt),
    " required items present."
  )
}
