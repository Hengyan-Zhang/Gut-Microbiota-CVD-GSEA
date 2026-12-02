local({
  project <- normalizePath(".", mustWork = TRUE)
  Sys.setenv(RENV_PATHS_CACHE = file.path(project, ".renv", "cache"))
  Sys.setenv(RENV_PATHS_SANDBOX = file.path(project, ".renv", "sandbox"))
  Sys.setenv(RENV_CONFIG_SANDBOX_ENABLED = "FALSE")
})
source("renv/activate.R")
