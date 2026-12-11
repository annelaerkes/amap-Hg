# Pipeline settings, output folders and run records ----

## Settings: config/pipeline.yml plus the contributors in the run ----
load_config <- function(file = here::here("config", "pipeline.yml")) {
  cfg <- yaml::read_yaml(file)
  all <- yaml::read_yaml(here::here("config", "contributors.yml"))
  unknown <- setdiff(cfg$contributors, names(all))
  if (length(unknown)) stop("Not in config/contributors.yml: ", toString(unknown))
  cfg$contributor_settings <- all[cfg$contributors]
  cfg
}

## Output folder, e.g. output/AMAP_Hg_2026/SE/harsat_input/ ----
# `who` is a contributor code or "ALL" for the combined data
output_dir <- function(cfg, who = NULL, ..., create = TRUE) {
  dir <- do.call(here::here, as.list(c("output", cfg$run, who, ...)))
  if (create) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dir
}

## Variants ----
# Extra assessments on part of the data (config pipeline.yml variants:),
# e.g. last20: only the last 20 years. A variant of an assessment is
# written to a subfolder, output/<run>/ALL/last20/, with the same layout as
# the main assessment; its "who" is "ALL/last20" and its files are named
# "ALL_last20_...".
variant_assessments <- function(cfg) {
  out <- unlist(lapply(names(cfg$variants), function(v) {
    paste(unlist(cfg$variants[[v]]$assessments), v, sep = "/")
  }))
  if (is.null(out)) character() else out
}

# File name prefix: "SE", "ALL", "ALL_last20"
file_id <- function(who) gsub("/", "_", who, fixed = TRUE)

# Variant name of a "who" ("last20" for "ALL/last20"), or NA
variant_of <- function(who) if (grepl("/", who, fixed = TRUE)) sub("^.*/", "", who) else NA_character_

## Empty output folder, e.g. output/AMAP_Hg_2026/SE/figs/ts/ ----
# For folders whose files are named after the time series: emptied before
# they are written, so no plots of series that no longer exist stay behind.
# Returns the (empty) folder.
fresh_output_dir <- function(cfg, who, ...) {
  dir <- output_dir(cfg, who, ..., create = FALSE)
  # only folders inside this run's output folder
  stopifnot(startsWith(normalizePath(dir, winslash = "/", mustWork = FALSE),
                       normalizePath(output_dir(cfg, create = FALSE), winslash = "/", mustWork = FALSE)))
  if (dir.exists(dir)) unlink(list.files(dir, full.names = TRUE, all.files = TRUE, no.. = TRUE),
                              recursive = TRUE)
  output_dir(cfg, who, ...)
}

## Run record: output/<run>/run_info.yml ----
# Each step adds or replaces its own entry, e.g. conform or harsat
write_run_info <- function(cfg, step, info) {
  file <- file.path(output_dir(cfg), "run_info.yml")
  record <- if (file.exists(file)) yaml::read_yaml(file) else list()
  record$run <- cfg$run
  record[[step]] <- c(list(date = format(Sys.time(), "%Y-%m-%d %H:%M"),
                           R = R.version.string),
                      info)
  yaml::write_yaml(record, file)
  invisible(file)
}
