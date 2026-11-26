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
