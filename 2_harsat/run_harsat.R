# Step 2: HARSAT assessments ----
#
# Runs the HARSAT assessment for each contributor in config/pipeline.yml and
# for ALL (all contributors combined), with the same settings, then tries to
# fix time series that did not converge (config/convergence_fixes.yml) and
# writes HARSAT's built-in tables and figures. Needs the input from step 1.
# To run only some, set `harsat_who` first, e.g. harsat_who <- "SE".
#
# Variants (config pipeline.yml variants:, e.g. ALL/last20) are assessed
# the same way, in their subfolder (output/<run>/ALL/last20/), with files
# named e.g. ALL_last20_assessment.rds.
#
# Output in output/<run>/<who>/ (who = contributor code or ALL):
#   assessment/<who>_assessment_unfixed.rds  assessment as run
#   assessment/<who>_assessment.rds          after convergence fixes (used from here on)
#   oddities/                                HARSAT's data checks
#   tables/<who>_summary.csv                 HARSAT summary table
#   figs/harsat_figs/                        HARSAT plots (data, index, auxiliary)
#   harsat_info/                             copy of the information files used
# and in output/<run>/:
#   convergence_log.csv   non-converged series, what was tried, result
#   run_info.yml          HARSAT version and settings (entry: harsat)

source(here::here("R", "pipeline.R"))
source(here::here("R", "harsat_run.R"))

cfg <- load_config()
harsat_info <- load_harsat()
# the contributors, ALL, and the variants (e.g. "ALL/last20")
who_all <- c(cfg$contributors, "ALL", variant_assessments(cfg))
who_run <- if (exists("harsat_who")) harsat_who else who_all
unknown <- setdiff(who_run, who_all)
if (length(unknown)) stop("Not in this run: ", toString(unknown))

convergence <- do.call(rbind, lapply(who_run, function(who) {
  log <- run_harsat(cfg, who)
  write_harsat_outputs(cfg, who)
  copy_harsat_info(cfg, who)
  log
}))

# Keep earlier results for assessments not run this time
log_file <- file.path(output_dir(cfg), "convergence_log.csv")
if (file.exists(log_file)) {
  earlier <- utils::read.csv(log_file, colClasses = "character", na.strings = "")
  convergence <- rbind(earlier[!earlier$assessment %in% who_run, ], convergence)
}
utils::write.csv(convergence, log_file, na = "", row.names = FALSE)

write_run_info(cfg, "harsat", list(harsat = harsat_info, settings = cfg$harsat,
                                   assessments_run = who_run))

unresolved <- convergence[convergence$assessment %in% who_run & is.na(convergence$resolved_with), ]
message("Step 2 done: ", toString(who_run), ". Not converged: ",
        sum(convergence$assessment %in% who_run), ", unresolved: ", nrow(unresolved),
        " (see convergence_log.csv)")
