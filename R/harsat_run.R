# Step 2: HARSAT assessments ----
#
# One assessment per contributor and one for ALL, all with the same
# settings (config/pipeline.yml harsat:) and information files
# (config/harsat/). Based on R/harsat_run.R and R/load_harsat.R in
# NRM-MOC/fmcom-annual-report.

## Load HARSAT ----
# Uses HARSAT if it is already loaded in the session (e.g. with
# devtools::load_all() from a local checkout). Otherwise loads the copy in
# HARSAT_DEV_PATH (.Renviron) if set, or else the installed harsat package.
load_harsat <- function() {
  dev_path <- Sys.getenv("HARSAT_DEV_PATH")
  if (isNamespaceLoaded("harsat")) {
    message("HARSAT: using the copy already loaded (", harsat_path(), ")")
  } else if (nzchar(dev_path)) {
    pkgload::load_all(dev_path, export_all = FALSE, quiet = TRUE)
    message("HARSAT: development copy loaded from ", dev_path)
  } else {
    if (!requireNamespace("harsat", quietly = TRUE)) {
      stop("HARSAT not found. Load it with devtools::load_all(), set HARSAT_DEV_PATH ",
           "in .Renviron to your local HARSAT checkout, or install the harsat package.",
           call. = FALSE)
    }
    message("HARSAT: installed package ", utils::packageVersion("harsat"))
  }
  invisible(harsat_version())
}

harsat_path <- function() getNamespaceInfo("harsat", "path")

## Version of HARSAT in use, for the run record ----
harsat_version <- function() {
  path <- harsat_path()
  desc <- read.dcf(file.path(path, "DESCRIPTION"))
  field <- function(f) if (f %in% colnames(desc)) unname(desc[1, f]) else NA_character_
  # A development copy is a git checkout; an installed package records the
  # GitHub commit it was installed from
  commit <- tryCatch(
    system2("git", c("-C", shQuote(path), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
    error = function(e) NA_character_, warning = function(w) NA_character_
  )
  if (length(commit) == 0 || is.na(commit[1])) commit <- field("RemoteSha")
  list(path = path, version = field("Version"), commit = commit[1])
}

## Run one assessment (a contributor or ALL) ----
# Saves the assessment before and after convergence fixes in
# output/<run>/<who>/assessment/, and returns the convergence log.
run_harsat <- function(cfg, who) {
  message("\n== HARSAT: ", who)
  settings <- cfg$harsat

  data <- harsat::read_data(
    compartment = "biota",
    purpose = "AMAP",
    contaminants = paste0(file_id(who), "_biota.csv"),
    stations = paste0(file_id(who), "_stations.csv"),
    data_dir = output_dir(cfg, who, "harsat_input", create = FALSE),
    data_format = "external",
    info_dir = here::here(settings$info_dir),
    oddity_dir = output_dir(cfg, who, "oddities"),
    control = list(region = list(id = settings$region_id))
  )
  data <- harsat::tidy_data(data)

  timeseries <- harsat::create_timeseries(
    data,
    determinands = unlist(settings$determinands),
    get_basis = get_basis_target(settings$target_basis)
  )

  assessment <- harsat::run_assessment(
    timeseries,
    AC = unlist(settings$AC),
    recent_trend = as.integer(settings$recent_trend),
    parallel = isTRUE(settings$parallel)
  )
  dir <- output_dir(cfg, who, "assessment")
  saveRDS(assessment, file.path(dir, paste0(file_id(who), "_assessment_unfixed.rds")))

  fixed <- fix_convergence(assessment)
  saveRDS(fixed$assessment, file.path(dir, paste0(file_id(who), "_assessment.rds")))
  dplyr::mutate(fixed$log, assessment = who, .before = 1)
}

## Basis for the assessment ----
# HARSAT's default converts all biota data to wet weight. Tissues in config
# pipeline.yml harsat: target_basis: are assessed on the basis given there
# instead, e.g. hair (HA) on dry weight only: hair has dry weight
# thresholds, and a wet weight basis makes no sense for hair. Data reported
# on another basis are converted by HARSAT where a dry weight % is
# available, and otherwise dropped (HARSAT reports how many). All other data
# as HARSAT's get_basis_default().
get_basis_target <- function(target) {
  target <- unlist(target)
  function(data, info) {
    new_basis <- harsat::get_basis_default(data, info)
    fixed <- unname(target[data$matrix])
    ifelse(is.na(fixed), new_basis, fixed)
  }
}

## HARSAT's built-in tables and figures ----
# output/<run>/<who>/tables/<who>_summary.csv and figs/harsat_figs/
write_harsat_outputs <- function(cfg, who) {
  assessment <- read_assessment(cfg, who)
  harsat::write_summary_table(
    assessment,
    output_file = paste0(file_id(who), "_summary.csv"),
    output_dir = output_dir(cfg, who, "tables"),
    extra_output = "power"
  )
  harsat::plot_assessment(
    assessment,
    output_dir = fresh_output_dir(cfg, who, "figs", "harsat_figs"),
    file_type = c("data", "index", "auxiliary"),
    file_format = "png"
  )
  invisible(assessment)
}

read_assessment <- function(cfg, who) {
  readRDS(file.path(output_dir(cfg, who, "assessment", create = FALSE),
                    paste0(file_id(who), "_assessment.rds")))
}

## HARSAT's html reports ----
# One html report per time series (HARSAT's report_assessment(): data and
# fitted model, statistical summaries, a short interpretation), from the
# saved assessment. Written to output/<run>/<who>/figs/harsat_reports/.
# About 1 MB and a few seconds per report. Needs HARSAT loaded, the
# packages rmarkdown and knitr, and pandoc (comes with RStudio).
# Returns the number of reports written.
write_harsat_reports <- function(cfg, who) {
  assessment <- read_assessment(cfg, who)
  n <- nrow(assessment$timeSeries)
  if (n == 0) return(0L)
  assessment <- limit_report_thresholds(assessment, unlist(cfg$harsat$html_report_AC))
  dir <- fresh_output_dir(cfg, who, "figs", "harsat_reports")
  message(who, ": writing ", n, " html reports to ", dir)
  harsat::report_assessment(assessment, output_dir = dir, max_report = n)
  n
}

# HARSAT's report template allows at most one threshold of each kind: NRC
# (or BAC), one environmental threshold (any other name) and one human
# health threshold. With all four AMAP thresholds (NRC, LRC, MRC, HRC) it
# stops with "multiple BACs, EACs or HQSs identified". The reports are
# therefore made from a copy of the assessment that keeps only the
# thresholds in `keep` (config harsat: html_report_AC:, e.g. NRC and LRC).
# The saved assessment and all other output keep all thresholds.
limit_report_thresholds <- function(assessment, keep) {
  if (is.null(keep)) return(assessment)
  assessment$info$AC <- intersect(assessment$info$AC, keep)
  assessment$assessment <- lapply(assessment$assessment, function(a) {
    if (is.null(a)) return(a)
    if (!is.null(a$AC)) a$AC <- a$AC[names(a$AC) %in% keep]
    if (!is.null(a$reference.values)) {
      a$reference.values <- a$reference.values[row.names(a$reference.values) %in% keep, , drop = FALSE]
    }
    a
  })
  assessment
}

check_report_tools <- function() {
  missing <- c("rmarkdown", "knitr")[!vapply(c("rmarkdown", "knitr"), requireNamespace,
                                                logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Install these packages for the html reports: ", toString(missing),
         "\n  install.packages(c(", toString(dQuote(missing, FALSE)), "))", call. = FALSE)
  }
  if (!rmarkdown::pandoc_available()) {
    stop("pandoc was not found. Run the script from RStudio (which includes pandoc), ",
         "or install pandoc (https://pandoc.org).", call. = FALSE)
  }
  invisible(TRUE)
}

## Copy of the information files, so the contributor can rerun HARSAT ----
copy_harsat_info <- function(cfg, who) {
  dir <- output_dir(cfg, who, "harsat_info")
  files <- list.files(here::here(cfg$harsat$info_dir), full.names = TRUE)
  file.copy(files, dir, overwrite = TRUE)
  invisible(dir)
}

## Convergence fixes ----
# For each time series that did not converge: diagnose why, then try the
# fixes in config/harsat/convergence_fixes.yml (those matching the diagnosis
# first), refitting only that series, and keep the first fix that converges.
fix_convergence <- function(assessment, fixes = read_convergence_fixes()) {
  empty_log <- data.frame(series = character(), diagnosis = character(),
                          tried = character(), resolved_with = character())
  logs <- lapply(harsat_not_converged(assessment), function(series) {
    diagnosis <- diagnose_convergence(assessment$assessment[[series]])
    tried <- character()
    for (fix in order_fixes(fixes, diagnosis)) {
      label <- fix_label(fix)
      tried <- c(tried, label)
      args <- c(list(assessment, subset = call("==", as.name("series"), series)), fix)
      updated <- suppressMessages(do.call(harsat::update_assessment, args))
      if (identical(updated$assessment[[series]]$convergence, 0L)) {
        assessment <<- updated
        return(data.frame(series = series, diagnosis = diagnosis,
                          tried = paste(tried, collapse = " | "), resolved_with = label))
      }
    }
    data.frame(series = series, diagnosis = diagnosis,
               tried = paste(tried, collapse = " | "), resolved_with = NA_character_)
  })
  list(assessment = assessment, log = do.call(rbind, c(list(empty_log), logs)))
}

harsat_not_converged <- function(assessment) {
  utils::capture.output(result <- harsat::check_assessment(assessment, save_result = TRUE))
  if (is.null(result)) character() else result$not_converged
}

read_convergence_fixes <- function() {
  yaml::read_yaml(here::here("config", "convergence_fixes.yml"))$fixes
}

# Why a series did not converge, using the same checks as HARSAT's
# check_convergence_lmm()
diagnose_convergence <- function(a, coeff_se_tol = 0.001) {
  if ("error" %in% names(a)) return("error")
  coeff <- a$coefficients
  random_id <- grepl("sd", row.names(coeff))
  fixed <- coeff[!random_id, , drop = FALSE]
  random <- coeff[random_id, , drop = FALSE]
  if (any(fixed$onBound)) return("fixed_bound")
  if (any(random$onBound & random$est > 0.0001)) return("random_bound")
  if (any(is.na(a$pred$se)) || any(is.na(fixed$se)) || min(fixed$se) < coeff_se_tol) {
    return("standard_error")
  }
  "other"
}

order_fixes <- function(fixes, diagnosis) {
  matching <- vapply(fixes, function(f) diagnosis %in% unlist(f$`for`), logical(1))
  lapply(c(fixes[matching], fixes[!matching]), function(f) f[names(f) != "for"])
}

fix_label <- function(fix) paste(names(fix), unlist(fix), sep = " = ", collapse = ", ")
