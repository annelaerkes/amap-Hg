# HARSAT html reports ----
#
# One html report per time series, made by HARSAT's report_assessment()
# from the assessments saved in step 2 (no models are refitted). Run after
# step 2, when the reports are needed; it is not part of every run.
#
# Which assessments get reports: config/pipeline.yml harsat: html_reports:
# (e.g. the contributors, whose reports go back to the data providers). To
# run only some, set `report_who` first, e.g. report_who <- "SE".
#
# Output: output/<run>/<who>/figs/harsat_reports/<series>.html
# About 1 MB and a few seconds per report.
#
# Needs HARSAT, the packages rmarkdown and knitr, and pandoc. Run it from
# RStudio, which includes pandoc.

here::i_am("2_harsat/html_reports.R")
source(here::here("R", "pipeline.R"))
source(here::here("R", "harsat_run.R"))

cfg <- load_config()
check_report_tools()
harsat_info <- load_harsat()

who_all <- c(cfg$contributors, "ALL")
who_run <- if (exists("report_who")) report_who else unlist(cfg$harsat$html_reports)
unknown <- setdiff(who_run, who_all)
if (length(unknown)) stop("Not in this run: ", toString(unknown))

started <- Sys.time()
reports <- vapply(who_run, function(who) write_harsat_reports(cfg, who), integer(1))
minutes <- round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)

write_run_info(cfg, "html_reports", list(harsat = harsat_info, reports = as.list(reports)))
message("HTML reports done: ", paste(names(reports), reports, sep = " ", collapse = ", "),
        " (", minutes, " min)")
