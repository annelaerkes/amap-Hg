# AMAP Hg biota time series pipeline ----
#
# Settings: config/pipeline.yml (run name, contributors, HARSAT settings) and
# config/contributors.yml (one entry per data contributor).
# Output: output/<run>/<contributor or ALL>/

here::i_am("run.R")

# Step 1: contributor data -> HARSAT input files
source(here::here("1_conform", "conform.R"))

# Step 2: HARSAT assessment per contributor and for ALL
source(here::here("2_harsat", "run_harsat.R"))

# Step 3: tables and figures
source(here::here("3_postprocessing", "postprocess.R"))
