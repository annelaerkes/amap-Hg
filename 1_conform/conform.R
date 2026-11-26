# Step 1: contributor data -> HARSAT input files ----
#
# For each contributor in config/pipeline.yml: read and conform the data,
# prefix station and sample codes with the contributor code, check and write
#   output/<run>/<contributor>/harsat_input/<contributor>_biota.csv, _stations.csv
# Then the combined input for all contributors:
#   output/<run>/ALL/harsat_input/ALL_biota.csv, ALL_stations.csv

source(here::here("R", "pipeline.R"))
source(here::here("R", "harsat_input.R"))
for (f in list.files(here::here("R"), pattern = "^read_.*\\.R$", full.names = TRUE)) source(f)

cfg <- load_config()

inputs <- lapply(names(cfg$contributor_settings), function(code) {
  settings <- cfg$contributor_settings[[code]]
  input <- match.fun(settings$reader)(settings)
  input <- add_contributor_prefix(input, code)
  write_harsat_input(cfg, input, code)
  # Reader checks, e.g. the list of stations: output/<run>/<code>/checks/
  for (check in names(input$checks)) {
    utils::write.csv(input$checks[[check]],
                     file.path(output_dir(cfg, code, "checks"), paste0(check, ".csv")),
                     row.names = FALSE, na = "", fileEncoding = "UTF-8")
  }
  message(code, ": ", nrow(input$contaminants), " rows, ",
          nrow(input$stations), " stations")
  input
})
names(inputs) <- names(cfg$contributor_settings)

all <- combine_harsat_input(inputs)
write_harsat_input(cfg, all, "ALL")
message("ALL: ", nrow(all$contaminants), " rows, ", nrow(all$stations), " stations")
print(table(all$contaminants$station_code, all$contaminants$determinand))

write_run_info(cfg, "conform", list(
  contributors = lapply(inputs, function(x) c(
    x$source,
    list(rows = nrow(x$contaminants), stations = nrow(x$stations))
  ))
))
