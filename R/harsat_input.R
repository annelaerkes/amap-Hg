# Shared helpers: contributor data -> HARSAT external format ----
#
# Each contributor has its own reader (R/read_<contributor>.R) that returns
# list(contaminants, stations, source): contaminants with the columns in
# `harsat_variables`, the station file, and a list describing the data
# source for the run record. The functions here are shared by all
# contributors: station files, code prefixes, checks and writing the files.

## HARSAT columns written for every contributor ----
harsat_variables <- c("country", "station_code", "station_name", "year", "date", "species",
                      "sex", "n_individual", "sample", "determinand", "matrix", "unit",
                      "value", "basis", "censoring", "uncertainty", "unit_uncertainty")

harsat_mandatory <- c("country", "station_code", "station_name", "year", "species",
                      "sample", "determinand", "matrix", "basis", "unit", "value")

station_mandatory <- c("country", "station_code", "station_name",
                       "station_latitude", "station_longitude")

## Look up values in a named vector (NA if not found) ----
lookup <- function(x, table) unname(table[as.character(x)])

file_safe <- function(x) gsub("[^A-Za-z0-9]+", "_", as.character(x))

## Contributor station file, limited to the stations of interest ----
load_stations <- function(file, stations = NULL) {
  out <- utils::read.csv(here::here(file), check.names = FALSE, na.strings = "",
                         encoding = "UTF-8")
  if (is.null(stations)) return(out)
  missing <- setdiff(stations, out$station_name)
  if (length(missing)) stop("Not in ", file, ": ", toString(missing))
  dplyr::filter(out, station_name %in% stations)
}

## Contributor prefix on station and sample codes ----
# Keeps codes unique when the contributors' data are combined, e.g. SE_ABIS
add_contributor_prefix <- function(input, contributor) {
  prefix <- function(x) paste(contributor, x, sep = "_")
  input$contaminants <- dplyr::mutate(input$contaminants, station_code = prefix(station_code),
                                      sample = prefix(sample))
  input$stations <- dplyr::mutate(input$stations, station_code = prefix(station_code))
  input
}

## Basic checks before HARSAT reads the files ----
check_harsat_input <- function(contaminants, stations) {
  missing_cols <- setdiff(harsat_mandatory, names(contaminants))
  if (length(missing_cols)) stop("Missing contaminant columns: ", toString(missing_cols))
  missing_cols <- setdiff(station_mandatory, names(stations))
  if (length(missing_cols)) stop("Missing station columns: ", toString(missing_cols))

  empty <- vapply(contaminants[harsat_mandatory[harsat_mandatory != "basis"]],
                  function(x) sum(is.na(x) | x == ""), integer(1))
  if (any(empty > 0)) stop("Empty mandatory values: ",
                           toString(paste(names(empty)[empty > 0], empty[empty > 0], sep = " = ")))

  if (anyDuplicated(stations$station_code)) stop("Duplicated station codes in the station file")
  unknown <- setdiff(contaminants$station_code, stations$station_code)
  if (length(unknown)) stop("Station codes not in the station file: ", toString(unknown))

  dups <- contaminants |>
    dplyr::count(sample, determinand, matrix) |>
    dplyr::filter(n > 1)
  if (nrow(dups)) stop(nrow(dups), " sample/determinand/matrix combinations occur more than once")

  invisible(TRUE)
}

## Write the HARSAT input for a contributor or ALL ----
# output/<run>/<who>/harsat_input/<who>_biota.csv and <who>_stations.csv.
# Blank (not NA) for missing values.
write_harsat_input <- function(cfg, input, who) {
  check_harsat_input(input$contaminants, input$stations)
  dir <- output_dir(cfg, who, "harsat_input")
  files <- file.path(dir, paste0(who, c("_biota.csv", "_stations.csv")))
  utils::write.csv(input$contaminants, files[1], na = "", row.names = FALSE, fileEncoding = "UTF-8")
  utils::write.csv(input$stations, files[2], na = "", row.names = FALSE, fileEncoding = "UTF-8")
  invisible(files)
}

## Combine the contributors' (prefixed) input into ALL ----
combine_harsat_input <- function(inputs) {
  list(
    contaminants = dplyr::bind_rows(lapply(inputs, `[[`, "contaminants")),
    stations = dplyr::bind_rows(lapply(inputs, `[[`, "stations"))
  )
}
