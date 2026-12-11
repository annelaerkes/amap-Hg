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

## Real data file, or its masked copy ----
# Data that may not be shared are kept out of some working copies of the
# project. Where the real file is missing but a masked copy
# (<name>_masked.<ext>: same structure, random or example values; see
# tools/mask_data.R) is there, the masked copy is used, with a message.
# Returns the path to use, or NA if neither file is there.
real_or_masked_file <- function(file, who) {
  if (file.exists(file)) return(file)
  masked <- sub("(\\.[A-Za-z0-9]+)$", "_masked\\1", file)
  if (file.exists(masked)) {
    message(who, ": ", basename(file), " not found - using the MASKED copy ", basename(masked),
            " (for testing only)")
    return(masked)
  }
  NA_character_
}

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
  files <- file.path(dir, paste0(file_id(who), c("_biota.csv", "_stations.csv")))
  utils::write.csv(input$contaminants, files[1], na = "", row.names = FALSE, fileEncoding = "UTF-8")
  utils::write.csv(input$stations, files[2], na = "", row.names = FALSE, fileEncoding = "UTF-8")
  invisible(files)
}

distance_km <- function(lat1, lon1, lat2, lon2) {
  rad <- pi / 180
  a <- sin((lat2 - lat1) * rad / 2)^2 +
    cos(lat1 * rad) * cos(lat2 * rad) * sin((lon2 - lon1) * rad / 2)^2
  6371 * 2 * asin(pmin(1, sqrt(a)))
}

## Fallback contributors ----
# A contributor with `fallback: {max_km: ...}` in config/contributors.yml
# (e.g. ICES) is used in ALL only where no other contributor has the
# series: its series (station x species x tissue, for the assessed
# determinands) is left out if another contributor has the same species and
# tissue at a station within max_km. Species are compared by their
# reference name in species.csv (e.g. Pusa hispida = Phoca hispida).
# Returns list(inputs = inputs for ALL, check = one row per series of the
# fallback contributors: kept or dropped, and the nearest matching series).
drop_fallback_series <- function(inputs, cfg) {
  determinands <- unlist(cfg$harsat$determinands)
  species <- utils::read.csv(here::here(cfg$harsat$info_dir, "species.csv"), fileEncoding = "UTF-8-BOM")
  reference <- stats::setNames(species$reference_species, species$submitted_species)

  series <- dplyr::bind_rows(lapply(names(inputs), function(code) {
    inputs[[code]]$contaminants |>
      dplyr::filter(determinand %in% determinands) |>
      dplyr::summarise(n_years = dplyr::n_distinct(year), first_year = min(year), last_year = max(year),
                       .by = c(station_code, species, matrix)) |>
      dplyr::left_join(dplyr::select(inputs[[code]]$stations, station_code, station_name,
                                     station_latitude, station_longitude), by = "station_code") |>
      dplyr::mutate(contributor = code,
                    reference_species = dplyr::coalesce(lookup(species, reference), species))
  }))

  is_fallback <- vapply(names(inputs), function(code) !is.null(cfg$contributor_settings[[code]]$fallback),
                        logical(1))
  others <- dplyr::filter(series, contributor %in% names(inputs)[!is_fallback])
  checks <- list()
  for (code in names(inputs)[is_fallback]) {
    max_km <- cfg$contributor_settings[[code]]$fallback$max_km
    own <- dplyr::filter(series, contributor == code)
    nearest <- lapply(seq_len(nrow(own)), function(i) {
      cand <- dplyr::filter(others, reference_species == own$reference_species[i], matrix == own$matrix[i])
      if (nrow(cand) == 0) return(data.frame(other_contributor = NA, other_station = NA, km = NA_real_))
      km <- distance_km(own$station_latitude[i], own$station_longitude[i],
                        cand$station_latitude, cand$station_longitude)
      j <- which.min(km)
      data.frame(other_contributor = cand$contributor[j], other_station = cand$station_name[j],
                 km = round(km[j]))
    })
    own <- dplyr::bind_cols(own, dplyr::bind_rows(nearest)) |>
      dplyr::mutate(status = ifelse(!is.na(km) & km <= max_km, "dropped from ALL", "kept"))
    checks[[code]] <- dplyr::select(own, contributor, station_code, station_name, species, matrix,
                                    n_years, first_year, last_year, status,
                                    other_contributor, other_station, km)

    dropped <- dplyr::filter(own, status != "kept")
    kept <- inputs[[code]]$contaminants |>
      dplyr::anti_join(dropped, by = c("station_code", "species", "matrix"))
    # auxiliary rows (e.g. length) of samples that no longer have a
    # contaminant value
    kept <- dplyr::filter(kept, sample %in% sample[determinand %in% determinands])
    inputs[[code]]$contaminants <- kept
    inputs[[code]]$stations <- dplyr::filter(inputs[[code]]$stations, station_code %in% kept$station_code)
  }
  list(inputs = inputs, check = dplyr::bind_rows(checks))
}

## Input for a variant: only the last years ----
# One window for all series: the `last_years` years up to the most recent
# year with data for the assessed determinands. Returns list(input, window).
variant_input <- function(input, variant, determinands) {
  years <- input$contaminants$year[input$contaminants$determinand %in% determinands]
  window <- as.integer(c(max(years) - variant$last_years + 1, max(years)))
  names(window) <- c("first_year", "last_year")
  input$contaminants <- dplyr::filter(input$contaminants,
                                      year >= window[["first_year"]], year <= window[["last_year"]])
  input$stations <- dplyr::filter(input$stations, station_code %in% input$contaminants$station_code)
  list(input = input, window = as.list(window))
}

# The window of a variant, as written by the conform step
read_variant_window <- function(cfg, who) {
  yaml::read_yaml(file.path(output_dir(cfg, who, "harsat_input", create = FALSE), "window.yml"))
}

## Combine the contributors' (prefixed) input into ALL ----
combine_harsat_input <- function(inputs) {
  list(
    contaminants = dplyr::bind_rows(lapply(inputs, `[[`, "contaminants")),
    stations = dplyr::bind_rows(lapply(inputs, `[[`, "stations"))
  )
}
