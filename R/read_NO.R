# Norway (contributor NO) ----
#
# Mammal data exported from the Norwegian Polar Institute database
# (settings: config/contributors.yml NO:). One row per measurement, with
# Darwin Core-style column names: scientificName, matrix, base, sex,
# measurementType (THg), measurementValueInFloat, measurementUnit,
# eventDate, recordNumber, occurrenceID, ...
#
# Year: the year of eventDate. Where there is no eventDate (Arctic fox),
# recordNumber starts with the trapping season, e.g. "1999-2000_36"; the
# second year of the season is used (1999-2000 -> 2000), as in the 2021
# AMAP assessment (fox series from 1998, earliest season 1997-1998).
# The `year` and `month` columns of the export contain only "TRUE" and are
# not used; measurementDeterminedDate is the date of analysis, not of
# sampling, and is not used either.
#
# Station: all records at one station (settings$station, from the AMAP
# station list), as in the 2021 assessment.

## Reader called by the conform step ----
# `settings`: the NO entry in config/contributors.yml
read_NO <- function(settings) {
  file <- real_or_masked_file(here::here(settings$data_file), "NO")
  if (is.na(file)) stop("NO: data file not found: ", settings$data_file)
  raw <- utils::read.csv(file, colClasses = "character", na.strings = c("", "NA"),
                         fileEncoding = "UTF-8", check.names = FALSE)
  station <- no_station(settings)
  problems <- list()
  problem <- function(what, value, rows) {
    if (rows > 0) problems[[length(problems) + 1]] <<- data.frame(problem = what, value = value, rows = rows)
  }

  hg <- dplyr::filter(raw, measurementType %in% unlist(settings$hg_types))
  problem("measurement type not read", toString(setdiff(unique(raw$measurementType), unlist(settings$hg_types))),
          nrow(raw) - nrow(hg))

  year <- no_year(hg$eventDate, hg$recordNumber)
  problem("no year (no eventDate, no season or date in recordNumber)",
          paste(utils::head(hg$recordNumber[is.na(year)], 5), collapse = "; "), sum(is.na(year)))

  species <- dplyr::coalesce(unname(unlist(settings$species_names)[hg$scientificName]), hg$scientificName)
  matrix <- unname(unlist(settings$tissues)[tolower(hg$matrix)])
  problem("unknown tissue", toString(unique(hg$matrix[is.na(matrix)])), sum(is.na(matrix)))
  basis <- unname(c(ww = "W", dw = "D", lw = "L")[tolower(hg$base)])
  problem("unknown basis", toString(unique(hg$base[is.na(basis)])), sum(is.na(basis)))
  unit <- unname(unlist(settings$units)[hg$measurementUnit])
  problem("unknown unit", toString(unique(hg$measurementUnit[is.na(unit)])), sum(is.na(unit)))
  value <- suppressWarnings(as.numeric(dplyr::coalesce(hg$measurementValueInFloat, hg$measurementValue)))
  problem("value not a number", "", sum(is.na(value)))

  base <- data.frame(
    country = settings$country, station_code = station$station_code, station_name = station$station_name,
    year = year, date = ifelse(is.na(hg$eventDate), NA_character_, substr(hg$eventDate, 1, 10)),
    species = species,
    sex = ifelse(tolower(hg$sex) %in% c("female", "f"), "F",
                 ifelse(tolower(hg$sex) %in% c("male", "m"), "M", "")),
    n_individual = 1L, sample = hg$occurrenceID,
    censoring = "", uncertainty = NA_real_, unit_uncertainty = "",
    limit_detection = suppressWarnings(as.numeric(hg$levelOfDetection))
  )
  contaminants <- cbind(base, determinand = "HG", matrix = matrix, unit = unit, value = value, basis = basis)

  # biological variables (whole animal)
  weight <- suppressWarnings(as.numeric(hg$weightInGrams))
  length <- suppressWarnings(as.numeric(hg$lengthInCentimeters))
  bio <- dplyr::bind_rows(
    cbind(base, determinand = "WTMEA", matrix = "WO", unit = "g", value = weight, basis = "W"),
    cbind(base, determinand = "LNMEA", matrix = "WO", unit = "cm", value = length, basis = "")
  ) |>
    dplyr::mutate(limit_detection = NA_real_)

  out <- dplyr::bind_rows(contaminants, bio) |>
    dplyr::filter(!is.na(value), !is.na(year), !is.na(matrix), !is.na(unit), !is.na(basis)) |>
    dplyr::distinct(sample, determinand, matrix, .keep_all = TRUE) |>
    dplyr::select(dplyr::all_of(c(harsat_variables, "limit_detection"))) |>
    dplyr::arrange(species, year, sample, determinand)

  hg_out <- dplyr::filter(out, determinand == "HG")
  list(
    contaminants = out,
    stations = station,
    source = list(data_file = settings$data_file, hg_values = nrow(hg_out)),
    checks = list(
      series = dplyr::summarise(hg_out, values = dplyr::n(), n_years = dplyr::n_distinct(year),
                                first_year = min(year), last_year = max(year),
                                .by = c(station_name, species, matrix, basis)),
      problems = dplyr::bind_rows(problems)
    )
  )
}

## Year of sampling ----
# eventDate if given; otherwise from recordNumber: a trapping season
# "yyyy-yyyy_..." gives its second year, a date "dd.mm.yyyy_..." its year
no_year <- function(event_date, record_number) {
  from_date <- suppressWarnings(as.integer(substr(event_date, 1, 4)))
  season <- regmatches(record_number, regexec("^([0-9]{4})-([0-9]{4})_", record_number))
  from_season <- vapply(season, function(m) if (length(m) == 3) as.integer(m[3]) else NA_integer_, integer(1))
  dated <- regmatches(record_number, regexec("^[0-9]{2}\\.[0-9]{2}\\.([0-9]{4})_", record_number))
  from_record <- vapply(dated, function(m) if (length(m) == 2) as.integer(m[2]) else NA_integer_, integer(1))
  dplyr::coalesce(from_date, from_season, from_record)
}

## The station, from the AMAP station list ----
no_station <- function(settings) {
  all <- utils::read.csv(here::here(settings$stations_file), check.names = FALSE,
                         na.strings = "", encoding = "UTF-8")
  station <- dplyr::filter(all, station_code == settings$station) |>
    dplyr::distinct(station_code, .keep_all = TRUE)
  if (nrow(station) != 1) stop("NO: station ", settings$station, " not in ", settings$stations_file)
  dplyr::transmute(station, country = settings$country, station_code, station_name,
                   station_latitude, station_longitude, amap_arctic_lme, station_longname,
                   station_type, waterbody_type)
}
