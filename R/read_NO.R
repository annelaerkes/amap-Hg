# Norway (contributor NO) ----
#
# Mammal data exported from the Norwegian Polar Institute database
# (settings: config/contributors.yml NO:). One row per measurement, with
# Darwin Core-style column names: scientificName, matrix, base, sex,
# measurementType (THg), measurementValueInFloat, measurementUnit,
# eventDate, recordNumber, occurrenceID, ...
#
# Year: recordNumber identifies the animal: "date_ID" for polar bears and
# "trappingSeason_ID" for Arctic foxes (e.g. "1999-2000_36"; the trapping
# season lasts from November to March). For foxes the year always comes
# from the season, also where eventDate is given, so one fox series follows
# one rule: the second year of the season (1999-2000 -> 2000), as in the
# 2021 AMAP assessment (fox series from 1998, earliest season 1997-1998).
# Confirmed with the sampling dates in the updated file (December 2026):
# where a fox has a date, it falls in the second year of its season.
# Otherwise (polar bears) the year of eventDate, the sampling date.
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

  # Age (a number of years, or NA) and age rules per species
  # (settings$age_classes): animals outside the age limits are left out, and
  # where classes are defined (polar bear) the age class becomes the subseries
  age_text <- if ("age" %in% names(hg)) trimws(hg$age) else rep(NA_character_, nrow(hg))
  age <- suppressWarnings(as.numeric(age_text))
  unreadable <- is.na(age) & !is.na(age_text) & age_text != ""
  problem("age not a number (treated as no age)", toString(unique(age_text[unreadable])), sum(unreadable))
  classes <- no_age_class(age, hg$sex, species, settings$age_classes, settings$undefined_subseries)
  for (sp in unique(species[classes %in% "excluded"])) {
    problem(paste("excluded: outside the age limits for", sp), "", sum(classes %in% "excluded" & species == sp))
  }
  keep <- !classes %in% "excluded"
  hg <- hg[keep, ]; year <- year[keep]; species <- species[keep]; matrix <- matrix[keep]
  basis <- basis[keep]; unit <- unit[keep]; value <- value[keep]; age <- age[keep]
  classes <- classes[keep]

  base <- data.frame(
    country = settings$country, station_code = station$station_code, station_name = station$station_name,
    year = year, date = ifelse(is.na(hg$eventDate), NA_character_, substr(hg$eventDate, 1, 10)),
    species = species,
    sex = ifelse(tolower(hg$sex) %in% c("female", "f"), "F",
                 ifelse(tolower(hg$sex) %in% c("male", "m"), "M", "")),
    n_individual = 1L, sample = hg$occurrenceID, subseries = classes,
    censoring = "", uncertainty = NA_real_, unit_uncertainty = "",
    limit_detection = suppressWarnings(as.numeric(hg$levelOfDetection))
  )
  contaminants <- cbind(base, determinand = "HG", matrix = matrix, unit = unit, value = value, basis = basis)

  # biological variables (whole animal)
  weight <- suppressWarnings(as.numeric(hg$weightInGrams))
  length <- suppressWarnings(as.numeric(hg$lengthInCentimeters))
  bio <- dplyr::bind_rows(
    cbind(base, determinand = "WTMEA", matrix = "WO", unit = "g", value = weight, basis = "W"),
    cbind(base, determinand = "LNMEA", matrix = "WO", unit = "cm", value = length, basis = ""),
    cbind(base, determinand = "AGMEA", matrix = "WO", unit = "y", value = age, basis = "")
  ) |>
    dplyr::mutate(limit_detection = NA_real_)

  out <- dplyr::bind_rows(contaminants, bio) |>
    dplyr::filter(!is.na(value), !is.na(year), !is.na(matrix), !is.na(unit), !is.na(basis)) |>
    dplyr::distinct(sample, determinand, matrix, .keep_all = TRUE) |>
    dplyr::select(dplyr::all_of(c(harsat_variables, "subseries", "limit_detection"))) |>
    dplyr::arrange(species, year, sample, determinand)

  hg_out <- dplyr::filter(out, determinand == "HG")
  list(
    contaminants = out,
    stations = station,
    source = list(data_file = settings$data_file, hg_values = nrow(hg_out)),
    checks = list(
      series = dplyr::summarise(hg_out, values = dplyr::n(), n_years = dplyr::n_distinct(year),
                                first_year = min(year), last_year = max(year),
                                .by = c(station_name, species, matrix, basis, subseries)),
      problems = dplyr::bind_rows(problems)
    )
  )
}

## Age rules ----
# Per species in `rules` (settings$age_classes), all optional:
#   exclude_below  age below this: left out ("excluded"), e.g. polar bear cubs
#   keep_below     age at or above this: left out, e.g. Arctic fox: only
#                  ages below 3, as the data provider asked
#   adult_above    age classes: up to this "juvenile", above it "AdultF" /
#                  "AdultM" (or "adult" without sex); no age: `undefined`
#                  (e.g. "Undefined"). Without adult_above: no age classes.
#   no_age_adult   true: animals without an age count as adults instead of
#                  `undefined` (polar bears: few such samples, agreed with
#                  the data provider)
# Animals without an age are kept. Other species: NA (no subseries).
no_age_class <- function(age, sex, species, rules, undefined) {
  out <- rep(NA_character_, length(age))
  sx <- toupper(substr(trimws(dplyr::coalesce(sex, "")), 1, 1))
  adult <- ifelse(sx == "F", "AdultF", ifelse(sx == "M", "AdultM", "adult"))
  for (sp in names(rules)) {
    r <- rules[[sp]]
    i <- which(species == sp)
    if (!is.null(r$adult_above)) {
      no_age <- if (isTRUE(r$no_age_adult)) adult[i] else
        rep(if (is.null(undefined)) NA_character_ else undefined, length(i))
      out[i] <- dplyr::case_when(
        is.na(age[i]) ~ no_age,
        age[i] <= r$adult_above ~ "juvenile",
        .default = adult[i]
      )
    }
    too_young <- if (is.null(r$exclude_below)) FALSE else age[i] < r$exclude_below
    too_old <- if (is.null(r$keep_below)) FALSE else age[i] >= r$keep_below
    out[i][(too_young | too_old) %in% TRUE] <- "excluded"
  }
  out
}

## Year of sampling ----
# 1. a trapping season at the start of recordNumber ("yyyy-yyyy_...", Arctic
#    fox): its second year, whether or not there is an eventDate;
# 2. otherwise the year of eventDate;
# 3. otherwise a date at the start of recordNumber ("dd.mm.yyyy_...").
no_year <- function(event_date, record_number) {
  season <- regmatches(record_number, regexec("^([0-9]{4})-([0-9]{4})_", record_number))
  from_season <- vapply(season, function(m) if (length(m) == 3) as.integer(m[3]) else NA_integer_, integer(1))
  from_date <- suppressWarnings(as.integer(substr(event_date, 1, 4)))
  dated <- regmatches(record_number, regexec("^[0-9]{2}\\.[0-9]{2}\\.([0-9]{4})_", record_number))
  from_record <- vapply(dated, function(m) if (length(m) == 2) as.integer(m[2]) else NA_integer_, integer(1))
  dplyr::coalesce(from_season, from_date, from_record)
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
