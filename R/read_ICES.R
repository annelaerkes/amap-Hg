# ICES (DOME XHAT extraction, AMAP area) ----
#
# Biota data downloaded from the ICES DOME API (/XHAT/GetCFDataZip with
# is_amap_area = true), in HARSAT's "ICES" column format, and the ICES
# station dictionary (/XHAT/GetStationZip). Converted to the external format.
#
# Stations: records are matched to the station dictionary as in HARSAT's
# add_stations() for purpose = "AMAP" (control$add_stations method "both"):
#   - stations in the AMAP area, not deprecated, active in the sampling year
#   - countries in `by_name` are matched by station name, the others by
#     coordinates (the station polygon that contains the sample position;
#     the nearest station if several)
#   - replaced stations (station_replacedby) are replaced
# Additions to HARSAT (config contributors.yml ICES: station_matching:):
#   - `country_alias`: stations of other countries a data country may match
#     (e.g. Danish data at Greenland and Faroe Islands stations)
#   - `coordinate_fallback`: records not matched by name are tried by
#     coordinates
# Unmatched records are dropped and listed in the checks.
#
# Sample: tblbioid (the ICES biota record; links contaminants and biological
# variables, as in HARSAT). Countries in `exclude_countries` are dropped
# (e.g. Sweden, whose data come from the Swedish contributor).

# Lipid weight: LIPIDWT% if reported, else FATWT%, else EXLIP% (as HARSAT's
# OSPAR set-up)
ICES_lipid_params <- c("LIPIDWT%", "FATWT%", "EXLIP%")

## Reader called by the conform step ----
# `settings`: the ICES entry in config/contributors.yml
read_ICES <- function(settings) {
  raw <- load_ICES_file(here::here(settings$biota_file))
  raw$source <- "ICES extract"
  dictionary <- load_ICES_dictionary(here::here(settings$station_dictionary))

  # Data not yet in the ICES database (supplement_files:), for the years
  # the extract does not have
  supplements <- load_ICES_supplements(settings, raw)
  raw <- dplyr::bind_rows(raw, supplements$data)

  # Exclusions
  n0 <- nrow(raw)
  raw <- dplyr::filter(raw, !country %in% unlist(settings$exclude_countries))
  excluded_country <- n0 - nrow(raw)
  raw <- dplyr::filter(raw, !grepl("S", dplyr::coalesce(vflag, "")))   # suspect values
  raw <- dplyr::distinct(raw)                                          # exact duplicates

  determinands <- unlist(settings$determinands)
  contaminants <- dplyr::filter(raw, param %in% determinands)
  auxiliary <- dplyr::filter(raw, param %in% c(unlist(settings$auxiliary), ICES_lipid_params),
                             tblbioid %in% contaminants$tblbioid) |>
    ices_lipid()

  data <- dplyr::bind_rows(contaminants, auxiliary) |>
    dplyr::mutate(statn = trimws(statn),
                  species = dplyr::coalesce(worms_accepted_name, speci_name)) |>
    dplyr::filter(!is.na(species))

  matched <- ices_match_stations(data, dictionary, settings$station_matching)
  data <- dplyr::filter(matched$data, !is.na(station_code))
  stations <- ices_station_file(data, dictionary)
  # data country and name as in the station file
  data <- dplyr::select(data, -country) |>
    dplyr::left_join(dplyr::select(stations, station_code, country, dict_name = station_name),
                     by = "station_code") |>
    dplyr::mutate(statn_submitted = statn, statn = dict_name)

  out <- ices_to_harsat(data, settings)
  station_check <- ices_station_check(data, stations)
  stations <- dplyr::select(stations, -station_country)

  hg <- matched$data$param %in% determinands
  list(
    contaminants = out,
    stations = stations,
    source = list(biota_file = settings$biota_file, station_dictionary = settings$station_dictionary,
                  supplement_files = if (nrow(supplements$check)) paste0(
                    supplements$check$file, " (", supplements$check$status, ")") else "none",
                  raw_rows = n0, excluded_country_rows = excluded_country,
                  records_unmatched = sum(is.na(matched$data$station_code[hg])),
                  records_matched = sum(!is.na(matched$data$station_code[hg]))),
    checks = list(
      station_matching = matched$check,
      unmatched = dplyr::filter(matched$check, is.na(station_code)),
      stations = station_check,
      replicates = attr(out, "replicates"),
      supplements = supplements$check
    )
  )
}

## Supplement files ----
# Data in ICES format that are not in the ICES database yet (e.g. the
# newest years, before submission). settings$supplement_files: a list of
# {file, country}. Each file is a flat table, one row per measurement, with
# the ICES field codes as column names (RLABO, MYEAR, STATN, LATIT, LONGI,
# SDATE, SPECI, SMPNO, SUBNO, MATRX, PARAM, MUNIT, BASIS, VALUE, ...);
# separated by ";" or ",", decimal comma or point.
#
# The records are added to the extract before the station matching, so
# they continue the same time series. Years the extract already has for
# the country are skipped: when a new extract includes them, it takes over.
# Returns list(data = records in the extract's format, check = one row per file).
load_ICES_supplements <- function(settings, extract) {
  data <- list()
  check <- list()
  for (entry in settings$supplement_files) {
    file <- real_or_masked_file(here::here(entry$file), "ICES supplement")
    if (is.na(file)) {
      message("ICES supplement: ", entry$file, " not found - skipped")
      check[[length(check) + 1]] <- data.frame(file = entry$file, country = entry$country,
                                               status = "file not found", records = 0L)
      next
    }
    x <- ices_read_supplement(file, entry$country)
    in_extract <- unique(extract$myear[extract$country %in% entry$country])
    skipped <- intersect(unique(x$myear), in_extract)
    x <- dplyr::filter(x, !myear %in% in_extract)
    data[[length(data) + 1]] <- x
    check[[length(check) + 1]] <- data.frame(
      file = entry$file, country = entry$country,
      status = if (nrow(x)) paste("used for", toString(sort(unique(x$myear)))) else "not used",
      records = nrow(x),
      hg_records = sum(x$param == "HG"),
      years_skipped_in_extract = toString(sort(skipped)),
      read_from = basename(file))
  }
  list(data = dplyr::bind_rows(data), check = dplyr::bind_rows(check))
}

ices_read_supplement <- function(file, country) {
  first <- readLines(file, n = 1, encoding = "latin1", warn = FALSE)
  sep <- if (lengths(regmatches(first, gregexpr(";", first))) >
             lengths(regmatches(first, gregexpr(",", first)))) ";" else ","
  x <- utils::read.table(file, sep = sep, header = TRUE, quote = "\"", colClasses = "character",
                         na.strings = c("NA", ""), fileEncoding = "latin1", comment.char = "",
                         check.names = FALSE, fill = TRUE)
  names(x) <- tolower(names(x))
  needed <- c("myear", "statn", "latit", "longi", "speci", "smpno", "subno", "matrx", "param",
              "munit", "basis", "value")
  missing <- setdiff(needed, names(x))
  if (length(missing)) stop("Columns missing in ", basename(file), ": ", toString(toupper(missing)))
  number <- function(name) {
    if (!name %in% names(x)) return(rep(NA_real_, nrow(x)))
    suppressWarnings(as.numeric(sub(",", ".", x[[name]], fixed = TRUE)))
  }
  text <- function(name) if (name %in% names(x)) x[[name]] else rep(NA_character_, nrow(x))
  myear <- as.integer(number("myear"))
  date <- text("sdate")
  date <- ifelse(grepl("^[0-9]{8}$", date),
                 paste(substr(date, 1, 4), substr(date, 5, 6), substr(date, 7, 8), sep = "-"), date)
  data.frame(
    country = country, source = paste("supplement:", basename(file)),
    mprog = text("mprog"), purpm = text("purpm"), rlabo = text("rlabo"),
    statn = text("statn"), myear = myear, date = date,
    latitude = number("latit"), longitude = number("longi"),
    speci_name = text("speci"), worms_accepted_name = NA_character_,
    sexco = text("sexco"), stage = text("stage"), noinp = text("noinp"),
    param = toupper(text("param")), matrx = text("matrx"), basis = text("basis"),
    value = number("value"), munit = tolower(text("munit")),
    detli = number("detli"), lmqnt = number("lmqnt"), uncrt = number("uncrt"), metcu = text("metcu"),
    qflag = text("qflag"), vflag = text("vflag"),
    smpno = text("smpno"), subno = text("subno"),
    # no ICES database ID yet: sample = year + sample + subsample number
    tblbioid = paste0("S", myear, "-", text("smpno"), "-", text("subno")),
    .year = dplyr::coalesce(suppressWarnings(as.integer(substr(date, 1, 4))), myear)
  )
}

## Read the extraction (zip or txt) ----
read_ICES_table <- function(file) {
  if (grepl("\\.zip$", file)) {
    name <- grep("_data_", utils::unzip(file, list = TRUE)$Name, value = TRUE)
    if (length(name) != 1) stop("No single *_data_* file in ", file)
    con <- unz(file, name)
  } else {
    con <- file
  }
  as.data.frame(readr::read_delim(con, delim = "\t", col_types = readr::cols(.default = "c"),
                                  na = c("", "NA"), quote = "", progress = FALSE))
}

load_ICES_file <- function(file) {
  out <- read_ICES_table(file)
  for (n in c("value", "latitude", "longitude", "detli", "lmqnt", "uncrt")) {
    out[[n]] <- suppressWarnings(as.numeric(out[[n]]))
  }
  dplyr::mutate(out, myear = as.integer(myear), param = toupper(param), munit = tolower(munit),
                # year used to check that a station is active (as HARSAT: the
                # year of the sampling date, else the monitoring year)
                .year = dplyr::coalesce(as.integer(substr(date, 1, 4)), myear))
}

## Station dictionary: AMAP area, not deprecated ----
load_ICES_dictionary <- function(file) {
  out <- read_ICES_table(file) |>
    dplyr::filter(is_amap_area %in% "TRUE", station_deprecated %in% "FALSE") |>
    dplyr::mutate(
      station_name = trimws(station_name),
      from = as.integer(substr(station_activefromdate, 1, 4)),
      until = as.integer(substr(station_activeuntildate, 1, 4)),
      station_latitude = as.numeric(station_latitude),
      station_longitude = as.numeric(station_longitude)
    )
  out <- sf::st_as_sf(out, wkt = "station_geometry", crs = 4326, remove = FALSE)
  ok <- sf::st_is_valid(out)
  if (any(!ok)) {
    fixed <- try(sf::st_make_valid(out), silent = TRUE)
    if (inherits(fixed, "try-error")) {
      warning("Invalid station polygons dropped: ", toString(out$station_code[!ok]), call. = FALSE)
      out <- out[ok, ]
    } else {
      out <- fixed
    }
  }
  out
}

## Match records to dictionary stations ----
# Returns list(data = data with station_code, check = one row per submitted
# station name / position and the station it matched)
ices_match_stations <- function(data, dictionary, rules) {
  by_name <- unlist(rules$by_name)
  alias <- rules$country_alias
  allowed <- function(country) c(country, unlist(alias[[country]]))
  dict <- sf::st_drop_geometry(dictionary)
  active <- function(d, year) (d$from <= year & (is.na(d$until) | d$until >= year)) %in% TRUE

  keys <- dplyr::distinct(data, country, statn, latitude, longitude, .year) |>
    dplyr::mutate(station_code = NA_character_, method = NA_character_)

  # By name
  name_rows <- which(keys$country %in% by_name & !is.na(keys$statn))
  for (i in name_rows) {
    k <- keys[i, ]
    cand <- dict[dict$station_country %in% allowed(k$country) & dict$station_name %in% k$statn &
                   active(dict, k$.year), ]
    if (nrow(cand) > 1 && !is.na(k$latitude)) {
      cand <- cand[which.min(distance_km(k$latitude, k$longitude,
                                         cand$station_latitude, cand$station_longitude)), ]
    }
    if (nrow(cand) >= 1) {
      keys$station_code[i] <- cand$station_code[1]
      keys$method[i] <- if (nrow(cand) == 1) "name" else "name (several, first used)"
    }
  }

  # By coordinates: the other countries, and (fallback) names not matched
  coord_rows <- which(is.na(keys$station_code) & !is.na(keys$latitude) & !is.na(keys$longitude) &
                        (!keys$country %in% by_name | isTRUE(rules$coordinate_fallback)))
  if (length(coord_rows)) {
    pts <- sf::st_as_sf(keys[coord_rows, ], coords = c("longitude", "latitude"), crs = 4326)
    hits <- sf::st_intersects(pts, dictionary)
    for (j in seq_along(coord_rows)) {
      i <- coord_rows[j]
      k <- keys[i, ]
      cand <- dict[hits[[j]], ]
      cand <- cand[cand$station_country %in% allowed(k$country) & active(cand, k$.year), ]
      if (nrow(cand) == 0) next
      if (nrow(cand) > 1) {
        d <- distance_km(k$latitude, k$longitude, cand$station_latitude, cand$station_longitude)
        cand <- cand[d == min(d), ]
        cand <- cand[cand$station_code == max(cand$station_code), ]
      }
      keys$station_code[i] <- cand$station_code[1]
      keys$method[i] <- if (k$country %in% by_name) "coordinates (name not found)" else "coordinates"
    }
  }

  # Replaced stations (one level, as HARSAT)
  replaced <- stats::setNames(dict$station_replacedby, dict$station_code)
  new <- unname(replaced[keys$station_code])
  keys$replaced_from <- ifelse(is.na(new), NA_character_, keys$station_code)
  keys$station_code <- dplyr::coalesce(new, keys$station_code)

  data <- dplyr::left_join(data, dplyr::select(keys, country, statn, latitude, longitude, .year,
                                               station_code, method),
                           by = c("country", "statn", "latitude", "longitude", ".year"))

  check <- data |>
    dplyr::summarise(records = dplyr::n(),
                     species = paste(sort(unique(species)), collapse = "; "),
                     first_year = min(myear), last_year = max(myear),
                     .by = c(country, statn, station_code, method, source)) |>
    dplyr::left_join(dplyr::select(dict, station_code, dictionary_name = station_name),
                     by = "station_code") |>
    dplyr::arrange(country, statn, station_code)
  list(data = data, check = check)
}

## Station file from the dictionary ----
# One row per matched station. The country is that of the data (e.g.
# Denmark for a Greenland station), as HARSAT's external format needs data
# and stations with the same country.
ices_station_file <- function(data, dictionary) {
  data_country <- data |>
    dplyr::count(station_code, country) |>
    dplyr::slice_max(n, n = 1, with_ties = FALSE, by = station_code) |>
    dplyr::select(station_code, country)
  sf::st_drop_geometry(dictionary) |>
    dplyr::filter(station_code %in% data$station_code) |>
    dplyr::inner_join(data_country, by = "station_code") |>
    dplyr::transmute(country, station_code, station_name, station_longname,
                     station_latitude, station_longitude, amap_arctic_lme,
                     station_type = NA_character_, waterbody_type = station_wltyp,
                     station_country)
}

## Check: records and spread of sample positions per station ----
ices_station_check <- function(data, stations) {
  data |>
    dplyr::left_join(dplyr::select(stations, station_code, station_latitude, station_longitude),
                     by = "station_code") |>
    dplyr::mutate(km = distance_km(latitude, longitude, station_latitude, station_longitude)) |>
    dplyr::summarise(
      records = dplyr::n(),
      submitted_names = paste(sort(unique(stats::na.omit(statn_submitted))), collapse = "; "),
      species = paste(sort(unique(species)), collapse = "; "),
      first_year = min(myear), last_year = max(myear), n_years = dplyr::n_distinct(myear),
      max_km_from_station = suppressWarnings(round(max(km, na.rm = TRUE))),
      .by = station_code
    ) |>
    dplyr::right_join(stations, by = "station_code") |>
    dplyr::relocate(country, station_code, station_name) |>
    dplyr::arrange(country, -station_latitude)
}

## One lipid weight per sample and matrix ----
ices_lipid <- function(aux) {
  lipid <- dplyr::filter(aux, param %in% ICES_lipid_params) |>
    dplyr::mutate(.rank = match(param, ICES_lipid_params)) |>
    dplyr::filter(.rank == min(.rank), .by = c(tblbioid, matrx)) |>
    dplyr::mutate(param = "LIPIDWT%") |>
    dplyr::select(-.rank)
  dplyr::bind_rows(dplyr::filter(aux, !param %in% ICES_lipid_params), lipid)
}

## ICES columns -> HARSAT external format ----
ices_to_harsat <- function(data, settings) {
  out <- data |>
    dplyr::transmute(
      country, station_code, station_name = statn, year = myear, date,
      species,
      sex = sexco,
      n_individual = suppressWarnings(as.integer(noinp)),
      subseries = if (isTRUE(settings$use_stage)) stage else NA_character_,
      sample = tblbioid,
      determinand = param, matrix = matrx, unit = munit, value, basis,
      censoring = dplyr::case_when(
        is.na(qflag) ~ "",
        grepl("D", qflag) ~ "D",
        grepl("Q", qflag) ~ "Q",
        grepl("<", qflag) ~ "<",
        .default = ""
      ),
      limit_detection = detli, limit_quantification = lmqnt,
      uncertainty = uncrt,
      unit_uncertainty = dplyr::if_else(is.na(uncrt), "", dplyr::coalesce(metcu, ""))
    ) |>
    dplyr::filter(!is.na(value))

  # Several values per sample, determinand and matrix: keep one basis (W if
  # reported, else the first), then average replicate analyses with the
  # same unit; if units differ, keep the first unit
  out <- out |>
    dplyr::mutate(.keep_basis = if ("W" %in% basis) "W" else dplyr::first(basis),
                  .by = c(sample, determinand, matrix)) |>
    dplyr::filter(dplyr::coalesce(basis, "") == dplyr::coalesce(.keep_basis, "")) |>
    dplyr::filter(unit == dplyr::first(unit), .by = c(sample, determinand, matrix)) |>
    dplyr::select(-.keep_basis)
  replicates <- dplyr::count(out, sample, determinand, matrix) |> dplyr::filter(n > 1)
  out <- out |>
    dplyr::summarise(
      dplyr::across(c(country, station_code, station_name, year, date, species, sex,
                      n_individual, subseries, unit, basis, unit_uncertainty), dplyr::first),
      # censored only if all replicates are censored
      censoring = if (all(censoring != "")) dplyr::first(censoring) else "",
      value = mean(value),
      limit_detection = mean(limit_detection),
      limit_quantification = mean(limit_quantification),
      uncertainty = mean(uncertainty),
      .by = c(sample, determinand, matrix)
    ) |>
    dplyr::mutate(unit_uncertainty = dplyr::if_else(is.na(uncertainty), "", unit_uncertainty)) |>
    dplyr::select(dplyr::all_of(c(harsat_variables, "subseries", "limit_detection",
                                  "limit_quantification"))) |>
    dplyr::arrange(station_code, year, sample, determinand)
  attr(out, "replicates") <- dplyr::count(replicates, determinand, matrix, name = "samples_averaged")
  out
}
