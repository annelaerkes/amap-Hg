# Greenland (contributor DK) ----
#
# Excel file with one sheet per species (settings: config/contributors.yml
# DK:). One row per animal (or per animal and tissue), measurements as
# columns:
#   wide sheets  element + tissue letter, e.g. HgM, HgL, HgK (muscle, liver,
#                kidney), dry weight % as dwM, dwL, dwK
#   long sheets  a `tissue` column and one column per element (Hg), dry
#                weight % as dw
# Only Hg is read, with dry weight %, length, weight and age as extra
# determinands. Only the year is given (no date), and there are no
# detection limits. Stations: the `loc` column, looked up in the AMAP
# station list.

## Reader called by the conform step ----
# `settings`: the DK entry in config/contributors.yml
read_DK <- function(settings) {
  stations <- dk_stations(settings)
  file <- here::here(settings$data_file)
  # Where the real file is not available, a masked copy (<name>_masked.xlsx:
  # same structure, random values; see tools/mask_data.R) is used instead
  masked <- sub("(\\.xlsx?)$", "_masked\\1", file)
  if (!file.exists(file) && file.exists(masked)) {
    message("DK: ", basename(file), " not found - using the MASKED copy ", basename(masked),
            " (random values, for testing only)")
    file <- masked
  }
  parts <- lapply(names(settings$sheets), function(sheet) {
    dk_read_sheet(file, sheet, settings$sheets[[sheet]], settings)
  })
  data <- dplyr::bind_rows(lapply(parts, `[[`, "data"))
  problems <- dplyr::bind_rows(lapply(parts, `[[`, "problems"))

  # stations
  unknown <- dplyr::filter(data, !loc %in% stations$loc)
  if (nrow(unknown)) {
    problems <- dplyr::bind_rows(problems, dplyr::count(unknown, sheet, problem = "unknown station",
                                                        value = loc, name = "rows"))
  }
  data <- dplyr::inner_join(data, dplyr::select(stations, loc, station_code, station_name), by = "loc")

  out <- data |>
    dplyr::mutate(country = settings$country, date = NA_character_, n_individual = NA_integer_,
                  censoring = "", uncertainty = NA_real_, unit_uncertainty = "") |>
    dplyr::select(dplyr::all_of(c(harsat_variables, "subseries"))) |>
    dplyr::arrange(station_code, species, year, sample, determinand)

  hg <- dplyr::filter(out, determinand == "HG")
  list(
    contaminants = out,
    stations = dplyr::select(stations, -loc),
    source = list(data_file = settings$data_file, hg_values = nrow(hg)),
    checks = list(
      series = dplyr::summarise(hg, values = dplyr::n(), n_years = dplyr::n_distinct(year),
                                first_year = min(year), last_year = max(year),
                                .by = c(station_name, species, matrix, basis, subseries)) |>
        dplyr::arrange(species, station_name, matrix, subseries),
      problems = problems
    )
  )
}

## Stations from the AMAP station list ----
# settings$stations: location name in the data -> station code in the list
dk_stations <- function(settings) {
  all <- utils::read.csv(here::here(settings$stations_file), check.names = FALSE,
                         na.strings = "", encoding = "UTF-8")
  codes <- unlist(settings$stations)
  missing <- setdiff(codes, all$station_code)
  if (length(missing)) stop("Not in ", settings$stations_file, ": ", toString(missing))
  all |>
    dplyr::filter(station_code %in% codes) |>
    dplyr::distinct(station_code, .keep_all = TRUE) |>
    dplyr::mutate(loc = names(codes)[match(station_code, codes)], country = settings$country) |>
    dplyr::select(loc, country, station_code, station_name, station_latitude, station_longitude,
                  amap_arctic_lme, station_longname, station_type, waterbody_type)
}

## One sheet -> long format ----
# `sheet_settings`: species, layout (wide/long) and the names of columns
# that differ between sheets. Returns list(data, problems).
dk_read_sheet <- function(file, sheet, sheet_settings, settings) {
  col <- function(name, default) sheet_settings[[name]] %||% default
  raw <- suppressMessages(readxl::read_excel(file, sheet = sheet, col_types = "text"))
  raw <- as.data.frame(raw)
  problems <- list()
  number <- function(x, what) {
    x[x %in% c("NA", "", ".", "?")] <- NA
    out <- suppressWarnings(as.numeric(sub(",", ".", x, fixed = TRUE)))
    bad <- !is.na(x) & is.na(out)
    if (any(bad)) {
      problems[[length(problems) + 1]] <<- data.frame(
        sheet = sheet, problem = paste("not a number:", what),
        value = paste(unique(x[bad]), collapse = "; "), rows = sum(bad))
    }
    out
  }
  get <- function(name) if (!is.null(name) && name %in% names(raw)) raw[[name]] else rep(NA_character_, nrow(raw))

  id <- get(col("id", "idno"))
  tissue_col <- get("tissue")
  base <- data.frame(
    sheet = sheet,
    obs = get("obs"),
    id = id,
    loc = trimws(get(col("loc", "loc"))),
    year = as.integer(number(get("year"), "year")),
    species = sheet_settings$species,
    sex = dk_sex(get("sex")),
    subseries = dk_subseries(get(sheet_settings$subseries), settings$undefined_subseries,
                             has_column = !is.null(sheet_settings$subseries))
  )
  # sample: sheet + animal ID; + row number where an ID occurs more than
  # once for the same tissue
  key <- paste(id, tissue_col)
  repeated <- key %in% key[duplicated(key)] | is.na(id)
  prefix <- sub("-.*$", "", sheet)
  base$sample <- ifelse(repeated, paste(prefix, id, base$obs, sep = "-"), paste(prefix, id, sep = "-"))

  # Hg and dry weight per tissue
  measurements <- list()
  add <- function(value, determinand, matrix, unit, basis) {
    measurements[[length(measurements) + 1]] <<- cbind(
      base, determinand = determinand, matrix = matrix, unit = unit, basis = basis, value = value)
  }
  basis_of <- function(matrix) unname(unlist(settings$basis[matrix])) %||% settings$basis$default
  if (identical(col("layout", "wide"), "wide")) {
    for (letter in names(settings$tissues)) {
      matrix <- settings$tissues[[letter]]
      hg <- paste0("Hg", letter)
      if (hg %in% names(raw)) {
        add(number(raw[[hg]], hg), "HG", matrix, settings$unit, basis_of(matrix))
      }
      dw <- paste0("dw", letter)
      if (dw %in% names(raw)) add(number(raw[[dw]], dw), "DRYWT%", matrix, "%", "W")
    }
  } else {
    matrix <- unname(unlist(settings$tissue_names)[tolower(trimws(tissue_col))])
    if (anyNA(matrix)) {
      problems[[length(problems) + 1]] <- data.frame(
        sheet = sheet, problem = "unknown tissue",
        value = paste(unique(tissue_col[is.na(matrix)]), collapse = "; "), rows = sum(is.na(matrix)))
    }
    basis <- vapply(matrix, function(m) if (is.na(m)) NA_character_ else basis_of(m), character(1))
    add(number(get("Hg"), "Hg"), "HG", matrix, settings$unit, basis)
    add(number(get("dw"), "dw"), "DRYWT%", matrix, "%", "W")
  }

  # Biological variables (whole animal)
  length <- number(get(col("length", "length")), "length")
  if (!is.null(sheet_settings$length_mm_above)) {
    # lengths above this value are taken to be in mm
    length <- ifelse(!is.na(length) & length > sheet_settings$length_mm_above, length / 10, length)
  }
  add(length, "LNMEA", "WO", "cm", "")
  add(number(get("weight"), "weight"), "WTMEA", "WO", col("weight_unit", "g"), "W")
  add(number(get("age"), "age"), "AGMEA", "WO", "y", "")

  data <- dplyr::bind_rows(measurements) |>
    dplyr::filter(!is.na(value), !is.na(matrix), !is.na(year)) |>
    # an animal with rows for several tissues has its length etc. once
    dplyr::distinct(sample, determinand, matrix, .keep_all = TRUE)
  # biological variables only for samples with Hg
  data <- dplyr::filter(data, sample %in% sample[determinand == "HG"])
  list(data = data, problems = dplyr::bind_rows(problems))
}

dk_sex <- function(x) {
  x <- toupper(substr(trimws(x), 1, 1))
  ifelse(x %in% c("F", "M"), x, "")
}

# Blank or "NA" becomes `undefined` (e.g. "Undefined"), so these animals
# form their own series: HARSAT deletes records without a subseries when
# other records of the series have one
dk_subseries <- function(x, undefined, has_column) {
  if (!has_column) return(rep(NA_character_, length(x)))
  x <- trimws(x)
  x[x %in% c("NA", "")] <- NA
  if (!is.null(undefined)) x[is.na(x)] <- undefined
  x
}
