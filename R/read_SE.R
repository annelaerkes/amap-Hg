# Sweden (Swedish Museum of Natural History, NRM) ----
#
# Data from the fmcom package (Swedish National Monitoring Programme for
# Contaminants). Conversion based on to_harsat_format() in
# NRM-MOC/fmcom-annual-report (R/harsat_input.R).

## HARSAT codes ----
SE_matrix_code <- c("Liver" = "LI", "Muscle" = "MU", "Soft tissue" = "SB", "Egg content" = "EH")
# Biological variables refer to the whole individual, shell or whole egg
SE_bio_matrix_code <- c(LI = "WO", MU = "WO", SB = "SH", EH = "ES")
SE_basis_from_unit <- c("ug.g-1.dw-1" = "D", "ng.g-1.dw-1" = "D", "ng.g-1.ww-1" = "W",
                        "ng.g-1.lw-1" = "L", "pg.g-1.lw-1" = "L", "ug.g-1.lw-1" = "L")
SE_harsat_unit <- c("ug.g-1.dw-1" = "ug/g", "ng.g-1.dw-1" = "ng/g", "ng.g-1.ww-1" = "ng/g",
                    "ng.g-1.lw-1" = "ng/g", "pg.g-1.lw-1" = "pg/g", "ug.g-1.lw-1" = "ug/g")
SE_censoring_code <- c("<LOQ" = "Q", "<LOD" = "D", "<LOQ or <LOD" = "Q", ">LOD, <LOQ" = "Q")
# fmcom contaminant names -> HARSAT determinand codes
SE_determinand_code <- c("Hg" = "HG")

## Reader called by the conform step ----
# `settings`: the SE entry in config/contributors.yml
read_SE <- function(settings) {
  stations <- load_stations(settings$stations_file, settings$stations)
  raw <- load_SE(settings$stations, settings$contaminants)
  list(contaminants = SE_to_harsat(raw, stations),
       stations = stations,
       source = list(fmcom = fmcom_version(), raw_rows = nrow(raw)))
}

## Read fmcom ----
load_SE <- function(stations, contaminants = "Hg") {
  fmcom::fmcom |>
    dplyr::filter(station_name %in% stations, contaminant %in% contaminants) |>
    dplyr::mutate(dplyr::across(dplyr::where(is.factor), as.character))
}

## fmcom -> HARSAT format ----
SE_to_harsat <- function(data, stations) {
  nrm <- data |>
    dplyr::left_join(dplyr::select(stations, station_name, country, station_code),
                     by = "station_name") |>
    dplyr::rename(n_individual = number_individuals, sample = sample_ID) |>
    dplyr::mutate(
      date = format(date, "%Y-%m-%d"),
      sex = dplyr::case_when(sex == "Female" ~ "F", sex == "Male" ~ "M", .default = "X"),
      matrix = dplyr::coalesce(lookup(organ, SE_matrix_code), organ),
      basis = lookup(unit, SE_basis_from_unit),
      unit = lookup(unit, SE_harsat_unit),
      censoring = dplyr::coalesce(lookup(LOQ_LOD, SE_censoring_code), ""),
      # fmcom's uncertainty is the labs' expanded uncertainty (U2, k = 2) in
      # the unit of the value; HARSAT halves it to a standard deviation
      unit_uncertainty = dplyr::if_else(is.na(uncertainty), "", "U2"),
      determinand = dplyr::coalesce(lookup(contaminant, SE_determinand_code), contaminant)
    )

  # Dry weight % and biological variables as extra determinands, linked to
  # the contaminant data by sample
  dry <- SE_aux(nrm, "dry_weight_percentage", "DRYWT%", "%", basis = "W")
  fat <- SE_aux(nrm, "fat_percentage", "LIPIDWT%", "%", basis = "W")
  length <- SE_aux(nrm, "total_length", "LNMEA", "cm", basis = "", bio_matrix = TRUE)
  weight <- SE_aux(nrm, "weight", "WTMEA", "g", basis = "W", bio_matrix = TRUE)
  age <- SE_aux(nrm, "age", "AGMEA", "y", basis = "", bio_matrix = TRUE) |>
    dplyr::filter(value != 0)

  nrm |>
    dplyr::select(dplyr::all_of(harsat_variables)) |>
    dplyr::bind_rows(dry, fat, length, weight, age) |>
    dplyr::arrange(station_code, year, sample, determinand)
}

SE_aux <- function(nrm, column, determinand, unit, basis, bio_matrix = FALSE) {
  out <- nrm |>
    dplyr::filter(!is.na(.data[[column]])) |>
    # .env: the function arguments, not the data columns with the same names
    dplyr::mutate(value = .data[[column]], determinand = .env$determinand,
                  unit = .env$unit, basis = .env$basis, censoring = "",
                  uncertainty = NA_real_, unit_uncertainty = "")
  if (bio_matrix) out$matrix <- lookup(out$matrix, SE_bio_matrix_code)
  out |>
    dplyr::select(dplyr::all_of(harsat_variables)) |>
    dplyr::distinct()
}

## Version of fmcom in use, for the run record ----
fmcom_version <- function() {
  desc <- utils::packageDescription("fmcom")
  list(version = desc$Version,
       commit = if (is.null(desc$RemoteSha)) "not installed from GitHub" else desc$RemoteSha)
}
