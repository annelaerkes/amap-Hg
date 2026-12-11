# Step 3: tables and figures from the HARSAT assessments ----
#
# Works on HARSAT's summary table (<who>_summary.csv) and assessment object
# (<who>_assessment.rds) from step 2. Based on Report_AMAP_test.R and
# HARSAT_nrm_functions.R (time series plots, group figures) and
# PFAS_trend_maps.Rmd (spreading of nearby stations, trend maps, trend
# summary). Settings: config/pipeline.yml postprocessing:.

## Display labels ----
# Codes not listed are shown as they are
determinand_label <- c(HG = "Hg", LNMEA = "Length", WTMEA = "Weight", AGMEA = "Age",
                       "DRYWT%" = "Dry weight", "LIPIDWT%" = "Lipid weight")
matrix_label <- c(MU = "muscle", LI = "liver", KI = "kidney", SB = "soft body",
                  EH = "egg content", ER = "egg", BL = "blood", FE = "feather",
                  HA = "hair", WO = "whole organism")
basis_label <- c(W = "ww", D = "dw", L = "lw")

# Age class (subseries) as text: AdultF -> "adult F", juvenile -> "juvenile",
# Undefined -> "undefined"
age_class_label <- function(x) {
  x <- tolower(gsub("([a-z])([A-Z])", "\\1 \\2", x))
  sub(" ([fm])$", " \\U\\1", x, perl = TRUE)
}

label_or_code <- function(x, table) {
  out <- unname(table[as.character(x)])
  ifelse(is.na(out), as.character(x), out)
}

## Summary table ----
read_summary <- function(cfg, who) {
  file <- file.path(output_dir(cfg, who, "tables", create = FALSE), paste0(file_id(who), "_summary.csv"))
  utils::read.csv(file, check.names = FALSE, na.strings = "", fileEncoding = "UTF-8-BOM")
}

# Adds biota group, display names, map symbol, risk category and trend
# category. Warns about species in the generic Fish/Fish subgroup (habitat
# unknown) and species without a biota group.
enrich_summary <- function(summary, cfg) {
  pp <- cfg$postprocessing
  species <- utils::read.csv(here::here(cfg$harsat$info_dir, "species.csv"),
                             fileEncoding = "UTF-8-BOM") |>
    dplyr::distinct(reference_species, .keep_all = TRUE) |>
    dplyr::select(species = reference_species, common_name, species_group, species_subgroup)
  groups <- utils::read.csv(here::here("config", "lookups", "biota_groups.csv"),
                            fileEncoding = "UTF-8-BOM")

  out <- summary |>
    dplyr::left_join(species, by = "species") |>
    dplyr::left_join(groups, by = c("species_group", "species_subgroup")) |>
    dplyr::mutate(
      biota_group = dplyr::coalesce(biota_group, "Other"),
      habitat_unknown = species_group %in% "Fish" & species_subgroup %in% "Fish",
      station_label = dplyr::coalesce(station_longname, station_name),
      station_short = short_station_names(station_code, station_name,
                                          pp$figures$label_chars %||% 18),
      species_label = dplyr::coalesce(common_name, species),
      risk_category = risk_category(mean_last_year, summary, unlist(cfg$harsat$AC),
                                    unlist(pp$risk_categories)),
      trend_category = trend_category(recent_change, p_recent_change, pp$alpha)
    )

  levels <- union(names(pp$groups), unique(out$biota_group))
  out$biota_group <- factor(out$biota_group, levels = levels)
  out$shape <- dplyr::coalesce(unlist(pp$groups)[as.character(out$biota_group)], 21)

  flag <- unique(out$species[out$habitat_unknown])
  if (length(flag)) {
    warning("Generic Fish/Fish subgroup in species.csv (marine or freshwater unknown): ",
            toString(flag), ". Set species_subgroup to Marine_fish or Freshwater_fish.",
            call. = FALSE)
  }
  other <- unique(out$species[out$biota_group == "Other"])
  if (length(other)) {
    warning("No biota group (config/lookups/biota_groups.csv), shown as Other: ",
            toString(other), call. = FALSE)
  }
  out
}

# Short station names for figure axes: from
# config/lookups/station_short_names.csv (station_code, short_name) if
# listed there, else the station name cut to `max_chars`
short_station_names <- function(code, name, max_chars) {
  file <- here::here("config", "lookups", "station_short_names.csv")
  short <- rep(NA_character_, length(code))
  if (file.exists(file)) {
    lookup_table <- utils::read.csv(file, fileEncoding = "UTF-8-BOM")
    short <- lookup_table$short_name[match(code, lookup_table$station_code)]
  }
  cut <- ifelse(nchar(name) > max_chars, paste0(trimws(substr(name, 1, max_chars - 1)), "…"), name)
  dplyr::coalesce(short, cut)
}

# Category of the fitted mean in the last year: below the first threshold,
# between thresholds, or above the last. NA if the series has no thresholds.
risk_category <- function(mean, summary, AC, labels) {
  stopifnot(length(labels) == length(AC) + 1)
  cols <- paste0(AC, "_value")
  thresholds <- as.matrix(summary[, intersect(cols, names(summary)), drop = FALSE])
  if (ncol(thresholds) == 0) return(factor(rep(NA, length(mean)), levels = labels))
  n_above <- rowSums(mean >= thresholds, na.rm = TRUE)
  no_threshold <- rowSums(!is.na(thresholds)) == 0 | is.na(mean)
  factor(ifelse(no_threshold, NA, labels[n_above + 1]), levels = labels)
}

trend_category <- function(change, p, alpha) {
  levels <- c("Significant increase", "Increase (not significant)",
              "Decrease (not significant)", "Significant decrease")
  out <- dplyr::case_when(
    is.na(change) | is.na(p) ~ NA_character_,
    change > 0 & p < alpha ~ levels[1],
    change > 0 ~ levels[2],
    change < 0 & p < alpha ~ levels[4],
    .default = levels[3]
  )
  factor(out, levels = levels)
}

## Tables ----
# One table per biota group and determinand: tables/<det>_<group>_table.csv
write_group_tables <- function(enriched, dir, determinands) {
  table <- enriched |>
    dplyr::filter(determinand %in% determinands) |>
    dplyr::arrange(biota_group, species, -station_latitude) |>
    dplyr::transmute(
      determinand, biota_group, country, station = station_label, species,
      years = paste(first_year_all, last_year, sep = "-"),
      n_year_all, n_year_fit,
      p_nonlinear_trend = round(p_nonlinear_trend, 3),
      p_linear_trend = round(p_linear_trend, 3),
      overall_change, p_overall_change = round(p_overall_change, 3),
      recent_change, p_recent_change = round(p_recent_change, 3), trend_category,
      detectable_trend,
      mean_last_year = signif(mean_last_year, 4), climit_last_year = signif(climit_last_year, 4),
      unit, basis, risk_category
    )
  files <- character()
  for (part in split(table, list(table$determinand, table$biota_group), drop = TRUE)) {
    name <- paste(part$determinand[1], file_safe(part$biota_group[1]), "table.csv", sep = "_")
    files <- c(files, file.path(dir, name))
    utils::write.csv(part, utils::tail(files, 1), row.names = FALSE, na = "")
  }
  invisible(files)
}

# Number and share of series per trend category, by determinand and biota
# group (based on trend_summary() in PFAS_trend_maps.Rmd)
trend_summary <- function(enriched, determinands) {
  enriched |>
    dplyr::filter(determinand %in% determinands) |>
    dplyr::mutate(trend_category = dplyr::coalesce(as.character(trend_category), "No trend estimate")) |>
    dplyr::count(determinand, biota_group, trend_category) |>
    dplyr::mutate(total = sum(n), share = round(n / total, 3), .by = c(determinand, biota_group)) |>
    dplyr::arrange(determinand, biota_group, trend_category)
}

file_safe <- function(x) gsub("[^A-Za-z0-9]+", "_", as.character(x))

## Time series plot ----
# `a`: one series' assessment (assessment$assessment[[series]]);
# `row`: that series' row in the enriched summary
ts_plot <- function(a, row) {
  obs <- a$data |>
    dplyr::mutate(censored = !is.na(censoring) & censoring != "")
  index <- a$annualIndex |>
    dplyr::mutate(value = exp(index), censored = !is.na(censoring) & censoring != "")
  ymax <- 1.5 * max(index$value, na.rm = TRUE)

  # Thresholds within the plotted range
  AC <- a$AC[!is.na(a$AC) & a$AC <= ymax]

  y_label <- paste0(label_or_code(row$determinand, determinand_label), " (", row$unit, " ",
                    label_or_code(row$basis, basis_label), ", ",
                    label_or_code(row$matrix, matrix_label), ")")

  p <- ggplot2::ggplot(mapping = ggplot2::aes(x = year))
  if (!is.null(a$pred)) {
    pred <- dplyr::mutate(a$pred, fit = exp(fit), lower = exp(ci.lower), upper = exp(ci.upper))
    p <- p +
      ggplot2::geom_ribbon(data = pred, ggplot2::aes(ymin = lower, ymax = upper),
                           fill = "grey50", alpha = 0.25) +
      ggplot2::geom_line(data = pred, ggplot2::aes(y = fit), colour = "grey20")
  }
  if (length(AC)) {
    p <- p +
      ggplot2::geom_hline(yintercept = AC, linetype = "dashed", colour = "#d73027") +
      ggplot2::annotate("text", x = -Inf, y = AC, label = names(AC), hjust = -0.2,
                        vjust = -0.4, size = 3, colour = "#d73027")
  }
  # Values above the axis (1.5 x the highest annual mean) are not drawn
  # themselves: a triangle at the top of the plot marks each year with at
  # least one such value
  above <- obs |>
    dplyr::filter(concentration > ymax) |>
    dplyr::distinct(year) |>
    dplyr::mutate(y = ymax * 0.97)
  if (nrow(above)) {
    p <- p +
      ggplot2::geom_point(data = above, ggplot2::aes(y = y), shape = 24, size = 2.2,
                          fill = "white", colour = "black")
  }

  # age class (subseries) in the title, where the series is split by age
  title <- paste(row$station_label, row$species_label, sep = " - ")
  subseries <- if ("subseries" %in% names(row)) as.character(row$subseries) else NA_character_
  if (!is.na(subseries) && subseries != "") title <- paste0(title, " (", age_class_label(subseries), ")")

  p +
    ggplot2::geom_point(data = obs, ggplot2::aes(y = concentration, colour = censored),
                        size = 0.8, alpha = 0.6) +
    ggplot2::geom_point(data = index, ggplot2::aes(y = value, colour = censored), size = 2) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "#FF6600"),
                                 labels = c(`FALSE` = "above LOQ", `TRUE` = "below LOQ/LOD"),
                                 name = NULL) +
    ggplot2::coord_cartesian(ylim = c(0, ymax)) +
    ggplot2::labs(x = NULL, y = y_label, title = title,
                  subtitle = paste0(row$species, ", ", row$country, " (", row$biota_group, ")")) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   plot.subtitle = ggplot2::element_text(face = "italic", size = 10))
}

write_ts_plots <- function(assessment, enriched, dir, fig) {
  files <- character()
  for (i in seq_len(nrow(enriched))) {
    row <- enriched[i, ]
    a <- assessment$assessment[[row$series]]
    if (is.null(a) || is.null(a$annualIndex) || nrow(a$annualIndex) == 0) next
    file <- file.path(dir, paste0(file_safe(row$series), ".png"))
    ggplot2::ggsave(file, ts_plot(a, row), width = fig$ts_width, height = fig$ts_height,
                    dpi = fig$dpi)
    files <- c(files, file)
  }
  invisible(files)
}

## Arctic base map ----
# Polar map, built once per run. `map` (config postprocessing: map: or
# map_rectangle:):
#   shape     "circle" (default): round map down to lat_min
#             "rectangle": frame given by extent_km (projected km from the pole)
#   crs       projection; lon_0 sets the meridian pointing down
#   lat_min   southern limit of the land layer (and of the circle)
#   colours   land, ocean, border (optional)
#   graticule TRUE: parallels every 10 and meridians every 30 degrees
arctic_basemap <- function(map) {
  s2 <- sf::sf_use_s2(FALSE)
  on.exit(suppressMessages(sf::sf_use_s2(s2)))
  world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
    sf::st_make_valid() |>
    sf::st_crop(c(xmin = -180, xmax = 180, ymin = map$lat_min - 5, ymax = 90)) |>
    sf::st_transform(map$crs) |>
    sf::st_make_valid()

  if (identical(map$shape, "rectangle")) {
    e <- map$extent_km
    xlim <- c(e$xmin, e$xmax) * 1000
    ylim <- c(e$ymin, e$ymax) * 1000
    frame <- sf::st_as_sfc(sf::st_bbox(c(xmin = xlim[1], ymin = ylim[1], xmax = xlim[2], ymax = ylim[2]),
                                       crs = sf::st_crs(map$crs)))
  } else {
    # radius: distance in projected units from the pole to lat_min
    radius <- abs(sf::st_coordinates(sf::st_transform(
      sf::st_sfc(sf::st_point(c(0, map$lat_min)), crs = 4326), map$crs))[1, "Y"])
    frame <- sf::st_buffer(sf::st_sfc(sf::st_point(c(0, 0)), crs = map$crs), radius, nQuadSegs = 90)
    xlim <- ylim <- c(-1, 1) * radius
  }
  world <- suppressWarnings(sf::st_intersection(sf::st_geometry(world), frame))

  graticule <- NULL
  if (isTRUE(map$graticule)) {
    graticule <- sf::st_graticule(lon = seq(-180, 150, 30), lat = seq(40, 80, 10), ndiscr = 500) |>
      sf::st_geometry() |>
      sf::st_transform(map$crs)
    graticule <- suppressWarnings(sf::st_intersection(graticule, frame))
  }

  colours <- utils::modifyList(list(land = "grey88", ocean = "white", border = "grey70"),
                               map$colours %||% list())
  list(world = world, frame = frame, graticule = graticule, crs = map$crs,
       xlim = xlim, ylim = ylim, aspect = diff(ylim) / diff(xlim), colours = colours, map = map)
}

# The base map with point layers on top
arctic_map <- function(base, ...) {
  col <- base$colours
  ggplot2::ggplot() +
    ggplot2::geom_sf(data = base$frame, fill = col$ocean, colour = "grey60") +
    (if (!is.null(base$graticule))
      ggplot2::geom_sf(data = base$graticule, colour = "grey65", linewidth = 0.2)) +
    ggplot2::geom_sf(data = base$world, fill = col$land, colour = col$border, linewidth = 0.2) +
    list(...) +
    ggplot2::coord_sf(crs = base$crs, xlim = base$xlim, ylim = base$ylim, expand = FALSE, datum = NA) +
    ggplot2::theme_void() +
    ggplot2::theme(legend.position = "bottom", legend.title.position = "top")
}

## Spread overlapping points ----
# Series closer to each other than cluster_km (including several series at
# the same station) are spread evenly on a circle around their centre, in
# their original direction from it, so all symbols stay visible. Complete
# linkage keeps a cluster within cluster_km, so a chain of stations along a
# coast is not drawn as one ring. Returns points in the map CRS.
spread_points <- function(data, base) {
  map <- base$map
  pts <- sf::st_as_sf(data, coords = c("station_longitude", "station_latitude"), crs = 4326,
                      remove = FALSE) |>
    sf::st_transform(base$crs)
  if (nrow(pts) < 2) return(pts)
  xy <- sf::st_coordinates(pts)
  cluster <- stats::cutree(stats::hclust(stats::dist(xy), method = "complete"),
                           h = map$cluster_km * 1000)
  new_xy <- xy
  for (cl in unique(cluster)) {
    idx <- which(cluster == cl)
    n <- length(idx)
    if (n == 1) next
    centre <- colMeans(xy[idx, , drop = FALSE])
    # keep the geographical arrangement; series at the same spot by species
    direction <- atan2(xy[idx, 2] - centre[2], xy[idx, 1] - centre[1])
    idx <- idx[order(round(direction, 3), pts$species[idx])]
    radius <- map$spread_km * 1000 * max(1, n / 6)
    angle <- pi + 2 * pi * (seq_len(n) - 1) / n
    new_xy[idx, ] <- cbind(centre[1] + radius * cos(angle), centre[2] + radius * sin(angle))
  }
  sf::st_geometry(pts) <- sf::st_sfc(lapply(seq_len(nrow(new_xy)), function(i) sf::st_point(new_xy[i, ])),
                                     crs = base$crs)
  pts
}

## Group figures ----
# Based on group_figure() in Report_AMAP_test.R, split in two figures:
#   map   one map per biota group, up to three per row
#   bars  one bar chart per biota group, species side by side and stations in
#         west-to-east order
# with one shared legend below each figure.
#   value          column for the bar height, e.g. "mean_last_year"
#   fill           column for the symbol and bar fill
#   fill_scale     fill scale, the same for all groups
#   outline        column for the symbol and bar outline colour, or NULL (black)
#   outline_scale  colour scale for `outline`
# Returns list(map, bars); each has a "height" attribute (inches).
group_figures <- function(data, base, value, value_label, fill, fill_scale,
                          outline = NULL, outline_scale = NULL, y_limits = NULL, width = 10) {
  # keep all fill and outline categories (for the legend), only groups with data
  data <- dplyr::filter(data, !is.na(.data[[value]])) |>
    dplyr::mutate(biota_group = droplevels(biota_group))
  if (nrow(data) == 0) return(NULL)
  groups <- levels(data$biota_group)
  labels <- paste0(letters[seq_along(groups)], ") ", groups)
  pad <- 0.8   # space (in bar widths) on each side of a species panel
  units <- vapply(groups, function(g) {
    d <- data[data$biota_group == g, ]
    nrow(d) + 2 * pad * dplyr::n_distinct(d$species)
  }, numeric(1))
  # one bar width (inches) for all groups; the group with the most bars fills
  # the figure width, but bars are at most 0.5 inch wide
  bar_unit <- min((width - 0.8) / max(units), 0.5)

  mapping <- if (is.null(outline)) ggplot2::aes(fill = .data[[fill]]) else
    ggplot2::aes(fill = .data[[fill]], colour = .data[[outline]])
  fixed <- if (is.null(outline)) list(colour = "black") else list()

  maps <- bars <- list()
  for (g in groups) {
    # one bar per series, stations west to east and a station's tissues next
    # to each other; the tissue is added to the label where a station has
    # more than one for the species
    d <- dplyr::filter(data, biota_group == g) |>
      dplyr::mutate(
        n_matrix = dplyr::n_distinct(matrix), .by = c(station_code, species)) |>
      dplyr::mutate(
        bar_label = ifelse(n_matrix > 1, paste0(station_short, " (", matrix, ")"), station_short),
        x = factor(series, levels = series[order(station_longitude, station_code, matrix)]))
    points <- do.call(ggplot2::geom_sf, c(list(data = spread_points(d, base), mapping = mapping,
                                               shape = d$shape[1], size = base$map$point_size %||% 4,
                                               stroke = 1), fixed))
    maps[[g]] <- arctic_map(base, points) + fill_scale + outline_scale +
      ggplot2::theme(plot.margin = ggplot2::margin(20, 5, 5, 5))

    columns <- do.call(ggplot2::geom_col, c(list(mapping = mapping, width = 0.6, linewidth = 0.6), fixed))
    bar <- ggplot2::ggplot(d, ggplot2::aes(x = x, y = .data[[value]])) +
      columns +
      ggplot2::facet_grid(. ~ species_label, scales = "free_x", space = "free_x",
                          labeller = ggplot2::labeller(species_label = ggplot2::label_wrap_gen(12))) +
      ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = pad),
                                labels = stats::setNames(d$bar_label, d$series)) +
      fill_scale + outline_scale +
      ggplot2::coord_cartesian(ylim = y_limits) +
      ggplot2::labs(x = NULL, y = value_label) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = "none",
                     plot.margin = ggplot2::margin(22, 5.5, 5.5, 5.5),
                     axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
                     strip.text.x = ggplot2::element_text(face = "italic"))
    g_width <- 0.8 + bar_unit * units[[g]]
    bars[[g]] <- cowplot::plot_grid(bar, NULL, nrow = 1, rel_widths = c(g_width, width - g_width))
  }

  legend <- shared_legend(data, fill, fill_scale, outline, outline_scale)
  maps <- lapply(maps, function(m) m + ggplot2::theme(legend.position = "none"))

  ncol <- min(length(groups), 3)
  map_rows <- ceiling(length(groups) / ncol)
  map_height <- width / ncol * map_rows * base$aspect
  map_fig <- cowplot::plot_grid(
    cowplot::plot_grid(plotlist = maps, ncol = ncol, labels = labels,
                       label_size = 12, hjust = 0, label_x = 0.01),
    legend, ncol = 1, rel_heights = c(map_height, 0.8))
  bar_height <- 2.8 * length(groups)
  bar_fig <- cowplot::plot_grid(
    cowplot::plot_grid(plotlist = bars, ncol = 1, labels = labels,
                       label_size = 12, hjust = 0, label_x = 0.01),
    legend, ncol = 1, rel_heights = c(bar_height, 0.8))
  list(map = structure(map_fig, height = map_height + 0.8),
       bars = structure(bar_fig, height = bar_height + 0.8))
}

# One legend for all panels, with every category of the fill (if discrete)
# and outline, also those not in the data
shared_legend <- function(data, fill, fill_scale, outline = NULL, outline_scale = NULL) {
  f <- data[[fill]]
  fill_data <- data.frame(v = if (is.factor(f)) factor(levels(f), levels = levels(f)) else
    range(f, na.rm = TRUE))
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data = fill_data, ggplot2::aes(x = 1, y = 1, fill = v),
                        shape = 21, size = 4, colour = "black") +
    fill_scale
  if (!is.null(outline)) {
    o <- data[[outline]]
    outline_data <- data.frame(o = factor(levels(o), levels = levels(o)))
    p <- p +
      ggplot2::geom_point(data = outline_data, ggplot2::aes(x = 1, y = 1, colour = o),
                          shape = 21, size = 4, stroke = 1.2, fill = "white") +
      outline_scale
  }
  p <- p + ggplot2::theme_void() +
    ggplot2::theme(legend.position = "bottom", legend.box = "horizontal",
                   legend.title.position = "top")
  cowplot::get_plot_component(p, "guide-box-bottom")
}

risk_colours <- function(labels) {
  stats::setNames(c("#1a9850", "#fee08b", "#fdae61", "#d73027", "#67001f")[seq_along(labels)], labels)
}

# Mean in the last year: bar height = mean, fill = risk category. Series
# without thresholds are shown in grey.
mean_figures <- function(data, base, pp, width) {
  labels <- unlist(pp$risk_categories)
  data$risk_fill <- as.character(data$risk_category)
  colours <- risk_colours(labels)
  if (any(is.na(data$risk_fill))) {
    data$risk_fill[is.na(data$risk_fill)] <- "No threshold"
    colours <- c(colours, "No threshold" = "grey85")
  }
  data$risk_fill <- factor(data$risk_fill, levels = names(colours))
  group_figures(
    data, base, "mean_last_year",
    paste0(label_or_code(data$determinand[1], determinand_label), ", mean last year (",
           data$unit[1], ")"),
    fill = "risk_fill",
    fill_scale = ggplot2::scale_fill_manual(values = colours, drop = FALSE,
                                            name = "Risk category (mean, last year)"),
    width = width
  )
}

# Recent change: one fill scale for all groups, centred on zero; black
# outline = significant
# `label`: what the change is, e.g. "recent change" or "change 2006-2025"
change_figures <- function(data, base, pp, width, label = "recent change") {
  # only series with a trend assessment (HARSAT gives no recent change or
  # p-value when there are too few years)
  data <- dplyr::filter(data, !is.na(recent_change), !is.na(p_recent_change))
  if (nrow(data) == 0) return(NULL)
  sig_levels <- paste0(c("p < ", "p >= "), pp$alpha)
  data$significant <- factor(ifelse(data$p_recent_change < pp$alpha, sig_levels[1], sig_levels[2]),
                             levels = sig_levels)
  lim <- c(-1, 1) * max(abs(data$recent_change), na.rm = TRUE)
  group_figures(
    data, base, "recent_change", paste0(label, " (% per year)"),
    fill = "recent_change",
    fill_scale = ggplot2::scale_fill_gradient2(low = "#08519C", mid = "#F7F7F7", high = "#ca0020",
                                               midpoint = 0, limits = lim,
                                               name = paste0(toupper(substr(label, 1, 1)),
                                                             substring(label, 2), " (% per year)")),
    outline = "significant",
    outline_scale = ggplot2::scale_colour_manual(values = stats::setNames(c("black", "grey55"), sig_levels),
                                                 name = "Trend", drop = FALSE),
    y_limits = lim, width = width
  )
}

## Trend map ----
# Based on plot_PFAS_arctic_map() in PFAS_trend_maps.Rmd: recent change on
# one map per biota group, outline = significant
# `label`: the title after the determinand, e.g. "recent change (up to 20 years)"
trend_map <- function(data, base, pp, recent_trend,
                      label = paste0("recent change (up to ", recent_trend, " years)")) {
  data <- dplyr::filter(data, !is.na(recent_change), !is.na(p_recent_change)) |> droplevels()
  if (nrow(data) == 0) return(NULL)
  pts <- do.call(rbind, lapply(split(data, data$biota_group, drop = TRUE), spread_points, base = base))
  sig_levels <- paste0(c("p < ", "p >= "), pp$alpha)
  pts$significant <- factor(ifelse(pts$p_recent_change < pp$alpha, sig_levels[1], sig_levels[2]),
                            levels = sig_levels)
  lim <- c(-1, 1) * max(abs(pts$recent_change), na.rm = TRUE)
  shapes <- stats::setNames(pts$shape, as.character(pts$biota_group))
  shapes <- shapes[!duplicated(names(shapes))]
  arctic_map(base,
             ggplot2::geom_sf(data = pts, ggplot2::aes(fill = recent_change, colour = significant,
                                                       shape = biota_group),
                              size = 0.875 * (base$map$point_size %||% 4), stroke = 0.9)) +
    ggplot2::scale_fill_gradient2(low = "#08519C", mid = "#F7F7F7", high = "#ca0020",
                                  midpoint = 0, limits = lim, name = "Change (% per year)") +
    ggplot2::scale_colour_manual(values = stats::setNames(c("black", "grey55"), sig_levels),
                                 name = "Trend", drop = FALSE) +
    ggplot2::scale_shape_manual(values = shapes, guide = "none") +
    ggplot2::facet_wrap(~biota_group, ncol = min(3, nlevels(pts$biota_group))) +
    ggplot2::labs(title = paste0(label_or_code(data$determinand[1], determinand_label), ": ", label)) +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 11, face = "bold"),
                   legend.direction = "horizontal")
}

trend_map_height <- function(data, width, aspect = 1) {
  n <- dplyr::n_distinct(data$biota_group[!is.na(data$recent_change) & !is.na(data$p_recent_change)])
  width / min(3, n) * ceiling(n / min(3, n)) * aspect + 1.5
}

## Bar charts by tissue ----
# Mean in the last year, split by biota group -> tissue -> species:
#   one row per group and tissue (bars in a row share the y-axis),
#   one panel per species within a row,
#   one bar per station and age class (subseries) within a panel, stations
#   west to east and the age classes in the order of
#   postprocessing: tissue_bars: age_classes (e.g. juvenile before adult).
# Groups in postprocessing: tissue_bars: own_figure get a figure each; the
# other groups share one. Returns a named list of figures (the name is used
# in the file name); each has a "height" attribute (inches).
mean_tissue_bars <- function(data, pp, width) {
  settings <- pp$tissue_bars
  classes <- unlist(settings$age_classes)

  colours <- risk_colours(unlist(pp$risk_categories))
  data <- dplyr::filter(data, !is.na(mean_last_year)) |>
    dplyr::mutate(
      risk_fill = dplyr::coalesce(as.character(risk_category), "No threshold"),
      tissue = label_or_code(matrix, matrix_label),
      subseries = if ("subseries" %in% names(data)) as.character(subseries) else NA_character_,
      class = factor(subseries, levels = union(classes, sort(unique(stats::na.omit(subseries))))),
      bar_label = ifelse(is.na(subseries), station_short,
                         paste0(station_short, " \u2013 ",
                                age_class_label(subseries)))
    )
  if (nrow(data) == 0) return(list())
  if (any(data$risk_fill == "No threshold")) colours <- c(colours, "No threshold" = "grey85")
  data$risk_fill <- factor(data$risk_fill, levels = names(colours))
  fill_scale <- function(guide = "none") {
    ggplot2::scale_fill_manual(values = colours, drop = FALSE, guide = guide,
                               name = "Risk category (mean, last year)")
  }

  groups <- levels(droplevels(data$biota_group))
  own <- intersect(unlist(settings$own_figure), groups)
  sets <- c(stats::setNames(as.list(own), tolower(file_safe(own))),
            list(other_groups = setdiff(groups, own)))
  sets <- sets[lengths(sets) > 0]

  pad <- 0.8   # space (in bar widths) on each side of a species panel
  lapply(sets, function(set) {
    d <- dplyr::filter(data, biota_group %in% set) |>
      dplyr::arrange(biota_group, tissue, species_label, station_longitude, station_code, class)
    d$row <- paste(d$biota_group, d$tissue, sep = " \u2013 ")
    rows <- unique(d$row)
    units <- vapply(rows, function(r) {
      x <- d[d$row == r, ]
      nrow(x) + 2 * pad * dplyr::n_distinct(x$species_label)
    }, numeric(1))
    bar_unit <- min((width - 0.9) / max(units), 0.45)

    plots <- lapply(rows, function(r) {
      x <- d[d$row == r, ]
      x$key <- factor(seq_len(nrow(x)))   # keeps the order of the bars
      p <- ggplot2::ggplot(x, ggplot2::aes(x = key, y = mean_last_year, fill = risk_fill)) +
        ggplot2::geom_col(width = 0.65, colour = "black", linewidth = 0.4) +
        ggplot2::facet_grid(. ~ species_label, scales = "free_x", space = "free_x",
                            labeller = ggplot2::labeller(species_label = ggplot2::label_wrap_gen(14))) +
        ggplot2::scale_x_discrete(labels = stats::setNames(x$bar_label, x$key),
                                  expand = ggplot2::expansion(add = pad)) +
        fill_scale() +
        ggplot2::labs(x = NULL, y = paste0(label_or_code(x$determinand[1], determinand_label), " (",
                                           x$unit[1], " ", label_or_code(x$basis[1], basis_label), ")")) +
        ggplot2::theme_minimal(base_size = 10) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
                       strip.text.x = ggplot2::element_text(face = "italic"),
                       plot.margin = ggplot2::margin(20, 5.5, 2, 5.5))
      row_width <- 0.9 + bar_unit * units[[r]]
      cowplot::plot_grid(p, NULL, nrow = 1, rel_widths = c(row_width, width - row_width))
    })
    body <- cowplot::plot_grid(plotlist = plots, ncol = 1,
                               labels = paste0(letters[seq_along(rows)], ") ", rows),
                               label_size = 11, hjust = 0, label_x = 0.01)
    legend <- shared_legend(d, "risk_fill", fill_scale(guide = "legend"))
    height <- 2.7 * length(rows)
    structure(cowplot::plot_grid(body, legend, ncol = 1, rel_heights = c(height, 0.8)),
              height = height + 0.8)
  })
}

## Trends over the whole series and the last years ----
# One row per series of the main assessment, with the trend from the main
# run next to the trend from a variant run on the last years only (e.g.
# last20). `main`, `variant`: enriched summary tables; `window`: the
# variant's years.
trends_full_and_variant <- function(main, variant, window, name) {
  w <- paste0(window$first_year, "-", window$last_year)
  v <- variant |>
    dplyr::transmute(series,
                     n_years_in_window = n_year_all,
                     change = recent_change, p_change = p_recent_change,
                     trend = as.character(trend_category))
  names(v)[-1] <- paste0(names(v)[-1], "_", name)
  main |>
    dplyr::transmute(series, biota_group = as.character(biota_group), country, station_code,
                     station_name = station_label, species, species_label, matrix,
                     subseries = if ("subseries" %in% names(main)) subseries else NA_character_,
                     basis, unit,
                     first_year = first_year_all, last_year, n_years = n_year_all,
                     overall_change, p_overall_change,
                     recent_change, p_recent_change, trend_recent = as.character(trend_category),
                     mean_last_year = signif(mean_last_year, 4),
                     risk_category = as.character(risk_category)) |>
    dplyr::mutate(!!paste0("window_", name) := w) |>
    dplyr::left_join(v, by = "series") |>
    dplyr::arrange(biota_group, species, station_name, matrix, subseries)
}
