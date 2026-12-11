# Step 3: tables and figures ----
#
# For each contributor in config/pipeline.yml and for ALL, from the HARSAT
# summary table and assessment of step 2. Does not need HARSAT. Settings:
# config/pipeline.yml postprocessing:. To run only some, set `post_who`
# first, e.g. post_who <- "ALL".
#
# Output in output/<run>/<who>/:
#   tables/<who>_summary_groups.csv     HARSAT summary + biota group, risk and trend category
#   tables/<det>_<group>_table.csv      one table per determinand and biota group
#   tables/<who>_trend_summary.csv      number of series per trend category
#   figs/ts/<series>.png                time series plots
#   figs/maps/<det>_mean_map.png        mean in the last year by risk category: maps
#   figs/maps/<det>_mean_bars.png       ... and bar charts
#   figs/maps/<det>_mean_bars_<group>.png   the mean by group, tissue and species
#                                       (marine_mammals, birds, other_groups)
#   figs/maps/<det>_change_map.png      recent change: maps
#   figs/maps/<det>_change_bars.png     ... and bar charts
#   figs/maps/<det>_trend_map.png       recent change, one map per biota group
#   figs/maps/*_rect.png                the same maps on the rectangular map
#                                       (postprocessing: map_rectangle:)

source(here::here("R", "pipeline.R"))
source(here::here("R", "harsat_run.R"))   # read_assessment()
source(here::here("R", "postprocessing.R"))

cfg <- load_config()
pp <- cfg$postprocessing
fig <- pp$figures
who_all <- c(cfg$contributors, "ALL")
who_run <- if (exists("post_who")) post_who else who_all

# Circular maps, and (if set) the additional rectangular maps (*_rect.png),
# which take settings they do not give from map:
bases <- list(circle = arctic_basemap(pp$map))
if (!is.null(pp$map_rectangle)) {
  bases$rect <- arctic_basemap(utils::modifyList(pp$map, pp$map_rectangle))
}

for (who in who_run) {
  message("\n== Postprocessing: ", who)
  tables_dir <- output_dir(cfg, who, "tables")
  # figure folders are emptied first, so no plots of old series stay behind
  maps_dir <- fresh_output_dir(cfg, who, "figs", "maps")

  enriched <- enrich_summary(read_summary(cfg, who), cfg)
  utils::write.csv(enriched, file.path(tables_dir, paste0(who, "_summary_groups.csv")),
                   row.names = FALSE, na = "")
  write_group_tables(enriched, tables_dir, unlist(pp$determinands))
  utils::write.csv(trend_summary(enriched, unlist(pp$determinands)),
                   file.path(tables_dir, paste0(who, "_trend_summary.csv")), row.names = FALSE)

  ts_files <- write_ts_plots(read_assessment(cfg, who), enriched,
                             fresh_output_dir(cfg, who, "figs", "ts"), fig)

  for (det in unlist(pp$determinands)) {
    d <- dplyr::filter(enriched, determinand == det)
    if (nrow(d) == 0) next
    # Bar charts of the mean by group, tissue and species (one file per
    # group with a figure of its own, one for the other groups)
    tissue_bars <- mean_tissue_bars(d, pp, fig$group_width)
    for (name in names(tissue_bars)) {
      ggplot2::ggsave(file.path(maps_dir, paste0(det, "_mean_bars_", name, ".png")),
                      tissue_bars[[name]], bg = "white", width = fig$group_width,
                      height = attr(tissue_bars[[name]], "height"), dpi = fig$dpi, limitsize = FALSE)
    }

    for (b in names(bases)) {
      suffix <- if (b == "circle") "" else paste0("_", b)
      for (type in c("mean", "change")) {
        figs <- if (type == "mean") mean_figures(d, bases[[b]], pp, fig$group_width) else
          change_figures(d, bases[[b]], pp, fig$group_width)
        # bar charts do not depend on the map: written once
        parts <- if (b == "circle") names(figs) else "map"
        for (part in intersect(parts, names(figs))) {
          ggplot2::ggsave(file.path(maps_dir, paste0(det, "_", type, "_", part, suffix, ".png")),
                          figs[[part]], bg = "white", width = fig$group_width,
                          height = attr(figs[[part]], "height"), dpi = fig$dpi)
        }
      }
      p <- trend_map(d, bases[[b]], pp, cfg$harsat$recent_trend)
      if (!is.null(p)) {
        ggplot2::ggsave(file.path(maps_dir, paste0(det, "_trend_map", suffix, ".png")), p, bg = "white",
                        width = fig$trend_width,
                        height = trend_map_height(d, fig$trend_width, bases[[b]]$aspect),
                        dpi = fig$dpi)
      }
    }
  }
  message(who, ": ", nrow(enriched), " series, ", length(ts_files), " time series plots")
}
