# AMAP mercury time series in biota

This project presents a pipeline for running the harsat statistical tool including 
updated data products for AMAP Hg time series in environmental media. 
The data products will be used in future AMAP and external assessment processes.

The pipeline takes Hg time series from data contributors in the AMAP area,
each delivered in its own format, and:

1. converts them to one common format that [HARSAT](https://github.com/osparcomm/HARSAT)
   (the Harmonized Regional Seas Assessment Tool) can read,
2. runs a HARSAT trend and status assessment **for each contributor** and **for
   all contributors combined**,
3. makes tables and figures (time series plots, maps and bar charts) from the
   assessments.

The assessment for each contributor is sent back to that data provider, so
they can work with it themselves. The combined assessment (`ALL`) is used for
the further analysis in this project.

> **Status:** under development. Contributors so far: Sweden (`SE`, from the
> Swedish national monitoring programme), Denmark (Greenland) (`DK`, data
> from Greenland), Norway (`NO`, mammal data from the Norwegian Polar
> Institute) and ICES (`ICES`, AMAP-area data from the ICES database,
> used only for time series no other contributor has delivered). More
> contributors will be added as data arrive.

---

## Quick start

For someone who has R installed but does not write R code regularly.

1. **Get the project.** Clone the repository from GitHub (or download it as a
   zip and unpack it).
2. **Open the project in RStudio** by double-clicking `amap-Hg.Rproj`. This
   matters: the scripts find their files relative to the project folder.
3. **Install the R packages** (once). Paste this in the RStudio console:

   ```r
   install.packages(c("dplyr", "here", "yaml", "readr", "sf", "ggplot2",
                      "cowplot", "rnaturalearth", "rnaturalearthdata",
                      "pkgload", "remotes"))
   remotes::install_github("NRM-MOC/fmcom")   # Swedish data (contributor SE)
   ```

4. **Install or point to HARSAT** (see [HARSAT](#harsat) below).
5. **Add the data** that are not in the repository (see [Data](#data) below).
6. **Run the pipeline.** In the RStudio console:

   ```r
   source("run.R")
   ```

   This runs all three steps. The results are written to
   `output/<run name>/`, e.g. `output/AMAP_Hg_2026/`.

A full run takes a few minutes for Hg. Step 3 can be run on its own (without
HARSAT) once step 2 has been run: `source("3_postprocessing/postprocess.R")`.

**HARSAT html reports** (optional): after step 2, run
`source("2_harsat/html_reports.R")` from RStudio. It writes one html report
per time series (data and fitted model, statistical summaries, a short
interpretation) to `figs/harsat_reports/`, for the assessments listed under
`harsat: html_reports:` in `config/pipeline.yml`. Each report is about 1 MB
and takes a few seconds. It needs the packages `rmarkdown` and `knitr`
(`install.packages(c("rmarkdown", "knitr"))`) and pandoc, which comes with
RStudio.

---

## How the pipeline works

```
 data/<contributor>/          raw data, one folder per contributor
        │
        ▼
 Step 1  1_conform/           convert each contributor's data to HARSAT's
                              "external" format; prefix codes with the
                              contributor code (e.g. SE_ABIS); combine all
                              contributors into ALL
        │
        ▼
 Step 2  2_harsat/            HARSAT assessment per contributor and for ALL,
                              with the same settings and reference files;
                              automatic fixes for models that do not converge
        │
        ▼
 Step 3  3_postprocessing/    tables, time series plots, maps and bar charts
        │
        ▼
 output/<run>/<contributor or ALL>/
```

`run.R` runs the three steps in this order. Each step can also be run on its
own by sourcing its script.

### Folder structure

| Folder / file | What it contains |
|---|---|
| `run.R` | Runs the whole pipeline |
| `1_conform/conform.R` | Step 1 script |
| `2_harsat/run_harsat.R` | Step 2 script |
| `3_postprocessing/postprocess.R` | Step 3 script |
| `R/` | The functions used by the step scripts (see below) |
| `config/pipeline.yml` | **Main settings**: run name, contributors in the run, HARSAT settings, figure settings |
| `config/contributors.yml` | One entry per data contributor: which reader to use, file names, filters |
| `config/harsat/` | HARSAT reference files (determinands, species, thresholds), based on HARSAT's `information/AMAP/` files |
| `config/convergence_fixes.yml` | Fixes tried when a HARSAT model does not converge |
| `config/lookups/` | Lookup tables for the figures, e.g. biota groups |
| `data/` | Input data, one folder per contributor |
| `output/` | Results (not in the repository; created when the pipeline runs) |
| `amap-Hg.Rproj` | RStudio project file; open this to work on the project |

Functions in `R/`:

| File | Purpose |
|---|---|
| `pipeline.R` | Reads the settings, creates the output folders, writes the run record |
| `harsat_input.R` | Shared helpers for step 1: code prefixes, input checks, writing the HARSAT files |
| `read_SE.R`, `read_DK.R`, `read_ICES.R`, … | One **reader** per contributor: converts that contributor's data to the common format |
| `harsat_run.R` | Step 2: loads HARSAT, runs the assessment, convergence fixes, HARSAT's own tables and plots |
| `postprocessing.R` | Step 3: tables, time series plots, maps and bar charts |

### Output

For each contributor and for `ALL`, in `output/<run>/<who>/`:

| Folder | Contents |
|---|---|
| `harsat_input/` | The converted data and station file, as read by HARSAT |
| `checks/` | Checks written by the reader (e.g. how ICES records were matched to stations) |
| `assessment/` | The HARSAT assessment objects (`.rds`): before and after convergence fixes |
| `oddities/` | HARSAT's data checks |
| `harsat_info/` | Copy of the HARSAT reference files used, so a contributor can rerun the assessment |
| `tables/` | HARSAT's summary table, the same with biota groups and risk categories, tables per biota group, trend summary |
| `figs/harsat_figs/` | HARSAT's own plots |
| `figs/harsat_reports/` | HARSAT's html report per time series (optional, see above) |
| `figs/ts/` | Time series plot per series |
| `figs/maps/` | Maps and bar charts of the mean in the last year (by risk category) and of the recent change; `*_rect.png` are rectangular maps in the style of the AMAP 2021 Hg assessment; `*_mean_bars_<group>.png` are bar charts of the mean split by group, tissue and species, with age classes side by side (marine mammals and birds have a figure each, the other groups share one) |

In `output/<run>/`:

- `run_info.yml`: date, R version, HARSAT and fmcom versions, and the
  settings used, for each step
- `convergence_log.csv`: time series whose model did not converge, the fixes
  tried and the result

---

## Data

The input data are in `data/`, one folder per contributor.

| Contributor | Code | Source | In the repository? |
|---|---|---|---|
| Sweden | `SE` | The `fmcom` R package (Swedish National Monitoring Programme for Contaminants); station file in `data/SE/` | Station file only; the data come with the `fmcom` package |
| Denmark (Greenland) | `DK` | Excel file from the data provider in `data/DK/` (one sheet per species); stations from the AMAP station list `data/reference/AMAP_stations.csv`; `country` is Greenland | No (unpublished data) |
| Norway | `NO` | Export from the Norwegian Polar Institute database in `data/NO/` (polar bear hair, Arctic fox liver; one row per measurement); all records at the station Svalbard (`A47001` in the AMAP station list), as in the 2021 assessment | No |
| ICES | `ICES` | Download from the ICES DOME database (see below) into `data/ICES/` | No, download it yourself |

Note for `NO`: for Arctic foxes the year always comes from the trapping
season at the start of `recordNumber` (e.g. `1999-2000_36`; the season runs
November–March), also where the fox has an `eventDate`, so the whole fox
series follows one rule. The second year of the season is used
(1999-2000 → 2000), as in the 2021 assessment. This was confirmed with the
sampling dates in the updated Norwegian file (December 2026): where a fox
has a date, it falls in the second year of its season. For polar bears the year of `eventDate` (the sampling
date) is used. In `config/pipeline.yml` and
`config/contributors.yml` the code must be written in quotes (`"NO"`):
unquoted, YAML reads `NO` as "false".

### Downloading the ICES data

The ICES data are downloaded from the
[ICES DOME API](https://dome.ices.dk/api/swagger/index.html), section
`/XHAT`:

- biota data: `GetCFDataZip` with `is_amap_area = true`
- station dictionary: `GetStationZip`

Save both zip files in `data/ICES/` and enter their file names under `ICES:`
in `config/contributors.yml` (`biota_file` and `station_dictionary`). Do not
unpack them.

How ICES records are matched to stations is explained at the top of
`R/read_ICES.R`. In short, it follows HARSAT's rules for AMAP (match by
station name for some countries, by coordinates for the others), using the
ICES station dictionary. Records that cannot be matched are listed in
`output/<run>/ICES/checks/unmatched.csv`.

**Data not yet in the ICES database** (e.g. the newest years, before they
are submitted) can be added as supplement files: list them under
`supplement_files:` for `ICES` in `config/contributors.yml`, with the
country. A supplement file is a flat table with one row per measurement and
the ICES field codes as column names (`MYEAR`, `STATN`, `LATIT`, `LONGI`,
`SPECI`, `MATRX`, `PARAM`, `VALUE`, …), separated by `;` or `,`. The records
are matched to the same stations as the extract, so the time series
continue. A supplement is only used for years the extract does not have for
that country, so a new extract takes over automatically; these years are
provisional until then. `output/<run>/ICES/checks/supplements.csv` shows
which files and years were used.

The ICES data are a **fallback**: they are used in the combined assessment
(`ALL`) only for time series that no other contributor has delivered. An
ICES series (station × species × tissue) is left out of `ALL` when another
contributor has the same species and tissue at a station within 150 km
(`fallback: max_km` under `ICES:` in `config/contributors.yml`), so no data
are counted twice. Which ICES series were kept or left out is listed in
`output/<run>/ALL/checks/fallback_series.csv`. The ICES contributor's own
output is not affected.

---

## HARSAT

The pipeline uses the **develop** version of HARSAT from GitHub
(<https://github.com/osparcomm/HARSAT>). Step 2 finds HARSAT in this order:

1. a copy already loaded in the R session, e.g. with
   `devtools::load_all("path/to/HARSAT")`;
2. a local copy given in a file `.Renviron` in the project folder, with the
   line

   ```
   HARSAT_DEV_PATH=C:/path/to/your/HARSAT
   ```

   (create it with `usethis::edit_r_environ(scope = "project")`, then restart
   R; `.Renviron` is not in the repository, so each user sets their own path);
3. the installed `harsat` package, e.g.
   `remotes::install_github("osparcomm/HARSAT", ref = "develop")`.

The HARSAT version and commit used are recorded in `output/<run>/run_info.yml`.

---

## Trends over the last 20 years (`last20`)

HARSAT's "recent change" is taken from the model fitted to the **whole**
time series. For a series with a log-linear trend, the recent change is
therefore the same as the change over the whole series, even if the last
20 years look different. To get a trend for the last 20 years only, the
combined assessment (`ALL`) is also run on the data from the last 20 years:

- **Window:** one window for all series: the 20 years up to the most recent
  year in the data (e.g. 2006–2025). Series with too few years in the
  window get no trend.
- **Output:** `output/<run>/ALL/last20/`, with the same folders as the main
  assessment (input, assessment, tables, figures; no html reports). Files
  are named `ALL_last20_...`. The change in its figures is labelled with the
  years (e.g. "change 2006–2025") instead of "recent change".
- **Both trends side by side:**
  `output/<run>/ALL/tables/ALL_trends_full_and_last20.csv`, one row per
  series: the change over the whole series and HARSAT's recent change, and
  the change over the window (`change_last20`, `p_change_last20`,
  `trend_last20`).
- **Settings:** `variants: last20:` in `config/pipeline.yml`: the number of
  years and the assessments it is run for (`[ALL]`; add contributor codes,
  e.g. `[ALL, SE]`, to run it for them as well).

---

## Settings

Most choices are made in `config/pipeline.yml`, so the R code does not need
to be changed. The most important settings:

| Setting | Meaning |
|---|---|
| `run` | Name of the run; output goes to `output/<run>/` |
| `contributors` | Contributors included in this run (the combined `ALL` uses all of them) |
| `variants` | Extra assessments on part of the data, e.g. `last20` (see below) |
| `harsat: determinands` | Determinands assessed (`HG`); biological variables (length, weight, dry weight, lipid) are used as auxiliary variables |
| `harsat: AC` | Thresholds used: the AMAP Hg risk thresholds `NRC`, `LRC`, `MRC`, `HRC` from `config/harsat/thresholds_biota.csv` |
| `harsat: recent_trend` | Number of years used for the "recent trend" |
| `harsat: html_reports` | Assessments that get HARSAT's html reports (`2_harsat/html_reports.R`) |
| `postprocessing: groups` | Biota groups in display order, and their map symbol |
| `postprocessing: risk_categories` | Names of the risk categories (provisional) |
| `postprocessing: map`, `map_rectangle` | Projection, extent and look of the round and rectangular maps |

---

## Adding a new contributor

1. Put the raw data and a station file in `data/<code>/`, e.g. `data/CA/`.
   The station file has the columns `country`, `station_code`,
   `station_name`, `station_latitude`, `station_longitude`,
   `amap_arctic_lme` (AMAP region, may be blank), `station_longname`,
   `station_type`, `waterbody_type` (see `data/SE/SE_stations.csv`).
2. Write a reader `R/read_<code>.R` with a function `read_<code>(settings)`
   that returns the data in the common format (see `R/read_SE.R` and the
   description at the top of `R/harsat_input.R`).
3. Add an entry for the contributor to `config/contributors.yml`.
4. Add the code to `contributors:` in `config/pipeline.yml`.
5. Run `source("1_conform/conform.R")` and check the files in
   `output/<run>/<code>/harsat_input/` before running HARSAT.

New species must be in `config/harsat/species.csv`, otherwise HARSAT stops
with an error listing them.

---

## Open questions

- AMAP region (`amap_arctic_lme`) for the Swedish stations.
- Greenland data (`DK`): the tissue letters `H` and `B` are read as hair and
  blood (as in the ICES data for the same stations), but `H` could be heart
  and `B` bile: to be checked with the data provider. Also to be confirmed:
  the unit for Arctic char (mg/kg assumed), and how to include teeth (`T`),
  which HARSAT has no tissue code for. Hair is labelled wet weight in the
  file but read as dry weight (`basis` under `DK:` in
  `config/contributors.yml`): the values match earlier publications of the
  same data on a dry weight basis. Hair is only assessed on dry weight
  (`harsat: target_basis` in `config/pipeline.yml`).
- Which tissue to use for each biota group in the maps and bar charts of the
  mean concentration.
- Whether ICES records reported as `Mytilus` (genus) should be treated as
  *Mytilus edulis*. This concerns the **Icelandic mussel time series only**:
  Iceland reports *Mytilus edulis* for 1992–2011 and `Mytilus` from 2012 on
  (also in the 2024–25 supplement files), at the same stations, so each
  Icelandic mussel series is split in two at 2011/2012. All other countries
  report *Mytilus edulis* throughout. If confirmed, set `reference_species`
  to `Mytilus edulis` on the `Mytilus` row of `config/harsat/species.csv`.
- Age classes for the ICES data: the Greenland data (`DK`) are split by age
  class as in the 2021 assessment, but the ICES series (e.g. Faroese pilot
  whales and seabirds) are not. This would need the ICES life stage and sex
  combined (`use_stage` in `config/contributors.yml` only uses the stage),
  unless these data are delivered directly with age classes.
- Arctic fox (*Vulpes lagopus*) is a marine mammal in the AMAP species file
  (`config/harsat/species.csv`), so it appears with the marine mammals in
  the figures. Asked the AMAP secretariat whether this is intended.

---

## Acknowledgements

The assessments use [HARSAT](https://github.com/osparcomm/HARSAT).

---

## Known issues

- **HARSAT html reports show only two of the four AMAP thresholds.** HARSAT's
  report template (`report_assessment()`) allows at most one threshold of
  each kind: NRC (or BAC), one environmental threshold and one human health
  threshold. With all four AMAP thresholds (`NRC`, `LRC`, `MRC`, `HRC`) it
  stops with the error "multiple BACs, EACs or HQSs identified". For now the
  reports are made with `NRC` and `LRC` only (`harsat: html_report_AC:` in
  `config/pipeline.yml`); `MRC` and `HRC` do not appear in the reports. The
  assessment, the summary tables and the risk categories in our own figures
  use all four thresholds. The template also describes every series in terms
  of "marine life", including freshwater fish and terrestrial mammals. This
  has been raised with the AMAP secretariat (December 2026), so that the
  template can be extended to the AMAP risk categories.
