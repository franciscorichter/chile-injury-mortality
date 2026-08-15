#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## run_all.R — master runner for the replication of
##
##   "Decomposing the Latitude Gradient of Injury-Cause Mortality across
##    Chile's Comunas, 2002-2023: an ecological study"
##   Francisco Richter, Universita della Svizzera italiana.
##
## Usage
##   Rscript run_all.R              # the default set (see DEFAULT below)
##   Rscript run_all.R all          # every step, including the slow ones
##   Rscript run_all.R fast         # only the steps that finish in seconds
##   Rscript run_all.R 10 30 31     # a chosen subset, by step number
##   Rscript run_all.R list         # print the step table and exit
##
## Every step writes a transcript to outputs/logs/<step>.log. A step that fails
## does not stop the run; the summary at the end reports status and wall time
## for each, so a partial environment still produces a usable report.
##
## HONESTY ABOUT WHAT NEEDS THE RAW DOWNLOAD
##   Steps 01 and 02 (and the last section of 04 and of 50) need the 829 MB DEIS
##   death microdata, which is public but NOT redistributed here. They are NOT
##   in the default set. Everything the paper reports is reproduced from the
##   derived tables shipped in data/derived/, so the default run needs no
##   download at all. Steps 01/02 exist so a reviewer can verify that the
##   derived panel really is what the raw microdata yield: step 02 rebuilds
##   deaths_long.csv and reports, cell by cell, whether it matches the shipped
##   file.
## ---------------------------------------------------------------------------

ROOT <- normalizePath(dirname(sub("^--file=", "",
  commandArgs(trailingOnly = FALSE)[grep("^--file=",
    commandArgs(trailingOnly = FALSE))][1])), mustWork = FALSE)
if (is.na(ROOT) || !nzchar(ROOT) || !file.exists(file.path(ROOT, "run_all.R")))
  ROOT <- normalizePath(getwd())
setwd(ROOT)
dir.create("outputs/logs", showWarnings = FALSE, recursive = TRUE)

## step | script | speed | needs raw | one-line description
STEPS <- rbind.data.frame(
 c("01","R/01_download_raw.R",                     "slow", "yes","Fetch the public raw inputs into data/raw/"),
 c("02","R/02_build_panel.R",                      "slow", "yes","Rebuild + validate the comuna x year x age x sex death panel"),
 c("03","R/03_covariates.R",                       "fast", "no", "Covariate provenance; MDS SAE poverty waves (Table S8)"),
 c("04","R/04_documentation_audit.R",              "med",  "part","Panel audit: person-years, exclusions, Moran spec, influence"),
 c("09","R/09_descriptive_screen.R",               "med",  "no", "Non-spatial 28-cell screen, VIFs (Table S3, Fig S11)"),
 c("10","R/10_primary_spatial_models.R",           "slow", "no", "PRIMARY spatially adjusted models (Table 1, Fig 4, S5, S6)"),
 c("11","R/11_spatialplus.R",                      "med",  "no", "Spatial+ re-estimate (Table 2 block)"),
 c("12","R/12_car_bym_models.R",                   "slow", "no", "CAR / ICAR / BYM areal models (Tables S15-S18, Fig S13)"),
 c("16","R/16_figure1_surface.R",                  "slow", "no", "Small-area surface selection + FIGURE 1 (BYM surface)"),
 c("13","R/13_moran_global_local.R",               "med",  "no", "Global Moran + LISA v3 (Figure 5, Tables S23-S24)"),
 c("14","R/14_focal_suicide_model.R",              "fast", "no", "Focal suicide mixed model (Figure 6, Figure S10)"),
 c("15","R/15_diagnostics_concurvity_dispersion.R","med",  "no", "Concurvity, dispersion, basis adequacy (Table 2 rows)"),
 c("17","R/17_focal_coefficients.R",               "med",  "no", "Focal-model coefficient table (Table S2)"),
 c("20","R/20_panel_spatiotemporal.R",             "slow", "no", "Spatio-temporal panel GAMMs (Table S12)"),
 c("21","R/21_poverty_waves.R",                    "med",  "no", "Wave-matched poverty refits (Table S9)"),
 c("22","R/22_seasonality_harmonic.R",             "med",  "no", "Harmonic seasonal model + profile-likelihood CIs (Fig 7, S4, S22)"),
 c("23","R/23_temporal_windows.R",                 "slow", "no", "Six-period replication + robustness master"),
 c("24","R/24_period_interaction_and_trends.R",    "slow", "no", "Period interactions, COVID, yearly gradient (Table S7)"),
 c("25","R/25_temporal_dependence.R",              "slow", "no", "Residual temporal dependence, AR(1), block bootstrap (S19-S21, Fig S14)"),
 c("30","R/30_maup_scale.R",                       "fast", "no", "MAUP three-scale + fixed-metric columns (Table S14)"),
 c("31","R/31_specification_sensitivity_evalues.R","med",  "no", "All-subsets sensitivity + E-values (Table S13)"),
 c("32","R/32_measured_mechanisms.R",              "med",  "no", "Altitude + facility density (Table S10)"),
 c("40","R/40_undetermined_intent.R",              "med",  "no", "Undetermined-intent sensitivity (Table S11)"),
 c("41","R/41_descriptives_and_rates.R",           "med",  "no", "Regional ASR, superseded surface, Figures S4-S8 (Table S1)"),
 c("50","R/50_figures.R",                          "med",  "part","Figures 2, 4, 5, S9, S11, S12 (S1-S3 need the raw data)"),
 c("51","R/51_tables.R",                           "fast", "no", "LaTeX table fragments (Tables 1, 2, S6, S7)"),
 stringsAsFactors = FALSE)
names(STEPS) <- c("step", "script", "speed", "raw", "what")

## Order matters: 41 writes comuna_stab_rate.csv, 09/10 write the tables that
## 13, 24, 50 and 51 read.
## Order matters. 12 -> 16 -> 13 -> 50 is a hard chain: 12 builds the comuna
## adjacency graph, 16 fits the BYM surface of Figure 1 from it and writes
## comuna_stab_rate_bym.csv, 13 runs LISA on that surface, 50 maps it.
## 20 must precede 25 (which reads the fitted panel models).
DEFAULT <- c("03","41","09","10","11","15","14","17","12","16","13",
             "21","22","30","31","32","40","24","23","20","25","50","51","04")
FAST    <- c("03","14","22","30","51")
ALL     <- STEPS$step

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[1] == "list") {
  print(STEPS, right = FALSE); quit(save = "no")
}
sel <- if (!length(args)) {
  DEFAULT
} else if (identical(args, "all")) {
  ALL
} else if (identical(args, "fast")) {
  FAST
} else {
  args
}
sel <- sel[sel %in% STEPS$step]
if (!length(sel)) stop("no valid steps selected; try: Rscript run_all.R list")

RSCRIPT <- file.path(R.home("bin"), "Rscript")
res <- data.frame(step = character(), status = character(),
                  minutes = numeric(), log = character(), stringsAsFactors = FALSE)

cat(sprintf("\n=== replication run: %d steps ===\n", length(sel)))
for (s in sel) {
  row <- STEPS[STEPS$step == s, ]
  log <- file.path("outputs", "logs", sprintf("%s.log", s))
  cat(sprintf("\n[%s] %-42s (%s%s)\n", s, basename(row$script), row$speed,
              if (row$raw == "yes") ", NEEDS RAW DEIS"
              else if (row$raw == "part") ", one section needs raw DEIS" else ""))
  t0 <- Sys.time()
  st <- system2(RSCRIPT, c("--vanilla", shQuote(row$script)),
                stdout = log, stderr = paste0(log, ".err"))
  dt <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("     %s in %.1f min -> %s\n",
              if (st == 0) "OK" else sprintf("FAILED (exit %d)", st), dt, log))
  res <- rbind(res, data.frame(step = s, status = if (st == 0) "OK" else "FAIL",
                               minutes = round(dt, 2), log = log,
                               stringsAsFactors = FALSE))
}

cat("\n=== summary ===\n"); print(res, row.names = FALSE, right = FALSE)
cat(sprintf("\ntotal: %.1f min | %d OK, %d failed\n",
            sum(res$minutes), sum(res$status == "OK"), sum(res$status == "FAIL")))
cat("figures -> outputs/figures/ | tables -> outputs/tables/ | logs -> outputs/logs/\n")
cat("map every number back to its script with docs/RESULTS_MAP.md\n")
if (any(res$status == "FAIL")) quit(save = "no", status = 1)
