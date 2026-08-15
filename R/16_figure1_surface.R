#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 16_figure1_surface.R — small-area surface selection, and Figure 1
##
## PAPER RESULTS PRODUCED  (final manuscript)
##   * Figure 1 (fig:horiz) — outputs/figures/fig_horizontal_chile_v3.png.
##       The map layer is now a Besag-York-Mollie surface (ICAR on the comuna
##       contiguity graph of Table S15 plus an unstructured comuna effect), NOT
##       the thin-plate s(lon,lat,k=40) of the earlier version.
##   * data/derived/comuna_stab_rate_bym.csv — the stabilized rate mapped in
##       Figure 1 and analysed by R/13 (LISA).
##   * Methods, "Small-area rate stabilization": component SDs 0.31 (0.24-0.40)
##       and 0.21 (0.18-0.23) on the log scale -- printed by section (6);
##       stabilized rate range 5.1-29.0,
##       median 12.4, scaled by the national pooled rate 10.5 per 100,000/yr;
##       the four Magallanes comunas with no suicide map at 8.8-10.6 rather
##       than at zero.
##   * Methods, the case against the superseded surface: calibration slope of
##       log smoothed on log crude ratio 0.44 for thin-plate k=40 against 0.96
##       for the BYM surface, over the 108 comunas with at least 100 suicides;
##       mean absolute error against the 16 regions' observed standardized
##       ratios 8.7% against 0.3%; raising the thin-plate basis to k=150 does
##       not remove the attenuation.
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_stab_rate}.csv
##          outputs/models/adjacency_nb.rds  (written by R/12_car_bym_models.R)
## OUTPUTS  data/derived/comuna_stab_rate_bym.csv
##          outputs/figures/fig_horizontal_chile_v3.png
##          outputs/figures/fig1_map_panel_compare.png (diagnostic, not a
##            manuscript figure: old surface above, new below)
##          outputs/tables/smoothing_*.csv, farsouth_*.csv, cv_*.csv, bym_*.csv,
##            largecount_calibration.csv, fig1_caption_numbers.csv
##          outputs/models/smoothing_fits.rds (git-ignored)
##
## MUST RUN AFTER R/12 and BEFORE R/13 and R/50.
## The surface specification is chosen by the environment variable R3E_SPEC
## (default "bym", which is what the published Figure 1 uses); "mrf",
## "tp_k40", "tp_k60" and "tp_k80" are the other options fitted in section (1).
## SLOW: section (1) fits several 345-level MRF/BYM surfaces; allow 10-25 min.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## (1) Surface comparison: thin-plate vs MRF vs BYM, calibration and fidelity
## ==========================================================================
# ============================================================================
# r3e / M13 -- Why the Figure 1 surface flattens the far south, and what fixes it.
#
# BASELINE (stabilized_rates.R L36): gam(deaths ~ s(lon,lat,k=40) +
#   offset(log(expected)), family=nb()) on 345 comunas, 2002-2023, with the
#   fitted SMR rescaled by the national rate to give comuna_stab_rate.csv --
#   the quantity mapped in Figure 1 (and the one r3c's LISA is computed on).
#
# SYMPTOM (r3c/cluster_context_numbers.csv): Magallanes crude SMR 1.1873 ->
#   mean smoothed 0.9285; Punta Arenas 1.2496 -> 1.0615 on 385 suicides.
#
# CANDIDATES COMPARED HERE, all on identical data:
#   tp_k40  (published), tp_k60, tp_k80, tp_k100, tp_k150   thin-plate, isotropic
#   te_6x15, te_8x25                                        tensor product: separate
#                                                           smoothing parameters for
#                                                           longitude and latitude,
#                                                           which is the natural basis
#                                                           for a 4,300 km x 200 km
#                                                           country
#   mrf                                                     Markov random field /
#                                                           ICAR on the r3b comuna
#                                                           adjacency graph (queen
#                                                           contiguity + island and
#                                                           component repairs), i.e.
#                                                           an areal rather than a
#                                                           distance smoother
#   gp_k80                                                  Gaussian-process (Matern)
#
# SELECTION EVIDENCE reported for each: REML score, edf, AIC, theta; 10-fold
#   out-of-sample negative-binomial log-likelihood (comuna-level folds, seed 11)
#   as the overfitting guard; and the far-south fidelity numbers (Magallanes,
#   Aysen, Punta Arenas) against the crude SMRs.
#
# Outputs (revision1/r3e/): smoothing_model_comparison.csv,
#   smoothing_region_fidelity.csv, smoothing_northsouth_ratio.csv,
#   comuna_stab_rate_v3.csv, 03_log.txt
# ============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(mgcv) })
out <- DIR_TAB
set.seed(11)
sink(path_log("03_log.txt"), split = TRUE)

YRS <- 2002:2023
## ---- data: byte-for-byte stabilized_rates.R L12-34 -------------------------
deaths <- read.csv(path_derived("deaths_long.csv")); pop <- read.csv(path_derived("pop_long.csv"))
sdd <- deaths %>% filter(cause == "Suicide", year %in% YRS)
dc  <- sdd %>% group_by(com) %>% summarise(deaths = sum(deaths), .groups = "drop")
dag <- sdd %>% group_by(g)   %>% summarise(dn = sum(deaths),   .groups = "drop")
pca <- pop %>% filter(year %in% YRS) %>% group_by(com, g) %>%
  summarise(py = sum(pop), .groups = "drop")
natpop  <- pca %>% group_by(g) %>% summarise(P = sum(py), .groups = "drop")
natrate <- dag %>% left_join(natpop, by = "g") %>% mutate(r = dn / P)
expc <- pca %>% left_join(natrate, by = "g") %>% mutate(e = py * r) %>%
  group_by(com) %>% summarise(expected = sum(e, na.rm = TRUE), py = sum(py), .groups = "drop")
cs <- read.csv(path_derived("comuna_suicide.csv"))[, c("com", "pop", "lat", "lon")]
df <- cs %>% left_join(dc, by = "com") %>% left_join(expc, by = "com") %>%
  mutate(deaths = ifelse(is.na(deaths), 0, deaths),
         expected = ifelse(is.na(expected) | expected <= 0, 1e-3, expected)) %>%
  filter(!is.na(py) & py > 0) %>% arrange(com)
Rref <- sum(df$deaths) / sum(df$py) * 1e5
df$crude_smr  <- df$deaths / df$expected
df$region     <- df$com %/% 1000
df$comuna     <- factor(sprintf("c%05d", df$com))
cat(sprintf("n comunas = %d ; total suicides = %d ; national reference rate = %.4f /100k/yr\n",
            nrow(df), sum(df$deaths), Rref))

## adjacency graph from r3b (queen contiguity + repairs)
adj <- readRDS(path_model("adjacency_nb.rds"))
NB  <- adj$nb
stopifnot(identical(sort(names(NB)), sort(levels(df$comuna))))
NB <- NB[levels(df$comuna)]
cat(sprintf("adjacency graph: %d nodes, %d undirected edges\n",
            length(NB), sum(sapply(NB, length)) / 2))

## ---- published baseline, reproduced exactly (default gam call) -------------
m_pub <- gam(deaths ~ s(lon, lat, k = 40) + offset(log(expected)), family = nb(), data = df)
df$smr_pub <- predict(m_pub, type = "response") / df$expected
pub_csv <- read.csv(path_derived("comuna_stab_rate.csv"))
chk <- df %>% mutate(rate_new = smr_pub * Rref) %>%
  left_join(pub_csv, by = "com")
cat(sprintf("reproduction of published comuna_stab_rate.csv: max |diff| = %.3e over %d comunas\n",
            max(abs(chk$rate_new - chk$rate)), nrow(chk)))
cat(sprintf("published baseline fitting method reported by mgcv: %s\n", m_pub$method))

## ---- candidate specifications ----------------------------------------------
SPEC <- list(
  tp_k40   = deaths ~ s(lon, lat, bs = "tp", k = 40)  + offset(log(expected)),
  tp_k60   = deaths ~ s(lon, lat, bs = "tp", k = 60)  + offset(log(expected)),
  tp_k80   = deaths ~ s(lon, lat, bs = "tp", k = 80)  + offset(log(expected)),
  tp_k100  = deaths ~ s(lon, lat, bs = "tp", k = 100) + offset(log(expected)),
  tp_k150  = deaths ~ s(lon, lat, bs = "tp", k = 150) + offset(log(expected)),
  te_6x15  = deaths ~ te(lon, lat, k = c(6, 15))      + offset(log(expected)),
  te_8x25  = deaths ~ te(lon, lat, k = c(8, 25))      + offset(log(expected)),
  gp_k80   = deaths ~ s(lon, lat, bs = "gp", k = 80)  + offset(log(expected)),
  mrf      = deaths ~ s(comuna, bs = "mrf", xt = list(nb = NB), k = 100) + offset(log(expected))
)
fit_one <- function(f) gam(f, family = nb(), data = df, method = "REML")
FITS <- lapply(SPEC, fit_one)

## ---- 10-fold comuna-level cross-validation ---------------------------------
K <- 10
set.seed(11)
fold <- sample(rep_len(1:K, nrow(df)))
cv_one <- function(f, name) {
  ll <- 0; nok <- 0
  for (k in 1:K) {
    tr <- df[fold != k, ]; te <- df[fold == k, ]
    m <- try(gam(f, family = nb(), data = tr, method = "REML"), silent = TRUE)
    if (inherits(m, "try-error")) return(NA_real_)
    mu <- try(as.numeric(predict(m, newdata = te, type = "response")), silent = TRUE)
    if (inherits(mu, "try-error") || any(!is.finite(mu))) return(NA_real_)
    th <- m$family$getTheta(TRUE)
    ll <- ll + sum(dnbinom(te$deaths, size = th, mu = mu, log = TRUE)); nok <- nok + nrow(te)
  }
  stopifnot(nok == nrow(df))
  ll
}
CV <- sapply(names(SPEC), function(nm) cv_one(SPEC[[nm]], nm))

## ---- summary table ----------------------------------------------------------
REGN <- c(`1`="Tarapaca",`2`="Antofagasta",`3`="Atacama",`4`="Coquimbo",`5`="Valparaiso",
          `6`="O'Higgins",`7`="Maule",`8`="Biobio",`9`="Araucania",`10`="Los Lagos",
          `11`="Aysen",`12`="Magallanes",`13`="R.M.",`14`="Los Rios",`15`="Arica",`16`="Nuble")
PA <- df$com[df$com == 12101]
summ <- do.call(rbind, lapply(names(FITS), function(nm) {
  m <- FITS[[nm]]; s <- summary(m)
  sm <- predict(m, type = "response") / df$expected
  mag <- mean(sm[df$region == 12]); ays <- mean(sm[df$region == 11])
  pa  <- sm[df$com == 12101]
  data.frame(model = nm, edf = sum(s$edf), edf_smooth = s$s.table[1, "edf"],
             theta = m$family$getTheta(TRUE), REML = m$gcv.ubre, AIC = AIC(m),
             dev_expl = s$dev.expl * 100,
             cv_loglik = CV[[nm]],
             mag_smoothed = mag, ays_smoothed = ays, pa_smoothed = pa,
             cor_crude = cor(sm, df$crude_smr),
             rmse_crude_big = sqrt(mean((sm[df$deaths >= 100] - df$crude_smr[df$deaths >= 100])^2)),
             stringsAsFactors = FALSE)
}))
mag_crude <- mean(df$crude_smr[df$region == 12]); ays_crude <- mean(df$crude_smr[df$region == 11])
pa_crude  <- df$crude_smr[df$com == 12101]; pa_deaths <- df$deaths[df$com == 12101]
summ$mag_gap_pct <- (summ$mag_smoothed / mag_crude - 1) * 100
summ$pa_gap_pct  <- (summ$pa_smoothed  / pa_crude  - 1) * 100
write.csv(summ, path_tab("smoothing_model_comparison.csv"), row.names = FALSE)

cat(sprintf("\ncrude SMR references: Magallanes mean %.4f ; Aysen mean %.4f ; Punta Arenas %.4f (%d suicides)\n",
            mag_crude, ays_crude, pa_crude, pa_deaths))
cat("\n===== MODEL COMPARISON =====\n")
print(summ %>% transmute(model, edf_smooth = round(edf_smooth, 1), theta = round(theta, 1),
                         REML = round(REML, 2), AIC = round(AIC, 1),
                         cv_loglik = round(cv_loglik, 2),
                         Magallanes = round(mag_smoothed, 3), gap = round(mag_gap_pct, 1),
                         PuntaArenas = round(pa_smoothed, 3), pa_gap = round(pa_gap_pct, 1),
                         cor = round(cor_crude, 3)), row.names = FALSE)

## ---- per-region fidelity for every candidate --------------------------------
FID <- do.call(rbind, lapply(names(FITS), function(nm) {
  sm <- predict(FITS[[nm]], type = "response") / df$expected
  df %>% mutate(sm = sm) %>% group_by(region) %>%
    summarise(model = nm, n = n(), deaths = sum(deaths),
              crude = mean(crude_smr), smoothed = mean(sm),
              gap_pct = (mean(sm) / mean(crude_smr) - 1) * 100, .groups = "drop")
}))
FID$region_name <- REGN[as.character(FID$region)]
write.csv(FID, path_tab("smoothing_region_fidelity.csv"), row.names = FALSE)
cat("\n===== PER-REGION mean smoothed vs mean crude SMR: baseline vs candidates =====\n")
print(as.data.frame(FID %>%
        dplyr::select(region_name, model, gap_pct) %>%
        pivot_wider(names_from = model, values_from = gap_pct) %>%
        mutate(across(where(is.numeric), ~round(.x, 1)))), row.names = FALSE)

## ---- north vs south smoothed rate ratio, per candidate ----------------------
NS <- do.call(rbind, lapply(names(FITS), function(nm) {
  sm <- predict(FITS[[nm]], type = "response") / df$expected
  rate <- sm * Rref; alat <- abs(df$lat)
  data.frame(model = nm,
             north_le30 = mean(rate[alat <= 30]), south_ge42 = mean(rate[alat >= 42]),
             ratio_S_over_N = mean(rate[alat >= 42]) / mean(rate[alat <= 30]),
             south_ge46 = mean(rate[alat >= 46]),
             ratio_46_over_N = mean(rate[alat >= 46]) / mean(rate[alat <= 30]),
             max_rate = max(rate), min_rate = min(rate), stringsAsFactors = FALSE)
}))
NS <- rbind(NS, data.frame(model = "CRUDE (comuna, unsmoothed)",
  north_le30 = mean(df$crude_smr[abs(df$lat) <= 30] * Rref),
  south_ge42 = mean(df$crude_smr[abs(df$lat) >= 42] * Rref),
  ratio_S_over_N = mean(df$crude_smr[abs(df$lat) >= 42]) / mean(df$crude_smr[abs(df$lat) <= 30]),
  south_ge46 = mean(df$crude_smr[abs(df$lat) >= 46] * Rref),
  ratio_46_over_N = mean(df$crude_smr[abs(df$lat) >= 46]) / mean(df$crude_smr[abs(df$lat) <= 30]),
  max_rate = max(df$crude_smr * Rref), min_rate = min(df$crude_smr * Rref)))
write.csv(NS, path_tab("smoothing_northsouth_ratio.csv"), row.names = FALSE)
cat("\n===== NORTH (<=30S) vs SOUTH (>=42S) MEAN SMOOTHED RATE /100k/yr =====\n")
print(NS %>% mutate(across(where(is.numeric), ~round(.x, 3))), row.names = FALSE)

saveRDS(list(df = df, FITS = FITS, Rref = Rref), path_model("smoothing_fits.rds"))
cat("\nwrote smoothing_model_comparison.csv, smoothing_region_fidelity.csv, smoothing_northsouth_ratio.csv, smoothing_fits.rds\n")
sink()


## ==========================================================================
## (2) Far-south fidelity and large-count calibration
## ==========================================================================
# ============================================================================
# r3e / M13 part 2 -- the far-south understatement, measured with matched
# estimands, plus a calibration check on the large-count comunas.
#
# NOTE ON THE AUDIT'S NUMBER. r3c/cluster_context_numbers.csv contrasts
# "Magallanes_crude_SMR" = 1.1873 with "Magallanes_mean_smoothed_SMR" = 0.9285.
# Those are two DIFFERENT estimands: the first is the expected-weighted regional
# aggregate sum(deaths)/sum(expected); the second is the UNWEIGHTED mean of the
# 11 comuna-level smoothed SMRs. The unweighted crude mean over the same comunas
# is 0.6506, because most Magallanes comunas are tiny and several record no
# suicides at all. This script therefore reports BOTH matched comparisons:
#   (A) expected-weighted aggregate: sum(deaths)/sum(expected) vs
#       sum(fitted)/sum(expected)  -- the regional-rate comparison
#   (B) unweighted comuna mean of crude vs of smoothed SMR
# and the comuna-level detail for every Magallanes and Aysen comuna.
#
# Outputs: farsouth_region_aggregate.csv, farsouth_comuna_detail.csv,
#   largecount_calibration.csv, mrf_cv_note.txt, 03b_log.txt
# ============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(mgcv) })
out <- DIR_TAB
sink(path_log("03b_log.txt"), split = TRUE)

S <- readRDS(path_model("smoothing_fits.rds"))
df <- S$df; FITS <- S$FITS; Rref <- S$Rref
REGN <- c(`1`="Tarapaca",`2`="Antofagasta",`3`="Atacama",`4`="Coquimbo",`5`="Valparaiso",
          `6`="O'Higgins",`7`="Maule",`8`="Biobio",`9`="Araucania",`10`="Los Lagos",
          `11`="Aysen",`12`="Magallanes",`13`="R.M.",`14`="Los Rios",`15`="Arica",`16`="Nuble")
for (nm in names(FITS)) df[[paste0("smr_", nm)]] <- predict(FITS[[nm]], type = "response") / df$expected

## ---- (A) expected-weighted regional aggregate -------------------------------
wexp <- df$expected
AGG <- df %>% group_by(region) %>%
  summarise(n = n(), deaths = sum(deaths), exp_tot = sum(expected),
            crude_agg = sum(deaths) / sum(expected),
            across(starts_with("smr_"), ~ sum(.x * expected) / sum(expected)),
            .groups = "drop") %>%
  mutate(region_name = REGN[as.character(region)]) %>% arrange(region)
write.csv(AGG, path_tab("farsouth_region_aggregate.csv"), row.names = FALSE)
cat("===== (A) EXPECTED-WEIGHTED REGIONAL AGGREGATE SMR: observed vs fitted =====\n")
print(as.data.frame(AGG %>% transmute(region_name, deaths, crude = round(crude_agg, 3),
  k40 = round(smr_tp_k40, 3), k60 = round(smr_tp_k60, 3), k80 = round(smr_tp_k80, 3),
  k150 = round(smr_tp_k150, 3), gp = round(smr_gp_k80, 3), mrf = round(smr_mrf, 3),
  gap40_pct = round((smr_tp_k40 / crude_agg - 1) * 100, 1),
  gap60_pct = round((smr_tp_k60 / crude_agg - 1) * 100, 1),
  gapmrf_pct = round((smr_mrf / crude_agg - 1) * 100, 1))), row.names = FALSE)

## ---- (B) unweighted comuna means -------------------------------------------
UNW <- df %>% group_by(region) %>%
  summarise(crude_mean = mean(crude_smr),
            across(starts_with("smr_"), mean), .groups = "drop") %>%
  mutate(region_name = REGN[as.character(region)])
cat("\n===== (B) UNWEIGHTED COMUNA MEANS (the estimand r3c used for the smoothed side) =====\n")
print(as.data.frame(UNW %>% filter(region %in% c(11, 12, 15, 2)) %>%
  transmute(region_name, crude_mean = round(crude_mean, 3),
            k40 = round(smr_tp_k40, 3), k60 = round(smr_tp_k60, 3),
            k150 = round(smr_tp_k150, 3), mrf = round(smr_mrf, 3))), row.names = FALSE)

## ---- comuna-level detail, Magallanes + Aysen --------------------------------
cs <- read.csv(path_derived("comuna_suicide.csv"))[, c("com", "name")]
DET <- df %>% filter(region %in% c(11, 12)) %>% left_join(cs, by = "com") %>%
  transmute(region = REGN[as.character(region)], com, name, deaths,
            expected = round(expected, 1), crude = round(crude_smr, 3),
            k40 = round(smr_tp_k40, 3), k60 = round(smr_tp_k60, 3),
            k80 = round(smr_tp_k80, 3), k150 = round(smr_tp_k150, 3),
            mrf = round(smr_mrf, 3)) %>% arrange(desc(deaths))
write.csv(DET, path_tab("farsouth_comuna_detail.csv"), row.names = FALSE)
cat("\n===== FAR-SOUTH COMUNA DETAIL (Aysen + Magallanes) =====\n")
print(as.data.frame(DET), row.names = FALSE)

## ---- calibration on the comunas that carry real information -----------------
big <- df %>% filter(deaths >= 100)
cal <- do.call(rbind, lapply(names(FITS), function(nm) {
  s <- big[[paste0("smr_", nm)]]
  fitlm <- lm(log(s) ~ log(big$crude_smr))
  fs <- big$region %in% c(11, 12)
  data.frame(model = nm, n_big = nrow(big),
             slope = unname(coef(fitlm)[2]),
             rmse = sqrt(mean((log(s) - log(big$crude_smr))^2)),
             mean_logratio_all = mean(log(s / big$crude_smr)),
             mean_logratio_farsouth = mean(log(s[fs] / big$crude_smr[fs])),
             n_farsouth_big = sum(fs), stringsAsFactors = FALSE)
}))
write.csv(cal, path_tab("largecount_calibration.csv"), row.names = FALSE)
cat(sprintf("\n===== CALIBRATION ON THE %d COMUNAS WITH >=100 SUICIDES =====\n", nrow(big)))
cat("slope = regression of log(smoothed SMR) on log(crude SMR); 1 = no attenuation.\n")
cat("mean_logratio_farsouth = mean log(smoothed/crude) over the large-count Aysen+Magallanes comunas.\n")
print(cal %>% mutate(across(where(is.numeric), ~round(.x, 4))), row.names = FALSE)

## ---- 10-fold CV redone with ZERO PRIOR WEIGHTS instead of row deletion ------
## Row deletion drops unused factor levels from the model frame, which breaks the
## MRF smooth (its penalty is indexed by the full set of 345 comuna levels).
## Refitting with weight 0 on the held-out comunas keeps every level present while
## contributing nothing to the likelihood, so all nine specifications can be
## cross-validated on exactly the same folds.
NB <- readRDS(path_model("adjacency_nb.rds"))$nb[levels(df$comuna)]
SPEC <- list(
  tp_k40   = deaths ~ s(lon, lat, bs = "tp", k = 40)  + offset(log(expected)),
  tp_k60   = deaths ~ s(lon, lat, bs = "tp", k = 60)  + offset(log(expected)),
  tp_k80   = deaths ~ s(lon, lat, bs = "tp", k = 80)  + offset(log(expected)),
  tp_k100  = deaths ~ s(lon, lat, bs = "tp", k = 100) + offset(log(expected)),
  tp_k150  = deaths ~ s(lon, lat, bs = "tp", k = 150) + offset(log(expected)),
  te_6x15  = deaths ~ te(lon, lat, k = c(6, 15))      + offset(log(expected)),
  te_8x25  = deaths ~ te(lon, lat, k = c(8, 25))      + offset(log(expected)),
  gp_k80   = deaths ~ s(lon, lat, bs = "gp", k = 80)  + offset(log(expected)),
  mrf      = deaths ~ s(comuna, bs = "mrf", xt = list(nb = NB), k = 100) + offset(log(expected))
)
set.seed(11); K <- 10; fold <- sample(rep_len(1:K, nrow(df)))
cv_w <- function(f) {
  ll <- 0
  for (k in 1:K) {
    w <- as.numeric(fold != k)
    m <- try(gam(f, family = nb(), data = df, weights = w, method = "REML"), silent = TRUE)
    if (inherits(m, "try-error")) return(NA_real_)
    mu <- as.numeric(predict(m, type = "response"))[fold == k]
    th <- m$family$getTheta(TRUE)
    ll <- ll + sum(dnbinom(df$deaths[fold == k], size = th, mu = mu, log = TRUE))
  }
  ll
}
CVW <- sapply(names(SPEC), function(nm) cv_w(SPEC[[nm]]))
cvtab <- data.frame(model = names(CVW), cv_loglik_zeroweight = as.numeric(CVW))
write.csv(cvtab, path_tab("cv_zeroweight.csv"), row.names = FALSE)
cat("\n===== 10-FOLD OUT-OF-SAMPLE NB LOG-LIKELIHOOD (zero-weight folds, seed 11) =====\n")
cat("higher is better; identical folds for every specification\n")
print(cvtab %>% arrange(desc(cv_loglik_zeroweight)) %>%
        mutate(cv_loglik_zeroweight = round(cv_loglik_zeroweight, 2)), row.names = FALSE)
sink()


## ==========================================================================
## (3) Leave-one-out cross-validation of the MRF surface
## ==========================================================================
# r3e / M13 -- cross-validate the MRF specification on the same folds as 03.
# Row deletion drops unused comuna levels from the model frame, which the MRF
# penalty (indexed by all 345 levels) rejects. gam(drop.unused.levels = FALSE)
# keeps the level set intact, so the identical 10 folds can be used.
suppressPackageStartupMessages({ library(dplyr); library(mgcv) })
out <- DIR_TAB
sink(path_log("03c_log.txt"), split = TRUE)
S <- readRDS(path_model("smoothing_fits.rds")); df <- S$df
NB <- readRDS(path_model("adjacency_nb.rds"))$nb[levels(df$comuna)]
set.seed(11); K <- 10; fold <- sample(rep_len(1:K, nrow(df)))

ll <- 0; ok <- TRUE
for (k in 1:K) {
  tr <- df[fold != k, ]; te <- df[fold == k, ]
  m <- try(gam(deaths ~ s(comuna, bs = "mrf", xt = list(nb = NB), k = 100) + offset(log(expected)),
               family = nb(), data = tr, method = "REML", drop.unused.levels = FALSE), silent = TRUE)
  if (inherits(m, "try-error")) { cat("fold", k, "failed:", as.character(m), "\n"); ok <- FALSE; break }
  mu <- as.numeric(predict(m, newdata = te, type = "response"))
  th <- m$family$getTheta(TRUE)
  ll <- ll + sum(dnbinom(te$deaths, size = th, mu = mu, log = TRUE))
  cat(sprintf("fold %2d ok (n_test = %d)\n", k, nrow(te)))
}
if (ok) cat(sprintf("\nMRF 10-fold out-of-sample NB log-likelihood = %.2f\n", ll))
## sanity: rerun tp_k40 the same way, must match the 03 value (-1484.02)
ll2 <- 0
for (k in 1:K) {
  tr <- df[fold != k, ]; te <- df[fold == k, ]
  m <- gam(deaths ~ s(lon, lat, bs = "tp", k = 40) + offset(log(expected)),
           family = nb(), data = tr, method = "REML", drop.unused.levels = FALSE)
  ll2 <- ll2 + sum(dnbinom(te$deaths, size = m$family$getTheta(TRUE),
                           mu = as.numeric(predict(m, newdata = te, type = "response")), log = TRUE))
}
cat(sprintf("tp_k40 same machinery = %.2f (03_log.txt reports -1484.02)\n", ll2))
write.csv(data.frame(model = c("mrf", "tp_k40_check"), cv_loglik = c(ifelse(ok, ll, NA), ll2)),
          path_tab("cv_mrf.csv"), row.names = FALSE)
sink()


## ==========================================================================
## (4) BYM variants
## ==========================================================================
# ============================================================================
# r3e / M13 part 3 -- BYM-style variants.
#
# stabilized_rates.R calls its output a "small-area (empirical-Bayes)
# age-standardized rate", and the Figure 1 caption calls it a stabilized comuna
# rate -- but the implementation is a PURE SMOOTH SURFACE with no comuna-level
# term at all, so a genuinely distinctive comuna (an isolated high place such as
# Punta Arenas) has no way to depart from its neighbours' surface. That is the
# mechanism behind M13. The standard remedy is the BYM decomposition: a
# spatially structured term plus an unstructured comuna random effect.
#
# Variants fitted here, all NB, REML, same 345 comunas, same 10 folds as 03/03c:
#   mrf          ICAR on the r3b adjacency graph                     (03 baseline best)
#   bym          ICAR + iid comuna random effect
#   tp60_re      thin-plate s(lon,lat,k=60) + iid comuna random effect
#   tp80_re      thin-plate s(lon,lat,k=80) + iid comuna random effect
#   re_only      iid comuna random effect alone (no spatial term)
# Cross-validation uses drop.unused.levels = FALSE so held-out comunas keep their
# factor level; their random effect is then unidentified by the training data and
# shrinks to zero, i.e. the held-out prediction uses only the spatial part --
# which is the honest out-of-sample prediction for such a model.
#
# Outputs: bym_comparison.csv, bym_region_aggregate.csv, bym_farsouth.csv, 03d_log.txt
# ============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(mgcv) })
out <- DIR_TAB
sink(path_log("03d_log.txt"), split = TRUE)
S <- readRDS(path_model("smoothing_fits.rds")); df <- S$df; Rref <- S$Rref
NB <- readRDS(path_model("adjacency_nb.rds"))$nb[levels(df$comuna)]
REGN <- c(`1`="Tarapaca",`2`="Antofagasta",`3`="Atacama",`4`="Coquimbo",`5`="Valparaiso",
          `6`="O'Higgins",`7`="Maule",`8`="Biobio",`9`="Araucania",`10`="Los Lagos",
          `11`="Aysen",`12`="Magallanes",`13`="R.M.",`14`="Los Rios",`15`="Arica",`16`="Nuble")

SPEC <- list(
  tp_k40  = deaths ~ s(lon, lat, bs = "tp", k = 40) + offset(log(expected)),
  tp_k60  = deaths ~ s(lon, lat, bs = "tp", k = 60) + offset(log(expected)),
  mrf     = deaths ~ s(comuna, bs = "mrf", xt = list(nb = NB), k = 100) + offset(log(expected)),
  bym     = deaths ~ s(comuna, bs = "mrf", xt = list(nb = NB), k = 100) +
                     s(comuna, bs = "re") + offset(log(expected)),
  tp60_re = deaths ~ s(lon, lat, bs = "tp", k = 60) + s(comuna, bs = "re") + offset(log(expected)),
  tp80_re = deaths ~ s(lon, lat, bs = "tp", k = 80) + s(comuna, bs = "re") + offset(log(expected)),
  re_only = deaths ~ s(comuna, bs = "re") + offset(log(expected))
)
FIT <- lapply(SPEC, function(f)
  gam(f, family = nb(), data = df, method = "REML", drop.unused.levels = FALSE))

set.seed(11); K <- 10; fold <- sample(rep_len(1:K, nrow(df)))
cvf <- function(f) {
  ll <- 0
  for (k in 1:K) {
    tr <- df[fold != k, ]; te <- df[fold == k, ]
    m <- try(gam(f, family = nb(), data = tr, method = "REML", drop.unused.levels = FALSE),
             silent = TRUE)
    if (inherits(m, "try-error")) return(NA_real_)
    mu <- as.numeric(predict(m, newdata = te, type = "response"))
    ll <- ll + sum(dnbinom(te$deaths, size = m$family$getTheta(TRUE), mu = mu, log = TRUE))
  }
  ll
}
CV <- sapply(names(SPEC), function(nm) { v <- cvf(SPEC[[nm]]); cat(nm, "CV =", round(v, 2), "\n"); v })

for (nm in names(FIT)) df[[paste0("smr_", nm)]] <- predict(FIT[[nm]], type = "response") / df$expected

CMP <- do.call(rbind, lapply(names(FIT), function(nm) {
  m <- FIT[[nm]]; s <- summary(m); sm <- df[[paste0("smr_", nm)]]
  mag_agg <- sum(sm[df$region == 12] * df$expected[df$region == 12]) / sum(df$expected[df$region == 12])
  ays_agg <- sum(sm[df$region == 11] * df$expected[df$region == 11]) / sum(df$expected[df$region == 11])
  big <- df$deaths >= 100
  data.frame(model = nm, edf = sum(s$edf), theta = m$family$getTheta(TRUE),
             REML = m$gcv.ubre, AIC = AIC(m), dev_expl = s$dev.expl * 100,
             cv_loglik = CV[[nm]],
             mag_agg = mag_agg, ays_agg = ays_agg,
             mag_unw = mean(sm[df$region == 12]),
             punta_arenas = sm[df$com == 12101],
             calib_slope = unname(coef(lm(log(sm[big]) ~ log(df$crude_smr[big])))[2]),
             stringsAsFactors = FALSE)
}))
mag_crude_agg <- sum(df$deaths[df$region == 12]) / sum(df$expected[df$region == 12])
ays_crude_agg <- sum(df$deaths[df$region == 11]) / sum(df$expected[df$region == 11])
pa_crude <- df$crude_smr[df$com == 12101]
CMP$mag_gap_pct <- (CMP$mag_agg / mag_crude_agg - 1) * 100
CMP$pa_gap_pct  <- (CMP$punta_arenas / pa_crude - 1) * 100
write.csv(CMP, path_tab("bym_comparison.csv"), row.names = FALSE)
cat(sprintf("\nreference: Magallanes aggregate crude SMR %.4f ; Aysen %.4f ; Punta Arenas %.4f\n",
            mag_crude_agg, ays_crude_agg, pa_crude))
cat("\n===== BYM VARIANTS =====\n")
print(CMP %>% transmute(model, edf = round(edf, 1), REML = round(REML, 2), AIC = round(AIC, 1),
        cv = round(cv_loglik, 2), Mag_agg = round(mag_agg, 3), gap = round(mag_gap_pct, 1),
        PuntaArenas = round(punta_arenas, 3), pa_gap = round(pa_gap_pct, 1),
        Mag_unweighted = round(mag_unw, 3), slope = round(calib_slope, 3)), row.names = FALSE)

## region aggregates for every variant
wexp <- df$expected
AGG <- df %>% group_by(region) %>%
  summarise(deaths = sum(deaths), crude = sum(deaths) / sum(expected),
            across(starts_with("smr_"), ~ sum(.x * expected) / sum(expected)), .groups = "drop") %>%
  mutate(region_name = REGN[as.character(region)])
write.csv(AGG, path_tab("bym_region_aggregate.csv"), row.names = FALSE)
cat("\n===== REGION AGGREGATE SMR, observed vs fitted (expected-weighted) =====\n")
print(as.data.frame(AGG %>% transmute(region_name, deaths, crude = round(crude, 3),
  k40 = round(smr_tp_k40, 3), k60 = round(smr_tp_k60, 3), mrf = round(smr_mrf, 3),
  bym = round(smr_bym, 3), tp60_re = round(smr_tp60_re, 3),
  gap_k40 = round((smr_tp_k40 / crude - 1) * 100, 1),
  gap_bym = round((smr_bym / crude - 1) * 100, 1))), row.names = FALSE)
cat(sprintf("\nmean |gap| across the 16 regions: k40 %.1f%%  k60 %.1f%%  mrf %.1f%%  bym %.1f%%  tp60_re %.1f%%\n",
  mean(abs(AGG$smr_tp_k40/AGG$crude - 1))*100, mean(abs(AGG$smr_tp_k60/AGG$crude - 1))*100,
  mean(abs(AGG$smr_mrf/AGG$crude - 1))*100, mean(abs(AGG$smr_bym/AGG$crude - 1))*100,
  mean(abs(AGG$smr_tp60_re/AGG$crude - 1))*100))

## far-south comuna detail
cs <- read.csv(path_derived("comuna_suicide.csv"))[, c("com", "name")]
FS <- df %>% filter(region %in% c(11, 12)) %>% left_join(cs, by = "com") %>%
  transmute(name, deaths, crude = round(crude_smr, 3), k40 = round(smr_tp_k40, 3),
            k60 = round(smr_tp_k60, 3), mrf = round(smr_mrf, 3), bym = round(smr_bym, 3),
            tp60_re = round(smr_tp60_re, 3)) %>% arrange(desc(deaths))
write.csv(FS, path_tab("bym_farsouth.csv"), row.names = FALSE)
cat("\n===== FAR-SOUTH COMUNA DETAIL =====\n"); print(as.data.frame(FS), row.names = FALSE)

## north/south smoothed rate ratios
NS <- do.call(rbind, lapply(names(FIT), function(nm) {
  rate <- df[[paste0("smr_", nm)]] * Rref; al <- abs(df$lat)
  data.frame(model = nm, north_le30 = mean(rate[al <= 30]), south_ge42 = mean(rate[al >= 42]),
             ratio_S_over_N = mean(rate[al >= 42]) / mean(rate[al <= 30]),
             south_ge46 = mean(rate[al >= 46]),
             ratio_46_over_N = mean(rate[al >= 46]) / mean(rate[al <= 30]),
             magallanes_mean_rate = mean(rate[df$region == 12]),
             min_rate = min(rate), max_rate = max(rate)) }))
write.csv(NS, path_tab("bym_northsouth.csv"), row.names = FALSE)
cat("\n===== NORTH/SOUTH MEAN SMOOTHED RATE (/100k/yr) =====\n")
print(NS %>% mutate(across(where(is.numeric), ~round(.x, 3))), row.names = FALSE)
saveRDS(list(df = df, FIT = FIT, Rref = Rref), path_model("bym_fits.rds"))
sink()


## ==========================================================================
## (5) Figure 1 with the chosen surface (default BYM) + comuna_stab_rate_bym.csv
## ==========================================================================
# ============================================================================
# r3e / M13 -- regenerate Figure 1 with the corrected small-area surface.
#
# STARTS FROM revision1/ac2/fig1_redesign.R (the AC2 accessibility redesign that
# produced fig_horizontal_chile_v2.png), NOT from the original
# fig_horizontal_chile.R, so the Okabe-Ito palette, the per-cause linetypes and
# linewidths, the direct end-of-line ggrepel labels, the raised background-point
# contrast (alpha 0.30) and the legend removal are all preserved verbatim.
#
# THE ONLY CHANGE is the surface that shades the map panel: the published
# comuna_stab_rate.csv (thin-plate s(lon,lat,k=40)) is replaced by the
# specification selected in 03/03b/03c/03d, written to r3e/comuna_stab_rate_v3.csv.
# The cause-curve panel underneath is untouched -- it never used the map surface.
#
# Outputs: r3e/fig_horizontal_chile_v3.png (+ staged copy at figs/), and
#   r3e/fig1_map_panel_compare.png, an old-vs-new map-panel diagnostic that is
#   NOT a manuscript figure.
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(sf); library(mgcv)
  library(chilemapas); library(patchwork); library(ggrepel)
})
OUT <- DIR_TAB
sf_use_s2(FALSE)
sink(path_log("04_log.txt"), split = TRUE)

## "bym" is the specification the published Figure 1 uses; the working
## repository defaulted to "mrf" and set R3E_SPEC=bym on the command line.
CHOSEN <- Sys.getenv("R3E_SPEC", "bym")
cat("chosen surface specification:", CHOSEN, "\n")

YRS <- 2002:2023
nyr <- length(YRS)

## ---------- refit the chosen surface and write the new stabilized rates -----
S <- readRDS(path_model("smoothing_fits.rds"))
df <- S$df; Rref <- S$Rref
NB <- readRDS(path_model("adjacency_nb.rds"))$nb[levels(df$comuna)]
SPEC <- list(
  tp_k40 = deaths ~ s(lon, lat, bs = "tp", k = 40) + offset(log(expected)),
  tp_k60 = deaths ~ s(lon, lat, bs = "tp", k = 60) + offset(log(expected)),
  tp_k80 = deaths ~ s(lon, lat, bs = "tp", k = 80) + offset(log(expected)),
  mrf    = deaths ~ s(comuna, bs = "mrf", xt = list(nb = NB), k = 100) + offset(log(expected)),
  bym    = deaths ~ s(comuna, bs = "mrf", xt = list(nb = NB), k = 100) +
                    s(comuna, bs = "re") + offset(log(expected))
)
m_new <- gam(SPEC[[CHOSEN]], family = nb(), data = df, method = "REML",
             drop.unused.levels = FALSE)
m_old <- gam(SPEC[["tp_k40"]], family = nb(), data = df, method = "REML")
df$smr_new  <- predict(m_new, type = "response") / df$expected
df$smr_old  <- predict(m_old, type = "response") / df$expected
df$rate_new <- df$smr_new * Rref
df$rate_old <- df$smr_old * Rref
write.csv(df[, c("com", "rate_new")] %>% rename(rate = rate_new),
          path_derived("comuna_stab_rate_bym.csv"), row.names = FALSE)
cat(sprintf("new surface: edf %.1f, theta %.1f, REML %.2f; rate range %.1f-%.1f, median %.1f\n",
            sum(summary(m_new)$edf), m_new$family$getTheta(TRUE), m_new$gcv.ubre,
            min(df$rate_new), max(df$rate_new), median(df$rate_new)))
cat(sprintf("old surface: edf %.1f, theta %.1f, REML %.2f; rate range %.1f-%.1f, median %.1f\n",
            sum(summary(m_old)$edf), m_old$family$getTheta(TRUE), m_old$gcv.ubre,
            min(df$rate_old), max(df$rate_old), median(df$rate_old)))

## ---------- cause curves: unchanged from ac2/fig1_redesign.R L18-49 ---------
deaths <- read.csv(path_derived("deaths_long.csv"))
pop    <- read.csv(path_derived("pop_long.csv"))
relab <- c(Suicide="Suicide", Transport="Transport", Falls="Falls",
           Drowning="Drowning", Poisoning="Accidental poisoning",
           Fire="Fire/smoke", Homicide="Homicide")
dc <- deaths %>% filter(year %in% YRS, cause %in% names(relab)) %>%
  mutate(cause = unname(relab[cause])) %>%
  group_by(cause, com) %>% summarise(deaths = sum(deaths), .groups = "drop")
ppy <- pop %>% filter(year %in% YRS) %>% group_by(com) %>%
  summarise(py = sum(pop), .groups = "drop")
cs <- read.csv(path_derived("comuna_suicide.csv"))[, c("com", "lat")]
causes <- c("Suicide","Falls","Drowning","Fire/smoke","Accidental poisoning","Transport","Homicide")
cc <- expand.grid(cause = causes, com = cs$com) %>%
  left_join(dc, by = c("cause","com")) %>% left_join(cs, by = "com") %>%
  left_join(ppy, by = "com") %>%
  mutate(deaths = ifelse(is.na(deaths), 0, deaths), south = -lat,
         rate = deaths/py*1e5, cause = factor(cause, levels = causes)) %>%
  filter(!is.na(py) & py > 0)
grid <- data.frame(south = seq(min(cc$south), max(cc$south), length = 250), py = 1e5*nyr)
pred <- bind_rows(lapply(causes, function(k) {
  m <- gam(deaths ~ s(south, k = 6) + offset(log(py)), family = quasipoisson,
           data = subset(cc, cause == k))
  data.frame(south = grid$south, cause = k, rate = exp(predict(m, grid))/nyr) }))
pred$cause <- factor(pred$cause, levels = causes)

PAL_OI <- c("Suicide"="#000000","Drowning"="#0072B2","Fire/smoke"="#D55E00",
            "Accidental poisoning"="#E69F00","Transport"="#56B4E9",
            "Homicide"="#CC79A7","Falls"="#009E73")
LTY <- c("Suicide"="solid","Falls"="dotted","Drowning"="longdash","Fire/smoke"="dashed",
         "Accidental poisoning"="dotdash","Transport"="twodash","Homicide"="31")
LWD <- c("Suicide"=1.6,"Falls"=0.9,"Drowning"=1.0,"Fire/smoke"=1.0,
         "Accidental poisoning"=1.0,"Transport"=1.0,"Homicide"=1.0)

## ---------- rotated map, identical geometry pipeline ------------------------
geo0 <- sf::st_as_sf(chilemapas::mapa_comunas); geo0$com <- as.integer(geo0$codigo_comuna)
XR <- c(min(cc$south) - 0.5, max(cc$south) + 0.5)
make_map <- function(rate_tbl, title) {
  geo <- left_join(geo0, rate_tbl, by = "com")
  geo <- st_transform(geo, 4326)
  geo <- suppressWarnings(st_crop(geo, xmin = -76, xmax = -66, ymin = -56, ymax = -17))
  geo <- suppressWarnings(st_cast(st_collection_extract(geo, "POLYGON"), "MULTIPOLYGON"))
  geo <- geo %>% group_by(com, rate) %>% summarise(.groups = "drop")
  rot <- st_geometry(geo) * matrix(c(0,-1,1,0), 2, 2)
  co <- st_coordinates(rot); nc <- ncol(co)
  mp <- data.frame(X = co[,1], Y = co[,2],
                   grp = do.call(paste, c(as.data.frame(co[,3:nc, drop = FALSE]), sep = "_")),
                   rate = pmin(geo$rate[co[,nc]], 25))
  ggplot(mp, aes(X, Y, group = grp, fill = rate)) +
    geom_polygon(colour = "grey85", linewidth = 0.05) +
    scale_fill_gradientn(colours = SEQ_RED, name = "Age-standardized\nsuicide rate / 100k",
                         na.value = "grey88",
                         guide = guide_colourbar(title.position = "top", title.hjust = 0)) +
    coord_cartesian(xlim = XR, expand = FALSE) +
    labs(title = title) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0, colour = INK, margin = margin(b = 2)),
          legend.position = "top", legend.justification = "left", legend.direction = "horizontal",
          legend.key.width = unit(0.9,"cm"), legend.key.height = unit(0.2,"cm"),
          legend.title = element_text(size = 7.5), legend.text = element_text(size = 7),
          legend.margin = margin(2,0,0,2), plot.margin = margin(4,6,0,6))
}
p_map <- make_map(df %>% transmute(com, rate = rate_new), "The geography of injury death along Chile")

lab <- pred %>% group_by(cause) %>% slice_max(south, n = 1) %>% ungroup() %>%
  mutate(label = as.character(cause))
p_cur <- ggplot(pred, aes(south, rate, colour = cause)) +
  geom_point(data = cc, aes(south, rate, colour = cause), alpha = 0.30, size = 0.5,
             shape = 16, show.legend = FALSE) +
  geom_line(aes(linetype = cause, linewidth = cause)) +
  geom_text_repel(data = lab, aes(label = label), size = 2.9, fontface = "bold",
                  direction = "y", hjust = 1, bg.color = "white", bg.r = 0.15,
                  nudge_x = -0.15, xlim = c(XR[2]-9, XR[2]-0.1), ylim = c(0.3, 29.7),
                  box.padding = 0.18, point.padding = 0.25, force = 2,
                  segment.size = 0.25, segment.colour = "grey55",
                  min.segment.length = 0.15, seed = 7, show.legend = FALSE) +
  scale_colour_manual(values = PAL_OI, guide = "none") +
  scale_linetype_manual(values = LTY, guide = "none") +
  scale_linewidth_manual(values = LWD, guide = "none") +
  scale_x_continuous(limits = XR, expand = c(0,0), labels = function(x) paste0(x,"°S")) +
  coord_cartesian(ylim = c(0,30)) +
  labs(x = "Latitude  →  toward the pole", y = "Rate / 100,000 / yr") +
  theme_suicide(base_size = 11) +
  theme(legend.position = "none", plot.margin = margin(0,6,4,6))

OUTNAME <- Sys.getenv("R3E_OUT", "fig_horizontal_chile_v3.png")
fig <- p_map / p_cur + plot_layout(heights = c(1.0, 1.7))
ggsave(path_fig(OUTNAME), fig, width = 10, height = 6.6, dpi = 200, bg = "white")
cat("wrote outputs/figures/", OUTNAME, "\n", sep = "")

## ---------- diagnostic: old vs new map panel (not a manuscript figure) ------
cmp <- (make_map(df %>% transmute(com, rate = rate_old),
                 sprintf("OLD: thin-plate s(lon,lat,k=40), edf %.0f", sum(summary(m_old)$edf))) /
        make_map(df %>% transmute(com, rate = rate_new),
                 sprintf("NEW: %s, edf %.0f", CHOSEN, sum(summary(m_new)$edf))))
ggsave(file.path(OUT, "fig1_map_panel_compare.png"), cmp, width = 10, height = 5.4,
       dpi = 200, bg = "white")
cat("wrote fig1_map_panel_compare.png\n")

## ---------- numbers the caption / Methods may need --------------------------
al <- abs(df$lat)
ns <- data.frame(
  surface = c("old_tp_k40", paste0("new_", CHOSEN)),
  north_le30 = c(mean(df$rate_old[al <= 30]), mean(df$rate_new[al <= 30])),
  south_ge42 = c(mean(df$rate_old[al >= 42]), mean(df$rate_new[al >= 42])),
  ratio_S_over_N = c(mean(df$rate_old[al >= 42])/mean(df$rate_old[al <= 30]),
                     mean(df$rate_new[al >= 42])/mean(df$rate_new[al <= 30])),
  magallanes_mean = c(mean(df$rate_old[df$region == 12]), mean(df$rate_new[df$region == 12])),
  punta_arenas = c(df$rate_old[df$com == 12101], df$rate_new[df$com == 12101]),
  range_lo = c(min(df$rate_old), min(df$rate_new)),
  range_hi = c(max(df$rate_old), max(df$rate_new)),
  median = c(median(df$rate_old), median(df$rate_new)))
write.csv(ns, path_tab("fig1_caption_numbers.csv"), row.names = FALSE)
cat("\n===== FIGURE 1 CAPTION / METHODS NUMBERS =====\n")
print(ns %>% mutate(across(where(is.numeric), ~round(.x, 3))), row.names = FALSE)
cat(sprintf("\ncrude comuna rate at Punta Arenas = %.2f /100k/yr ; Magallanes crude regional rate = %.2f\n",
            df$crude_smr[df$com == 12101]*Rref,
            sum(df$deaths[df$region == 12])/sum(df$expected[df$region == 12])*Rref))
sink()



## ==========================================================================
## (6) BYM fit-only: variance components of the Figure 1 surface (Methods: SD 0.31 and 0.21)
## ==========================================================================
# r3e / M13 -- BYM variants, fits only (no CV; see 03d_log.txt / PROPOSAL for why
# leave-one-comuna-out CV cannot validate a comuna-specific random effect).
suppressPackageStartupMessages({ library(dplyr); library(mgcv) })
out <- DIR_TAB
sink(path_log("03e_log.txt"), split = TRUE)
S <- readRDS(path_model("smoothing_fits.rds")); df <- S$df; Rref <- S$Rref
NB <- readRDS(path_model("adjacency_nb.rds"))$nb[levels(df$comuna)]
REGN <- c(`11`="Aysen",`12`="Magallanes")

SPEC <- list(
  tp_k40  = deaths ~ s(lon, lat, bs = "tp", k = 40) + offset(log(expected)),
  mrf     = deaths ~ s(comuna, bs = "mrf", xt = list(nb = NB), k = 100) + offset(log(expected)),
  bym     = deaths ~ s(comuna, bs = "mrf", xt = list(nb = NB), k = 100) +
                     s(comuna, bs = "re") + offset(log(expected)),
  tp60_re = deaths ~ s(lon, lat, bs = "tp", k = 60) + s(comuna, bs = "re") + offset(log(expected)),
  tp40_re = deaths ~ s(lon, lat, bs = "tp", k = 40) + s(comuna, bs = "re") + offset(log(expected)),
  re_only = deaths ~ s(comuna, bs = "re") + offset(log(expected))
)
FIT <- lapply(names(SPEC), function(nm) {
  cat("fitting", nm, "...\n"); flush.console()
  gam(SPEC[[nm]], family = nb(), data = df, method = "REML", drop.unused.levels = FALSE) })
names(FIT) <- names(SPEC)
for (nm in names(FIT)) df[[paste0("smr_", nm)]] <- predict(FIT[[nm]], type = "response") / df$expected

mag_crude <- sum(df$deaths[df$region == 12]) / sum(df$expected[df$region == 12])
ays_crude <- sum(df$deaths[df$region == 11]) / sum(df$expected[df$region == 11])
pa_crude  <- df$crude_smr[df$com == 12101]
big <- df$deaths >= 100
CMP <- do.call(rbind, lapply(names(FIT), function(nm) {
  m <- FIT[[nm]]; s <- summary(m); sm <- df[[paste0("smr_", nm)]]
  agg <- function(r) sum(sm[df$region == r] * df$expected[df$region == r]) /
                     sum(df$expected[df$region == r])
  data.frame(model = nm, edf = sum(s$edf), theta = m$family$getTheta(TRUE),
             REML = m$gcv.ubre, AIC = AIC(m), dev_expl = s$dev.expl * 100,
             mag_agg = agg(12), mag_gap = (agg(12)/mag_crude - 1)*100,
             ays_agg = agg(11), ays_gap = (agg(11)/ays_crude - 1)*100,
             mag_unweighted_mean = mean(sm[df$region == 12]),
             punta_arenas = sm[df$com == 12101],
             pa_gap = (sm[df$com == 12101]/pa_crude - 1)*100,
             calib_slope = unname(coef(lm(log(sm[big]) ~ log(df$crude_smr[big])))[2]),
             rate_min = min(sm*Rref), rate_max = max(sm*Rref), rate_med = median(sm*Rref),
             stringsAsFactors = FALSE) }))
cat(sprintf("\nreference crude: Magallanes aggregate %.4f, Aysen %.4f, Punta Arenas %.4f\n",
            mag_crude, ays_crude, pa_crude))
cat("\n===== BYM VARIANTS (fits only) =====\n")
print(CMP %>% mutate(across(where(is.numeric), ~round(.x, 3))), row.names = FALSE)
write.csv(CMP, path_tab("bym_fitonly_comparison.csv"), row.names = FALSE)

## region aggregate accuracy across all 16 regions
AGG <- df %>% group_by(region) %>%
  summarise(crude = sum(deaths)/sum(expected),
            across(starts_with("smr_"), ~ sum(.x*expected)/sum(expected)), .groups = "drop")
cat("\nmean |relative gap| across the 16 regions (expected-weighted aggregates):\n")
for (nm in names(FIT))
  cat(sprintf("  %-8s %.2f%%\n", nm, mean(abs(AGG[[paste0("smr_", nm)]]/AGG$crude - 1))*100))
write.csv(AGG, path_tab("bym_fitonly_region_aggregate.csv"), row.names = FALSE)

## far-south detail
cs <- read.csv(path_derived("comuna_suicide.csv"))[, c("com","name")]
FS <- df %>% filter(region %in% c(11,12)) %>% left_join(cs, by = "com") %>%
  transmute(name, deaths, crude = round(crude_smr,3),
            k40 = round(smr_tp_k40,3), mrf = round(smr_mrf,3), bym = round(smr_bym,3),
            tp40_re = round(smr_tp40_re,3), tp60_re = round(smr_tp60_re,3)) %>%
  arrange(desc(deaths))
cat("\n===== FAR-SOUTH COMUNA DETAIL =====\n"); print(as.data.frame(FS), row.names = FALSE)
write.csv(FS, path_tab("bym_fitonly_farsouth.csv"), row.names = FALSE)

## north/south + variance components
al <- abs(df$lat)
NS <- do.call(rbind, lapply(names(FIT), function(nm) {
  r <- df[[paste0("smr_", nm)]] * Rref
  data.frame(model = nm, north_le30 = mean(r[al<=30]), south_ge42 = mean(r[al>=42]),
             ratio = mean(r[al>=42])/mean(r[al<=30]),
             magallanes_mean_rate = mean(r[df$region==12]),
             punta_arenas_rate = r[df$com==12101]) }))
NS <- rbind(NS, data.frame(model = "CRUDE", north_le30 = mean(df$crude_smr[al<=30]*Rref),
  south_ge42 = mean(df$crude_smr[al>=42]*Rref),
  ratio = mean(df$crude_smr[al>=42])/mean(df$crude_smr[al<=30]),
  magallanes_mean_rate = mean(df$crude_smr[df$region==12]*Rref),
  punta_arenas_rate = pa_crude*Rref))
cat("\n===== NORTH/SOUTH SMOOTHED RATE (/100k/yr) =====\n")
print(NS %>% mutate(across(where(is.numeric), ~round(.x,3))), row.names = FALSE)
write.csv(NS, path_tab("bym_fitonly_northsouth.csv"), row.names = FALSE)
cat("\n===== VARIANCE COMPONENTS (bym) =====\n"); print(gam.vcomp(FIT$bym, conf.lev = 0.95))
saveRDS(list(df = df, FIT = FIT, Rref = Rref), path_model("bym_fitonly.rds"))
sink()

