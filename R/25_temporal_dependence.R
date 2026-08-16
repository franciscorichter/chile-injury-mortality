#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 25_temporal_dependence.R
##
## PAPER RESULTS PRODUCED  (final manuscript)
##   * Table S19 — residual TEMPORAL dependence, the direct analogue of the
##       residual Moran's I diagnostic: per-comuna lag-k autocorrelation of the
##       deviance residuals, averaged over the 345 comunas, against a null that
##       permutes the order of periods (or years) independently within each
##       comuna 1,999 times. The excess over the permutation mean, its z, and a
##       one-sided p are the reported quantities.
##   * Table S20 — model-based AR(1) check on the spatio-temporal panel, with
##       the family note that mgcv::bam's `rho` is unused for count families
##       (verified: maximum absolute coefficient change < 1e-7), so panel (a)
##       uses a Gaussian working response and panels (b)-(c) use gamm + corAR1,
##       which estimates the autoregressive parameter.
##   * Table S21 — comuna-block bootstrap standard errors (999 resamples of the
##       345 comunas with replacement, each comuna entering as one block with
##       all of its periods) and the resulting design effect, with the pooled
##       cross-section as the reference that has no scope for serial correlation.
##   * Figure S14 — outputs/figures/fig_temporal_dependence.png.
##   * Abstract / Discussion — the temporal-dependence clause added for R1 AC8.
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
##          outputs/models/panel_gamm_models.rds  (written by R/20)
## OUTPUTS  outputs/tables/temporal_ac_*.csv, ar1_*.csv, block_bootstrap.csv,
##          annual_sparsity.csv, tables_S24_S26.tex
##          outputs/figures/fig_temporal_dependence.png
##          outputs/logs/KEY_NUMBERS.txt
##          outputs/models/{period_panel_temporal,block_bootstrap_draws}.rds
##
## REPRODUCIBILITY. Section (3)'s bootstrap runs under parallel::mclapply().
## A plain set.seed() does NOT make that reproducible, and neither
## L'Ecuyer-CMRG nor mc.reset.stream() alone makes it invariant to the core
## count. Every resample is therefore drawn in the parent process before any
## fork; the workers draw nothing. Do not move that draw inside the worker.
## Verified identical at mc.cores = 2 and mc.cores = 8. Sections (1) and (4)
## use ordinary single-process set.seed() inside perm_test() and are
## reproducible as written.
##
## MUST RUN AFTER R/20. SLOW: the annual panel is a 7,590-cell bam fit, the
## block bootstrap is 4,999 refits, and the gamm+corAR1 fits are slow; allow
## 1.5-2.5 hours. NOTE the LaTeX fragment is still named tables_S24_S26.tex
## from the drafting round; in the final manuscript these are Tables S19-S21.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## (0) Shared panel assembly
## ==========================================================================
## r3d/00_common.R — shared panel construction + temporal-dependence statistics.
##
## Panel construction is COPIED VERBATIM (block structure, per-period indirect
## standardization offset, covariate scaling) from revision1/r2c/panel_gamm.R,
## which itself follows multiyear/period_interaction.R. Nothing is reinvented.
## The only generalization: `mkpanel()` takes an arbitrary (y0,y1) block, so the
## same code builds both the 6-period panel and the 22-year annual panel.

suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})

OUT <- DIR_TAB

.D   <- read.csv(path_derived("deaths_long.csv"))
.P   <- read.csv(path_derived("pop_long.csv"))
.cs  <- read.csv(path_derived("comuna_suicide.csv"))[, c("com","lat","lon")]
.cov <- read.csv(path_derived("comuna_covariates.csv"))
names(.cov)[names(.cov) == "comuna_code"] <- "com"

base0 <- .cs %>%
  left_join(.cov[, c("com","poverty_rate","pct_rural","pct_indigenous")], by = "com") %>%
  mutate(abslat = abs(lat)) %>%
  filter(!is.na(poverty_rate) & !is.na(pct_rural) & !is.na(pct_indigenous))

## --- one panel cell block: identical to r2c/panel_gamm.R::mkpanel -----------
mkpanel <- function(b, label = NULL) {
  y0 <- b[1]; y1 <- b[2]
  Dw <- .D %>% filter(year >= y0, year <= y1)
  Pw <- .P %>% filter(year >= y0, year <= y1)
  py <- Pw %>% group_by(com, g) %>% summarise(py = sum(pop), .groups = "drop")
  Pg <- py %>% group_by(g) %>% summarise(Pg = sum(py), .groups = "drop")
  dcg <- Dw %>% group_by(com, g, cause) %>% summarise(dn = sum(deaths), .groups = "drop")
  natr <- dcg %>% filter(cause == "Suicide") %>% group_by(g) %>%
    summarise(Dn = sum(dn), .groups = "drop") %>%
    left_join(Pg, by = "g") %>% mutate(rate = Dn / Pg)
  expc <- py %>% left_join(natr, by = "g") %>% mutate(e = py * rate) %>%
    group_by(com) %>% summarise(expected = sum(e, na.rm = TRUE), .groups = "drop")
  dcc <- Dw %>% filter(cause == "Suicide") %>% group_by(com) %>%
    summarise(deaths = sum(deaths), .groups = "drop")
  base0 %>%
    left_join(dcc, by = "com") %>% left_join(expc, by = "com") %>%
    mutate(deaths   = ifelse(is.na(deaths), 0, deaths),
           expected = ifelse(is.na(expected) | expected <= 0, 1e-4, expected),
           period   = if (is.null(label)) sprintf("%d-%d", y0, y1) else label)
}

build_panel <- function(blocks, labels = NULL) {
  if (is.null(labels)) labels <- sapply(blocks, function(b) sprintf("%d-%d", b[1], b[2]))
  pan <- bind_rows(lapply(seq_along(blocks),
                          function(i) mkpanel(blocks[[i]], labels[i])))
  pan %>% mutate(
    zPov   = scale(poverty_rate)[, 1], zLat = scale(abslat)[, 1],
    zRur   = scale(pct_rural)[, 1],    zInd = scale(pct_indigenous)[, 1],
    period = factor(period, levels = labels),
    pidx   = as.numeric(period),
    com_f  = factor(com))
}

PERIOD_BLOCKS <- list(c(2002,2005), c(2006,2009), c(2010,2013),
                      c(2014,2017), c(2018,2021), c(2022,2023))
YEAR_BLOCKS   <- lapply(2002:2023, function(y) c(y, y))

## --- temporal-dependence statistics ----------------------------------------
## Direct temporal analogue of the Moran diagnostic. Space is replaced by the
## within-comuna time line; the neighbour relation is "consecutive period".
##
##   r_i  = sum_{t<T} u_it u_i,t+1 / sum_t u_it^2 ,  u_it = e_it - mean_t e_it
##   rbar = mean_i r_i                        (primary: "mean within-comuna lag-1")
##   I_T  = pooled version (all comunas share one numerator and denominator)
##
## Inference: permute the ORDER OF PERIODS INDEPENDENTLY WITHIN EACH COMUNA.
## This holds each comuna's residual set fixed (so comuna-level heterogeneity,
## overdispersion and the spatial pattern are all preserved) and destroys only
## the temporal ordering -- the exact temporal counterpart of permuting
## residuals across comunas for Moran's I. Under exchangeability of periods
## within comuna the reference distribution is exact; in particular it
## automatically absorbs the O(-1/(T-1)) small-T bias of r_i.

lag_stats <- function(E, lag = 1) {
  # E: n x T matrix of residuals, rows = comunas, columns = time in order
  U   <- E - rowMeans(E)
  num <- rowSums(U[, 1:(ncol(U) - lag), drop = FALSE] *
                 U[, (1 + lag):ncol(U),  drop = FALSE])
  den <- rowSums(U^2)
  ri  <- ifelse(den > 0, num / den, NA_real_)
  list(ri = ri,
       rbar = mean(ri, na.rm = TRUE),
       IT   = sum(num) / (sum(den) * (ncol(U) - lag) / ncol(U)))
}

perm_test <- function(E, lag = 1, B = 1999, seed = 20260815) {
  set.seed(seed)
  obs <- lag_stats(E, lag)
  n <- nrow(E); Tt <- ncol(E)
  nullr <- numeric(B); nullI <- numeric(B)
  for (b in seq_len(B)) {
    Ep <- t(apply(E, 1, function(x) x[sample.int(Tt)]))
    s  <- lag_stats(Ep, lag)
    nullr[b] <- s$rbar; nullI[b] <- s$IT
  }
  pv <- function(o, nl) {
    p_up <- (1 + sum(nl >= o)) / (1 + length(nl))
    p_dn <- (1 + sum(nl <= o)) / (1 + length(nl))
    c(p_upper = p_up, p_lower = p_dn, p_two = min(1, 2 * min(p_up, p_dn)))
  }
  list(lag = lag, B = B,
       rbar_obs = obs$rbar, rbar_null_mean = mean(nullr), rbar_null_sd = sd(nullr),
       rbar_excess = obs$rbar - mean(nullr),
       rbar_z = (obs$rbar - mean(nullr)) / sd(nullr),
       rbar_null_lo = unname(quantile(nullr, .025)),
       rbar_null_hi = unname(quantile(nullr, .975)),
       rbar_p = pv(obs$rbar, nullr),
       IT_obs = obs$IT, IT_null_mean = mean(nullI), IT_null_sd = sd(nullI),
       IT_excess = obs$IT - mean(nullI),
       IT_p = pv(obs$IT, nullI),
       frac_pos = mean(obs$ri > 0, na.rm = TRUE),
       ri = obs$ri, null_rbar = nullr, null_IT = nullI)
}

flat <- function(pt, model, panel, restype) {
  data.frame(panel = panel, model = model, resid_type = restype, lag = pt$lag,
             B = pt$B,
             rbar_obs = pt$rbar_obs, rbar_null_mean = pt$rbar_null_mean,
             rbar_null_sd = pt$rbar_null_sd, rbar_excess = pt$rbar_excess,
             rbar_z = pt$rbar_z,
             rbar_null_lo = pt$rbar_null_lo, rbar_null_hi = pt$rbar_null_hi,
             p_upper = pt$rbar_p["p_upper"], p_two = pt$rbar_p["p_two"],
             IT_obs = pt$IT_obs, IT_null_mean = pt$IT_null_mean,
             IT_excess = pt$IT_excess, IT_p_upper = pt$IT_p["p_upper"],
             IT_p_two = pt$IT_p["p_two"],
             frac_comunas_positive = pt$frac_pos,
             row.names = NULL)
}

## residual matrix from a fitted model + panel, rows=comuna, cols=time in order
resid_matrix <- function(m, pan, type = "deviance") {
  e <- residuals(m, type = type)
  stopifnot(length(e) == nrow(pan))
  d <- data.frame(com = pan$com, pidx = pan$pidx, e = e)
  M <- tapply(d$e, list(factor(d$com), d$pidx), identity)
  stopifnot(!any(is.na(M)))
  M
}


## ==========================================================================
## (1) Period panel: residual temporal autocorrelation vs a within-comuna permutation null
## ==========================================================================
## r3d/01 — TEMPORAL ANALOGUE OF THE MORAN DIAGNOSTIC, comuna x period panel.
##
## Reviewer 3: "temporal dependence ... is completely absent". Everything the
## revision added so far is a STABILITY check (does the estimate move?). This
## script asks the different question Moran's I asks in space: after the model
## has been fitted, is there dependence left in the residuals -- here, between
## consecutive periods within the same comuna?
##
## Models: the two panel models of revision1/r2c/panel_gamm.R, re-used exactly
## (loaded from panel_gamm_models.rds, panel rebuilt and verified row-for-row
## against the stored model frames).
##   A = non-spatial panel GAMM   (zLat+zPov+zRur+zInd + period FE + comuna RE)
##   B = primary spatially adjusted panel GAMM (+ s(lon,lat,k=100), no zLat)
## Two extra reference fits, to show what the comuna random effect is doing:
##   O = covariate-free baseline (offset + period FE only)
##   Bn = model B WITHOUT the comuna random intercept.


pan <- build_panel(PERIOD_BLOCKS)
cat(sprintf("panel rows=%d comunas=%d periods=%d suicides=%d\n",
            nrow(pan), dplyr::n_distinct(pan$com), nlevels(pan$period), sum(pan$deaths)))

## ---- reuse the r2c fits, verifying the panel matches row-for-row ----------
mods <- readRDS(path_model("panel_gamm_models.rds"))
mA <- mods$mA; mB <- mods$mB
stopifnot(nrow(mB$model) == nrow(pan))
chk <- c(deaths = max(abs(mB$model$deaths - pan$deaths)),
         zPov   = max(abs(mB$model$zPov   - pan$zPov)),
         zRur   = max(abs(mB$model$zRur   - pan$zRur)),
         zInd   = max(abs(mB$model$zInd   - pan$zInd)),
         off    = max(abs(mB$model[["offset(log(expected))"]] - log(pan$expected))),
         lon    = max(abs(mB$model$lon - pan$lon)))
cat("panel-vs-stored-model-frame max abs differences:\n"); print(chk)
stopifnot(all(chk < 1e-10))
cat("=> rebuilt panel is byte-identical to the r2c fit's data; fits re-used as is.\n\n")

## ---- two extra reference fits --------------------------------------------
t0 <- Sys.time()
mO  <- gam(deaths ~ period + offset(log(expected)),
           family = nb(), data = pan, method = "ML")
mBn <- gam(deaths ~ zPov + zRur + zInd + period +
             s(lon, lat, bs = "tp", k = 100) + offset(log(expected)),
           family = nb(), data = pan, method = "ML")
cat(sprintf("extra fits: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

MODELS <- list(
  "O  covariate-free baseline (period FE only)"        = mO,
  "Bn spatial, no comuna RE"                           = mBn,
  "A  non-spatial panel GAMM (+comuna RE)"             = mA,
  "B  primary spatial panel GAMM (+comuna RE)"         = mB)

## ---- the diagnostic -------------------------------------------------------
res <- list(); store <- list()
for (rt in c("deviance", "pearson")) {
  for (nm in names(MODELS)) {
    E <- resid_matrix(MODELS[[nm]], pan, type = rt)
    for (L in c(1, 2)) {
      pt <- perm_test(E, lag = L, B = 1999)
      res[[length(res) + 1]] <- flat(pt, nm, "comuna x period (345 x 6)", rt)
      store[[paste(nm, rt, L)]] <- pt
      cat(sprintf("%-45s %-8s lag%d  rbar=%+.4f null=%+.4f (sd %.4f)  excess=%+.4f  z=%+.2f  p1=%.4f p2=%.4f\n",
                  nm, rt, L, pt$rbar_obs, pt$rbar_null_mean, pt$rbar_null_sd,
                  pt$rbar_excess, pt$rbar_z, pt$rbar_p["p_upper"], pt$rbar_p["p_two"]))
    }
  }
}
RES <- do.call(rbind, res)
write.csv(RES, path_tab("temporal_ac_period_panel.csv"), row.names = FALSE)

## per-comuna lag-1 values for model B (deviance), for the figure and for the
## question "is the dependence concentrated anywhere?"
ptB <- store[["B  primary spatial panel GAMM (+comuna RE)  deviance 1"]]
if (is.null(ptB)) ptB <- store[[grep("^B  primary.*deviance 1$", names(store))[1]]]
comunas <- sort(unique(pan$com))
percom <- data.frame(com = comunas, r1 = ptB$ri)
percom <- merge(percom, unique(pan[, c("com","lat","lon","abslat")]), by = "com")
write.csv(percom, path_tab("temporal_ac_period_percomuna.csv"), row.names = FALSE)

nullB <- data.frame(draw = seq_along(ptB$null_rbar), rbar = ptB$null_rbar)
write.csv(nullB, path_tab("temporal_ac_period_nulldraws_B.csv"), row.names = FALSE)

## ---- rho for the AR1 refit (script 02) ------------------------------------
## bam()'s rho is applied to the working residuals in dataframe order; the
## natural plug-in is the pooled lag-1 autocorrelation I_T of model B.
rhoB <- RES$IT_obs[RES$model == "B  primary spatial panel GAMM (+comuna RE)" &
                     RES$resid_type == "deviance" & RES$lag == 1]
rhoA <- RES$IT_obs[RES$model == "A  non-spatial panel GAMM (+comuna RE)" &
                     RES$resid_type == "deviance" & RES$lag == 1]
write.csv(data.frame(model = c("A","B"), rho_plugin = c(rhoA, rhoB)),
          path_tab("temporal_ac_rho_plugin.csv"), row.names = FALSE)
cat(sprintf("\nplug-in AR1 rho: A=%+.4f  B=%+.4f  (pooled lag-1, deviance residuals)\n", rhoA, rhoB))

saveRDS(list(pan = pan, store = store, models_extra = list(mO = mO, mBn = mBn)),
        path_model("period_panel_temporal.rds"))
cat("\nwrote temporal_ac_period_panel.csv, temporal_ac_period_percomuna.csv,\n",
    "      temporal_ac_period_nulldraws_B.csv, temporal_ac_rho_plugin.csv\n")


## ==========================================================================
## (2) Model-based AR(1) checks (Table S20)
## ==========================================================================
## r3d/02 — MODEL-BASED CHECK: refit the primary panel specification with an
## explicit AR1 correlation structure and report what happens to the covariate
## estimates and, above all, to their standard errors.
##
## The panel is sorted comuna-major / period-minor; AR.start marks the first
## period of each of the 345 comunas.
##
## FOUR FITS, in this order, all reported (including the one that fails):
##
##  (1) bam(family = nb(), rho = rho_hat, AR.start = ...) -- the fit the
##      revision plan asked for. mgcv REFUSES it: it emits
##      "AR1 parameter rho unused with generalized model" and returns the
##      independence fit unchanged. This is checked numerically here (identical
##      coefficients) rather than trusted, and the same refusal is verified for
##      Poisson and quasi-Poisson, so the fallback is NOT a silent family swap
##      -- bam's rho is unavailable for ANY count family in this mgcv build.
##  (2) bam(gaussian, rho = rho_hat) on the log standardized mortality ratio.
##      This is the literal bam+AR1 fit, on a Gaussian working response. Its
##      own rho=0 fit is the comparator, so the contrast is within-family.
##  (3) gamm(family = quasipoisson, correlation = corAR1(form = ~pidx|com_f)).
##      This is a genuine count-family AR1 fit (PQL), it ESTIMATES rho rather
##      than taking a plug-in, and its comparator is the same gamm without the
##      correlation structure. Reported as a SENSITIVITY CHECK ON INFERENCE,
##      not as a replacement for the paper's negative-binomial primary model.
##  (4) the negative-binomial primary panel fit itself, with comuna-block
##      bootstrap standard errors (script 03) -- the assumption-light answer to
##      "what does within-comuna serial dependence do to the CIs?"

suppressPackageStartupMessages(library(nlme))

pan <- build_panel(PERIOD_BLOCKS)
pan <- pan[order(pan$com, pan$pidx), ]
pan$AR.start <- !duplicated(pan$com)
stopifnot(sum(pan$AR.start) == 345, nrow(pan) == 2070)
pan$logSMR <- log((pan$deaths + 0.5) / pan$expected)

ac <- read.csv(path_tab("temporal_ac_period_panel.csv"))
rho_hat <- ac$IT_excess[ac$model == "B  primary spatial panel GAMM (+comuna RE)" &
                          ac$resid_type == "deviance" & ac$lag == 1]
cat(sprintf("plug-in AR1 rho (bias-corrected pooled lag-1, model B): %.4f\n\n", rho_hat))

FRM <- deaths ~ zPov + zRur + zInd + period +
  s(lon, lat, bs = "tp", k = 100) + s(com_f, bs = "re") + offset(log(expected))
FRM_G <- logSMR ~ zPov + zRur + zInd + period +
  s(lon, lat, bs = "tp", k = 100) + s(com_f, bs = "re")

grab <- function(m, lab, fam, rho, scale_note = "") {
  ct <- if (inherits(m, "gamm")) summary(m$gam)$p.table else summary(m)$p.table
  v  <- c("zPov", "zRur", "zInd")
  data.frame(fit = lab, family = fam, rho = rho, term = v,
             beta = ct[v, 1], se = ct[v, 2], p = ct[v, 4],
             scale = scale_note, row.names = NULL)
}

out <- list(); status <- list()

## ---------------- (1) bam + rho with count families: DOES IT WORK? ---------
for (fm in list(list(f = nb(),           lab = "negative binomial"),
                list(f = poisson(),      lab = "Poisson"),
                list(f = quasipoisson(), lab = "quasi-Poisson"))) {
  msgs <- character(0)
  m0 <- try(bam(FRM, family = fm$f, data = pan, method = "fREML", discrete = FALSE), silent = TRUE)
  if (inherits(m0, "try-error")) {
    status[[length(status) + 1]] <- data.frame(step = "bam rho", family = fm$lab,
      rho_applied = FALSE, evidence = "independence fit itself failed")
    next
  }
  mr <- withCallingHandlers(
    try(bam(FRM, family = fm$f, data = pan, method = "fREML", discrete = FALSE,
            rho = rho_hat, AR.start = pan$AR.start), silent = TRUE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (inherits(mr, "try-error")) {
    status[[length(status) + 1]] <- data.frame(step = "bam rho", family = fm$lab,
      rho_applied = FALSE, evidence = paste("error:", as.character(mr)))
    next
  }
  dmax <- max(abs(coef(mr) - coef(m0)))
  semax <- max(abs(summary(mr)$p.table[, 2] - summary(m0)$p.table[, 2]))
  ## mgcv announces the refusal in a warning; the numeric difference that
  ## survives for nb() is theta-reestimation noise (O(1e-8)), not an AR1 fit.
  ignored <- any(grepl("unused", msgs))
  applied  <- !ignored && (dmax > 1e-6 || semax > 1e-6)
  ev <- sprintf("max|coef diff|=%.3e; max|SE diff|=%.3e; warnings: %s",
                dmax, semax, ifelse(length(msgs), paste(unique(msgs), collapse = "; "), "(none)"))
  cat(sprintf("(1) bam(%s, rho=%.4f): rho applied = %s\n    %s\n", fm$lab, rho_hat, applied, ev))
  status[[length(status) + 1]] <- data.frame(step = "bam rho", family = fm$lab,
    rho_applied = applied, evidence = ev)
}

## ---------------- (2) bam + rho, Gaussian working response -----------------
g0 <- bam(FRM_G, data = pan, method = "fREML", discrete = FALSE)
gr_list <- list()
for (rr in c(rho_hat, 0.15, 0.30)) {
  gr <- bam(FRM_G, data = pan, method = "fREML", discrete = FALSE,
            rho = rr, AR.start = pan$AR.start)
  gr_list[[as.character(round(rr, 4))]] <- gr
}
d2 <- max(abs(coef(gr_list[[1]]) - coef(g0)))
cat(sprintf("\n(2) bam(gaussian, log SMR, rho=%.4f): rho applied = %s (max|coef diff|=%.3e)\n",
            rho_hat, d2 > 1e-10, d2))
status[[length(status) + 1]] <- data.frame(step = "bam rho", family = "gaussian (log SMR)",
  rho_applied = d2 > 1e-10, evidence = sprintf("max|coef diff| vs rho=0 = %.3e", d2))
out[[length(out) + 1]] <- grab(g0, "bam independence", "gaussian (log SMR)", 0, "log SMR")
for (nm in names(gr_list))
  out[[length(out) + 1]] <- grab(gr_list[[nm]], "bam AR1", "gaussian (log SMR)",
                                 as.numeric(nm), "log SMR")

## ---------------- (3) gamm + corAR1, quasi-Poisson -------------------------
cat("\n(3) gamm(quasipoisson) with and without corAR1(form = ~pidx | com_f) ...\n")
t0 <- Sys.time()
q0 <- try(gamm(deaths ~ zPov + zRur + zInd + period + s(lon, lat, bs = "tp", k = 100) +
                 offset(log(expected)),
               random = list(com_f = ~1), family = quasipoisson(), data = pan,
               niterPQL = 20), silent = TRUE)
qa <- try(gamm(deaths ~ zPov + zRur + zInd + period + s(lon, lat, bs = "tp", k = 100) +
                 offset(log(expected)),
               random = list(com_f = ~1), correlation = corAR1(form = ~pidx | com_f),
               family = quasipoisson(), data = pan, niterPQL = 20), silent = TRUE)
cat(sprintf("    gamm time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (!inherits(q0, "try-error") && !inherits(qa, "try-error")) {
  rho_est <- as.numeric(coef(qa$lme$modelStruct$corStruct, unconstrained = FALSE))
  cat(sprintf("    corAR1 estimated Phi = %+.4f\n", rho_est))
  out[[length(out) + 1]] <- grab(q0, "gamm independence", "quasi-Poisson (PQL)", 0, "log rate")
  out[[length(out) + 1]] <- grab(qa, "gamm corAR1", "quasi-Poisson (PQL)", rho_est, "log rate")
  status[[length(status) + 1]] <- data.frame(step = "gamm corAR1", family = "quasi-Poisson (PQL)",
    rho_applied = TRUE, evidence = sprintf("estimated Phi = %+.4f; both fits converged", rho_est))
  write.csv(data.frame(phi_hat = rho_est), path_tab("ar1_gamm_phi.csv"), row.names = FALSE)
} else {
  ev <- paste(if (inherits(q0, "try-error")) paste("indep:", q0),
              if (inherits(qa, "try-error")) paste("AR1:", qa))
  cat("    gamm FAILED:\n", ev, "\n")
  status[[length(status) + 1]] <- data.frame(step = "gamm corAR1", family = "quasi-Poisson (PQL)",
    rho_applied = FALSE, evidence = ev)
}

## ---------------- assemble -------------------------------------------------
OUTT <- do.call(rbind, out)
OUTT$SE_ratio_vs_independence <- NA_real_
OUTT$beta_shift_in_SE <- NA_real_
for (fm in unique(OUTT$family)) for (tm in unique(OUTT$term)) {
  ix <- OUTT$family == fm & OUTT$term == tm
  b <- OUTT[ix & OUTT$rho == 0, ]
  if (nrow(b) == 1) {
    OUTT$SE_ratio_vs_independence[ix] <- OUTT$se[ix] / b$se
    OUTT$beta_shift_in_SE[ix] <- (OUTT$beta[ix] - b$beta) / b$se
  }
}
write.csv(OUTT,  path_tab("ar1_model_comparison.csv"), row.names = FALSE)
write.csv(do.call(rbind, status), path_tab("ar1_status.csv"), row.names = FALSE)
cat("\n=== AR1 vs independence, comuna x period panel ===\n")
print(OUTT, digits = 4, row.names = FALSE)
cat("\n=== status of every AR1 attempt ===\n")
print(do.call(rbind, status), row.names = FALSE)
cat("\nwrote ar1_model_comparison.csv, ar1_status.csv\n")


## ==========================================================================
## (3) Comuna-block bootstrap standard errors (Table S21)
## ==========================================================================
## r3d/03 — ASSUMPTION-LIGHT ANSWER TO "does the temporal dependence threaten
## the inference?": comuna-block bootstrap standard errors.
##
## An AR1 refit imposes a parametric form on the dependence. A block bootstrap
## does not: resampling whole comunas (all their periods together, as one
## block) reproduces WHATEVER within-comuna dependence exists -- serial
## correlation, residual heterogeneity, overdispersion -- and the ratio
## (block-bootstrap SE) / (model SE) is the design effect that dependence
## costs the reported confidence intervals.
##
## Two targets:
##  (A) the PAPER'S ESTIMAND: the pooled 2002--2023 cross-section (345 rows,
##      one per comuna). Here a comuna bootstrap is an ordinary nonparametric
##      bootstrap; serial correlation across years is already inside each
##      comuna's single 22-year aggregate, and the bootstrap prices it in.
##  (B) the comuna x period PANEL (2,070 rows), where the likelihood treats the
##      six rows of a comuna as independent given the random intercept. This is
##      the fit that residual serial correlation can actually mislead.
##
## Fitting engine: mgcv::bam(family = nb(), method = "fREML", discrete = TRUE),
## used identically for the reference fit and for every replicate, so the
## reported ratio is internal to one engine. (bam is ~60x faster than the gam
## ML fit of the paper; on the full panel it returns zPov within 0.008 on the
## log scale of the gam fit, and the ratio, not the level, is what is used.)

suppressPackageStartupMessages(library(parallel))

## --- REPRODUCIBILITY OF THIS BOOTSTRAP (required, do not simplify) ---------
## `set.seed()` alone does NOT make a bootstrap run under parallel::mclapply()
## reproducible. mclapply forks workers and, with the default
## mc.set.seed = TRUE, each fork reseeds itself from its process id and the
## clock, so every run draws different resamples. Worse, neither
## RNGkind("L'Ecuyer-CMRG") nor mc.reset.stream() alone fixes it: with
## mc.preschedule = TRUE the B iterations are dealt out across mc.cores in
## chunks, so which iteration lands on which RNG stream depends on the core
## count, and the answer changes with NCORE.
##
## The fix used here is to draw EVERY resample in the parent process, before
## any fork, and hand the workers a pre-computed index set. The workers then
## perform no random draws at all, so the result is exactly reproducible and
## invariant to NCORE. L'Ecuyer-CMRG is selected as well, defensively, so that
## the code stays correct if a future edit ever does draw inside a worker.
## Verified: identical output at mc.cores = 2 and mc.cores = 8.
##
## NOTE the RNGkind is SCOPED to this section and restored at the end of it.
## RNGkind() is a global setting, and section (4)'s permutation test seeds an
## ordinary Mersenne-Twister stream; leaving the generator switched would
## silently change section (4)'s results, which reproduce the published run
## exactly as they stand.
.rng_kind_before_bootstrap <- RNGkind()
RNGkind("L'Ecuyer-CMRG")

B     <- 4999          # was 999; raised to cut Monte Carlo noise in the SE ratios
NCORE <- max(1, min(8, detectCores() - 2))
set.seed(20260815)

pan  <- build_panel(PERIOD_BLOCKS)
pool <- build_panel(list(c(2002, 2023)), labels = "2002-2023")
cat(sprintf("panel %d rows / pooled %d rows / %d comunas\n",
            nrow(pan), nrow(pool), dplyr::n_distinct(pool$com)))

FRM_POOL  <- deaths ~ zPov + zRur + zInd + s(lon, lat, bs = "tp", k = 100) + offset(log(expected))
FRM_PANEL <- deaths ~ zPov + zRur + zInd + period + s(lon, lat, bs = "tp", k = 100) +
  s(com_f, bs = "re") + offset(log(expected))
TERMS <- c("zPov", "zRur", "zInd")

fitit <- function(d, frm) {
  m <- try(bam(frm, family = nb(), data = d, method = "fREML", discrete = TRUE), silent = TRUE)
  if (inherits(m, "try-error")) return(setNames(rep(NA_real_, 2 * length(TERMS)),
                                                c(TERMS, paste0("se.", TERMS))))
  ct <- summary(m)$p.table
  c(setNames(ct[TERMS, 1], TERMS), setNames(ct[TERMS, 2], paste0("se.", TERMS)))
}

boot_comuna <- function(d, frm, B, panel) {
  coms <- unique(d$com)
  splits <- split(seq_len(nrow(d)), d$com)
  ## All randomness happens HERE, in the parent, once. See the note above.
  DRAWS <- lapply(seq_len(B), function(b) sample(coms, length(coms), replace = TRUE))
  res <- mclapply(seq_len(B), function(b) {
    dr <- DRAWS[[b]]
    ix <- unlist(lapply(seq_along(dr), function(j) splits[[as.character(dr[j])]]))
    dd <- d[ix, ]
    ## duplicated comunas must become distinct random-effect levels
    if (panel) {
      rep_id <- rep(seq_along(dr), times = sapply(dr, function(k) length(splits[[as.character(k)]])))
      dd$com_f <- factor(rep_id)
    }
    fitit(dd, frm)
  }, mc.cores = NCORE)
  do.call(rbind, res)
}

summ <- function(ref, BM, label, n_units) {
  ok <- complete.cases(BM)
  data.frame(
    target = label, term = TERMS, n_units = n_units,
    beta = ref[TERMS], se_model = ref[paste0("se.", TERMS)],
    se_boot = apply(BM[ok, TERMS, drop = FALSE], 2, sd),
    boot_lo = apply(BM[ok, TERMS, drop = FALSE], 2, quantile, .025),
    boot_hi = apply(BM[ok, TERMS, drop = FALSE], 2, quantile, .975),
    B_ok = sum(ok), row.names = NULL)
}

cat("\n(A) pooled 2002-2023 cross-section ...\n")
t0 <- Sys.time()
refP <- fitit(pool, FRM_POOL)
BP   <- boot_comuna(pool, FRM_POOL, B, panel = FALSE)
cat(sprintf("    %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

cat("(B) comuna x period panel ...\n")
t0 <- Sys.time()
refN <- fitit(pan, FRM_PANEL)
BN   <- boot_comuna(pan, FRM_PANEL, B, panel = TRUE)
cat(sprintf("    %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

RES <- rbind(summ(refP, BP, "pooled cross-section (345 x 1)", 345),
             summ(refN, BN, "comuna x period panel (345 x 6)", 345))
RES$SE_ratio_boot_over_model <- RES$se_boot / RES$se_model
RES$RR       <- exp(RES$beta)
RES$RR_lo_model <- exp(RES$beta - 1.96 * RES$se_model)
RES$RR_hi_model <- exp(RES$beta + 1.96 * RES$se_model)
RES$RR_lo_boot  <- exp(RES$boot_lo)
RES$RR_hi_boot  <- exp(RES$boot_hi)
write.csv(RES, path_tab("block_bootstrap.csv"), row.names = FALSE)
cat("\n=== comuna-block bootstrap vs model-based SEs ===\n")
print(RES[, c("target","term","RR","se_model","se_boot","SE_ratio_boot_over_model",
              "RR_lo_model","RR_hi_model","RR_lo_boot","RR_hi_boot","B_ok")],
      digits = 4, row.names = FALSE)
saveRDS(list(BP = BP, BN = BN, refP = refP, refN = refN),
        path_model("block_bootstrap_draws.rds"))
cat("\nwrote block_bootstrap.csv, block_bootstrap_draws.rds\n")

## restore the generator for the sections that follow (see the note above)
RNGkind(.rng_kind_before_bootstrap[1], .rng_kind_before_bootstrap[2],
        .rng_kind_before_bootstrap[3])


## ==========================================================================
## (4) Annual panel: the same diagnostic at yearly resolution
## ==========================================================================
## r3d/04 — ANNUAL-RESOLUTION VERSION of the temporal diagnostic.
##
## The six-period panel gives only five lags per comuna. This script repeats
## the diagnostic on the comuna x YEAR panel (345 x 22 = 7,590 cells) built
## with exactly the same code path (00_common.R::mkpanel with one-year blocks),
## so the offset is again a per-year indirect-standardization expected count.
##
## ENGINE NOTE, stated because it differs from script 01: the annual panel is
## fitted with mgcv::bam(family = nb(), method = "fREML", discrete = TRUE)
## rather than gam(method = "ML"), for tractability. To show the diagnostic is
## a property of the data and not of the engine, the SAME bam engine is also
## run on the 6-period panel here, and its lag-1 statistic is compared with the
## gam-based value from script 01.
##
## SPARSITY, stated honestly: annual comuna suicide counts are small. The
## fraction of zero comuna-years is computed and reported; with many zeros the
## residual series within a sparse comuna is close to a binary zero/non-zero
## indicator, ties are frequent, and the lag-1 statistic loses resolution. The
## diagnostic is therefore also run on the subset of comunas whose expected
## annual count is >= 1 and on the 100 largest comunas by expected count.


YEARS <- 2002:2023
ann <- build_panel(YEAR_BLOCKS, labels = as.character(YEARS))
cat(sprintf("annual panel rows=%d comunas=%d years=%d suicides=%d\n",
            nrow(ann), dplyr::n_distinct(ann$com), nlevels(ann$period), sum(ann$deaths)))

zero_frac <- mean(ann$deaths == 0)
spars <- data.frame(
  rows = nrow(ann), comunas = dplyr::n_distinct(ann$com), years = nlevels(ann$period),
  total_suicides = sum(ann$deaths),
  frac_zero_comuna_years = zero_frac,
  median_count = median(ann$deaths), mean_count = mean(ann$deaths),
  frac_counts_le2 = mean(ann$deaths <= 2),
  median_expected = median(ann$expected),
  comunas_all_years_zero = sum(tapply(ann$deaths, ann$com, sum) == 0),
  comunas_mean_expected_ge1 = sum(tapply(ann$expected, ann$com, mean) >= 1))
write.csv(spars, path_tab("annual_sparsity.csv"), row.names = FALSE)
cat("\n=== annual sparsity ===\n"); print(t(spars))

FRM_A <- deaths ~ zLat + zPov + zRur + zInd + period + s(com_f, bs = "re") + offset(log(expected))
FRM_B <- deaths ~ zPov + zRur + zInd + period + s(lon, lat, bs = "tp", k = 100) +
  s(com_f, bs = "re") + offset(log(expected))

t0 <- Sys.time()
aA <- bam(FRM_A, family = nb(), data = ann, method = "fREML", discrete = TRUE)
aB <- bam(FRM_B, family = nb(), data = ann, method = "fREML", discrete = TRUE)
cat(sprintf("\nannual bam fits: %.2f min; theta A=%.2f B=%.2f\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")),
            aA$family$getTheta(TRUE), aB$family$getTheta(TRUE)))
ctB <- summary(aB)$p.table
cat("annual model B, RR per +1 SD: ")
cat(sprintf("zPov=%.3f zRur=%.3f zInd=%.3f\n",
            exp(ctB["zPov",1]), exp(ctB["zRur",1]), exp(ctB["zInd",1])))

MODELS <- list("A  non-spatial annual panel (+comuna RE)" = aA,
               "B  primary spatial annual panel (+comuna RE)" = aB)

res <- list(); store <- list()
for (rt in c("deviance", "pearson")) for (nm in names(MODELS)) {
  E <- resid_matrix(MODELS[[nm]], ann, type = rt)
  for (L in c(1, 2, 3)) {
    pt <- perm_test(E, lag = L, B = 1999)
    res[[length(res) + 1]] <- flat(pt, nm, "comuna x year (345 x 22), all comunas", rt)
    store[[paste(nm, rt, L)]] <- pt
    cat(sprintf("%-46s %-8s lag%d  rbar=%+.4f null=%+.4f  excess=%+.4f  z=%+.2f  p1=%.4f\n",
                nm, rt, L, pt$rbar_obs, pt$rbar_null_mean, pt$rbar_excess,
                pt$rbar_z, pt$rbar_p["p_upper"]))
  }
}

## ---- sparsity subsets (deviance residuals, model B) ----------------------
expmean <- tapply(ann$expected, ann$com, mean)
comuna_order <- names(sort(expmean, decreasing = TRUE))
subsets <- list(
  "expected annual count >= 1"     = names(expmean)[expmean >= 1],
  "100 largest by expected count"  = comuna_order[1:100])
EB <- resid_matrix(aB, ann, type = "deviance")
rn <- rownames(EB)
for (sn in names(subsets)) {
  keep <- rn %in% subsets[[sn]]
  pt <- perm_test(EB[keep, , drop = FALSE], lag = 1, B = 1999)
  res[[length(res) + 1]] <- flat(pt, "B  primary spatial annual panel (+comuna RE)",
                                 sprintf("comuna x year, subset: %s (n=%d)", sn, sum(keep)),
                                 "deviance")
  cat(sprintf("SUBSET %-32s n=%3d  lag1 rbar=%+.4f null=%+.4f excess=%+.4f p1=%.4f\n",
              sn, sum(keep), pt$rbar_obs, pt$rbar_null_mean, pt$rbar_excess,
              pt$rbar_p["p_upper"]))
}

## ---- engine cross-check: same bam engine on the 6-period panel -----------
pan <- build_panel(PERIOD_BLOCKS)
pB <- bam(FRM_B, family = nb(), data = pan, method = "fREML", discrete = TRUE)
E6 <- resid_matrix(pB, pan, type = "deviance")
pt6 <- perm_test(E6, lag = 1, B = 1999)
res[[length(res) + 1]] <- flat(pt6, "B  primary spatial panel GAMM (+comuna RE), bam engine",
                               "comuna x period (345 x 6)", "deviance")
cat(sprintf("\nENGINE CHECK 6-period panel, bam: lag1 rbar=%+.4f null=%+.4f excess=%+.4f p1=%.4f\n",
            pt6$rbar_obs, pt6$rbar_null_mean, pt6$rbar_excess, pt6$rbar_p["p_upper"]))

RES <- do.call(rbind, res)
write.csv(RES, path_tab("temporal_ac_annual_panel.csv"), row.names = FALSE)

## per-comuna lag-1 (annual, model B, deviance) for the figure
ptB <- store[["B  primary spatial annual panel (+comuna RE) deviance 1"]]
percom <- data.frame(com = as.numeric(rownames(EB)), r1 = ptB$ri,
                     mean_expected = as.numeric(expmean[rownames(EB)]),
                     total_deaths = as.numeric(tapply(ann$deaths, ann$com, sum)[rownames(EB)]))
percom <- merge(percom, unique(ann[, c("com","lat","lon","abslat")]), by = "com")
write.csv(percom, path_tab("temporal_ac_annual_percomuna.csv"), row.names = FALSE)
write.csv(data.frame(draw = seq_along(ptB$null_rbar), rbar = ptB$null_rbar),
          path_tab("temporal_ac_annual_nulldraws_B.csv"), row.names = FALSE)

## ---- gamm corAR1 on the annual panel (may be slow / may fail) ------------
suppressPackageStartupMessages(library(nlme))
cat("\ngamm(quasipoisson, corAR1) on the annual panel ...\n")
t0 <- Sys.time()
qa <- try(gamm(deaths ~ zPov + zRur + zInd + period + s(lon, lat, bs = "tp", k = 100) +
                 offset(log(expected)),
               random = list(com_f = ~1), correlation = corAR1(form = ~pidx | com_f),
               family = quasipoisson(), data = ann, niterPQL = 20), silent = TRUE)
q0 <- try(gamm(deaths ~ zPov + zRur + zInd + period + s(lon, lat, bs = "tp", k = 100) +
                 offset(log(expected)),
               random = list(com_f = ~1), family = quasipoisson(), data = ann,
               niterPQL = 20), silent = TRUE)
el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
if (!inherits(qa, "try-error") && !inherits(q0, "try-error")) {
  phi <- as.numeric(coef(qa$lme$modelStruct$corStruct, unconstrained = FALSE))
  g <- function(m, lab, rho) { ct <- summary(m$gam)$p.table; v <- c("zPov","zRur","zInd")
    data.frame(fit = lab, rho = rho, term = v, beta = ct[v,1], se = ct[v,2], p = ct[v,4], row.names = NULL) }
  A <- rbind(g(q0, "gamm independence", 0), g(qa, "gamm corAR1", phi))
  A$SE_ratio_vs_independence <- NA_real_
  for (tm in unique(A$term)) { ix <- A$term == tm
    A$SE_ratio_vs_independence[ix] <- A$se[ix] / A$se[ix & A$rho == 0] }
  write.csv(A, path_tab("ar1_gamm_annual.csv"), row.names = FALSE)
  cat(sprintf("    annual corAR1 Phi = %+.4f  (%.1f min)\n", phi, el))
  print(A, digits = 4, row.names = FALSE)
} else {
  msg <- paste(if (inherits(q0,"try-error")) paste("indep:", q0),
               if (inherits(qa,"try-error")) paste("AR1:", qa))
  cat(sprintf("    gamm on the annual panel FAILED after %.1f min:\n%s\n", el, msg))
  write.csv(data.frame(status = "failed", elapsed_min = el, message = msg),
            path_tab("ar1_gamm_annual.csv"), row.names = FALSE)
}

cat("\nwrote annual_sparsity.csv, temporal_ac_annual_panel.csv,\n",
    "      temporal_ac_annual_percomuna.csv, temporal_ac_annual_nulldraws_B.csv,\n",
    "      ar1_gamm_annual.csv\n")


## ==========================================================================
## (5) Figure S14
## ==========================================================================
## r3d/05 — figure: the temporal analogue of the Moran diagnostic.
## (a) permutation reference distribution vs observed, comuna x period panel
## (b) permutation reference distribution vs observed, comuna x year panel
## (c) excess residual autocorrelation by lag (annual panel), with the
##     permutation 95% reference band
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})
OUT <- DIR_TAB

P <- read.csv(path_tab("temporal_ac_period_panel.csv"))
A <- read.csv(path_tab("temporal_ac_annual_panel.csv"))
nP <- read.csv(path_tab("temporal_ac_period_nulldraws_B.csv"))
nA <- read.csv(path_tab("temporal_ac_annual_nulldraws_B.csv"))

rowP <- P %>% filter(model == "B  primary spatial panel GAMM (+comuna RE)",
                     resid_type == "deviance", lag == 1)
rowA <- A %>% filter(model == "B  primary spatial annual panel (+comuna RE)",
                     resid_type == "deviance", lag == 1,
                     panel == "comuna x year (345 x 22), all comunas")

mk <- function(nd, row, ttl, sub) {
  ggplot(nd, aes(rbar)) +
    geom_histogram(bins = 45, fill = "grey85", colour = "white", linewidth = 0.15) +
    geom_vline(xintercept = row$rbar_null_mean, colour = "grey45",
               linetype = "22", linewidth = 0.4) +
    geom_vline(xintercept = row$rbar_obs, colour = SUICIDE, linewidth = 0.9) +
    annotate("text", x = row$rbar_obs, y = Inf, hjust = 1.06, vjust = 1.8,
             label = sprintf("observed %+.3f", row$rbar_obs),
             colour = SUICIDE, size = 3.1, fontface = "bold") +
    annotate("text", x = row$rbar_null_mean, y = Inf, hjust = 1.06, vjust = 3.6,
             label = sprintf("permutation mean %+.3f", row$rbar_null_mean),
             colour = "grey35", size = 3.0) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(title = ttl, subtitle = sub,
         x = expression(paste("mean within-comuna lag-1 residual autocorrelation  ", bar(r)[1])),
         y = "permutation draws") +
    theme(plot.subtitle = element_text(lineheight = 1.15))
}

pa <- mk(nP, rowP, "(a)  Comuna x period panel (345 x 6)",
         sprintf("excess over the permutation null %+.3f (95%% reference interval %+.3f to %+.3f); one-sided p = %s; z = %+.2f",
                 rowP$rbar_excess, rowP$rbar_null_lo, rowP$rbar_null_hi,
                 ifelse(rowP$p_upper <= 1/(rowP$B+1), sprintf("<%.4f", 2/(rowP$B+1)),
                        sprintf("%.4f", rowP$p_upper)), rowP$rbar_z))
pb <- mk(nA, rowA, "(b)  Comuna x year panel (345 x 22)",
         sprintf("excess over the permutation null %+.3f (95%% reference interval %+.3f to %+.3f); one-sided p = %s; z = %+.2f",
                 rowA$rbar_excess, rowA$rbar_null_lo, rowA$rbar_null_hi,
                 ifelse(rowA$p_upper <= 1/(rowA$B+1), sprintf("<%.4f", 2/(rowA$B+1)),
                        sprintf("%.4f", rowA$p_upper)), rowA$rbar_z))

acf <- A %>% filter(model == "B  primary spatial annual panel (+comuna RE)",
                    resid_type == "deviance",
                    panel == "comuna x year (345 x 22), all comunas") %>%
  mutate(lo = rbar_null_lo - rbar_null_mean, hi = rbar_null_hi - rbar_null_mean)
pc <- ggplot(acf, aes(lag, rbar_excess)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(x = lag, ymin = lo, ymax = hi), fill = "grey88", alpha = 0.9,
              inherit.aes = FALSE) +
  geom_segment(aes(x = lag, xend = lag, y = 0, yend = rbar_excess),
               colour = SUICIDE, linewidth = 1.1) +
  geom_point(colour = SUICIDE, size = 2.6) +
  geom_text(aes(label = sprintf("%+.3f", rbar_excess)), vjust = -1.0,
            colour = SUICIDE, size = 3.1, fontface = "bold") +
  scale_x_continuous(breaks = acf$lag) +
  scale_y_continuous(limits = c(min(acf$lo) * 1.4, max(acf$rbar_excess) * 1.45)) +
  labs(title = "(c)  Excess residual autocorrelation by lag, annual panel",
       subtitle = "point = observed minus permutation mean; grey band = central 95% of the permutation reference distribution",
       x = "lag (years)", y = expression(paste("excess  ", bar(r)[k])))

png(path_fig("fig_temporal_dependence.png"), width = 10, height = 8.4,
    units = "in", res = 300)
gridExtra::grid.arrange(pa, pb, pc, ncol = 1, heights = c(1, 1, 1))
dev.off()
cat("wrote fig_temporal_dependence.png\n")


## ==========================================================================
## (6) LaTeX tables S19-S21 and the key-numbers digest
## ==========================================================================
## r3d/06 — build the supplement tables (S24, S25, S26) directly from the CSVs
## produced by scripts 01-04, so no number is typed by hand.
OUT <- DIR_TAB

P  <- read.csv(path_tab("temporal_ac_period_panel.csv"))
A  <- read.csv(path_tab("temporal_ac_annual_panel.csv"))
M  <- read.csv(path_tab("ar1_model_comparison.csv"))
S  <- read.csv(path_tab("ar1_status.csv"))
GA <- read.csv(path_tab("ar1_gamm_annual.csv"))
BB <- read.csv(path_tab("block_bootstrap.csv"))
SP <- read.csv(path_tab("annual_sparsity.csv"))

f3 <- function(x) sprintf("$%+.3f$", x)
f2 <- function(x) sprintf("$%.2f$", x)
pf <- function(p, B) ifelse(p <= 1 / (B + 1), sprintf("$<%.4f$", 2 / (B + 1)), sprintf("$%.4f$", p))
esc <- function(s) { s <- gsub("&", "\\\\&", s); s <- gsub(">=", "$\\\\ge$", s)
  s <- gsub("\\(n=([0-9]+)\\)", "($n=\\1$)", s); s }

LAB <- c(
  "O  covariate-free baseline (period FE only)"          = "Covariate-free baseline",
  "Bn spatial, no comuna RE"                             = "Spatial surface, no comuna RE",
  "A  non-spatial panel GAMM (+comuna RE)"               = "Non-spatial panel (A)",
  "B  primary spatial panel GAMM (+comuna RE)"           = "Primary spatial panel (B)",
  "A  non-spatial annual panel (+comuna RE)"             = "Non-spatial annual (A)",
  "B  primary spatial annual panel (+comuna RE)"         = "Primary spatial annual (B)")
short <- function(m) { s <- unname(LAB[m]); ifelse(is.na(s), m, s) }
SUBLAB <- c("expected annual count >= 1 (n=259)"       = "Expected count $\\ge1$ ($n=259$)",
            "100 largest by expected count (n=100)"    = "$100$ largest comunas ($n=100$)")

## ---------------- Table S24 -----------------------------------------------
d1 <- subset(P, resid_type == "deviance")
d1$blk <- "\\emph{Comuna $\\times$ period panel} ($345\\times6$; five lags per comuna)"
d2 <- subset(A, resid_type == "deviance" &
               panel == "comuna x year (345 x 22), all comunas")
d2$blk <- "\\emph{Comuna $\\times$ year panel} ($345\\times22$; $21$ lags per comuna)"
d3 <- subset(A, resid_type == "deviance" & grepl("subset", panel))
d3$blk <- "\\emph{Comuna $\\times$ year panel, sparsity subsets} (lag $1$)"

rowfmt <- function(lab, r) sprintf("%s & $%d$ & %s & %s & %s & $[%s,\\,%s]$ & %s & %s \\\\",
  lab, r$lag, f3(r$rbar_obs), f3(r$rbar_null_mean), f3(r$rbar_excess),
  sprintf("%+.3f", r$rbar_null_lo), sprintf("%+.3f", r$rbar_null_hi),
  sprintf("$%+.2f$", r$rbar_z), pf(r$p_upper, r$B))

body <- character(0)
for (blk in list(d1, d2, d3)) {
  body <- c(body, sprintf("\\multicolumn{8}{@{}l}{%s}\\\\[1pt]", blk$blk[1]))
  for (i in seq_len(nrow(blk))) {
    lab <- if (grepl("subset", blk$panel[i])) {
      k <- sub(".*subset: ", "", blk$panel[i])
      if (k %in% names(SUBLAB)) unname(SUBLAB[k]) else esc(k)
    } else short(blk$model[i])
    body <- c(body, sprintf("\\quad %s", rowfmt(lab, blk[i, ])))
  }
  body <- c(body, "\\addlinespace")
}

S24 <- c(
"\\begin{table}[htbp]", "\\centering\\footnotesize",
sprintf("\\caption{\\textbf{Table S24.} Residual \\emph{temporal} dependence: the direct temporal analogue of the residual Moran's $I$ diagnostic. For each comuna the lag-$k$ autocorrelation $r_{k}$ of the model's deviance residuals is computed across consecutive panel cells, and $\\bar r_{k}$ is its mean over the $345$ comunas. The reference distribution is generated by permuting the \\emph{order of the periods (or years) independently within each comuna}, $%s$ times: this holds every comuna's residual set, and hence all comuna-level heterogeneity, overdispersion and spatial structure, exactly fixed, and destroys only the temporal ordering. Because within-comuna centring makes $\\bar r_{k}$ negative by construction in short series, the permutation mean---not zero---is the null value, and the \\emph{excess} $\\bar r_{k}-\\mathrm{E}_{\\mathrm{perm}}[\\bar r_{k}]$ is the interpretable quantity. $z$ is the excess in permutation standard deviations; $p$ is one-sided (upper). Fitted with \\texttt{mgcv}; the period panel re-uses the fits of Table~S13, the annual panel is fitted with \\texttt{bam} (negative binomial, fREML).}", formatC(d1$B[1], big.mark = "{,}", format = "d")),
"{\\setlength{\\tabcolsep}{4pt}",
"\\begin{tabular}{@{}lccccccc@{}}", "\\toprule",
"Model & lag & $\\bar r_{k}$ & perm.\\ mean & excess & perm.\\ $95\\%$ int. & $z$ & $p$ \\\\",
"\\midrule", body[-length(body)], "\\bottomrule", "\\end{tabular}}", "\\end{table}")

## ---------------- Table S25 -----------------------------------------------
mg <- subset(M, family == "gaussian (log SMR)")
mq <- subset(M, family == "quasi-Poisson (PQL)")
ga <- GA[, c("fit","rho","term","beta","se","SE_ratio_vs_independence")]

r25 <- function(r, fam) sprintf("%s & %s & %s & $%.4f$ & $%.4f$ & $%.3f$ \\\\",
  fam, ifelse(r$rho == 0, "independence", sprintf("$%.4f$", r$rho)),
  c(zPov = "Poverty", zRur = "Rurality", zInd = "Indigeneity")[r$term],
  r$beta, r$se, r$SE_ratio_vs_independence)

b25 <- character(0)
b25 <- c(b25, "\\multicolumn{6}{@{}l}{\\emph{(a) Gaussian working response} $\\log(\\mathrm{SMR})$\\emph{, comuna}$\\times$\\emph{period panel:} \\texttt{bam(rho=, AR.start=)}}\\\\[1pt]")
for (i in seq_len(nrow(mg))) b25 <- c(b25, paste0("\\quad ", r25(mg[i, ], "Gaussian")))
b25 <- c(b25, "\\addlinespace",
  "\\multicolumn{6}{@{}l}{\\emph{(b) Count family, comuna}$\\times$\\emph{period panel:} \\texttt{gamm(quasipoisson, corAR1(form=$\\sim$period$\\mid$comuna))}, $\\Phi$ \\emph{estimated}}\\\\[1pt]")
for (i in seq_len(nrow(mq))) b25 <- c(b25, paste0("\\quad ", r25(mq[i, ], "quasi-Poisson")))
b25 <- c(b25, "\\addlinespace",
  "\\multicolumn{6}{@{}l}{\\emph{(c) Count family, comuna}$\\times$\\emph{year panel:} same specification, $\\Phi$ \\emph{estimated}}\\\\[1pt]")
for (i in seq_len(nrow(ga))) b25 <- c(b25, paste0("\\quad ", r25(ga[i, ], "quasi-Poisson")))

S25 <- c(
"\\begin{table}[htbp]", "\\centering\\footnotesize",
"\\caption{\\textbf{Table S25.} Model-based AR($1$) check on the spatio-temporal panel: covariate estimates and standard errors with and without an explicit first-order autoregressive correlation structure within comuna. \\textbf{Family note.} \\texttt{mgcv::bam}'s \\texttt{rho} argument is not available for count families in the version used here---for the negative-binomial, Poisson and quasi-Poisson fits it returns the warning \\texttt{``AR1 parameter rho unused with generalized model''} and leaves the fit numerically unchanged (verified: maximum absolute coefficient change $<10^{-7}$). Panel (a) therefore applies \\texttt{bam(rho=, AR.start=)} to a Gaussian working response, and panels (b)--(c) obtain a genuine count-family AR($1$) fit through \\texttt{gamm} with \\texttt{corAR1}, which \\emph{estimates} the autoregressive parameter rather than taking a plug-in. Each block's own independence fit is its comparator, so every contrast is within-family. These are sensitivity checks on inference; the primary model of the paper remains the negative-binomial specification.}",
"\\begin{tabular}{@{}llcccc@{}}", "\\toprule",
"Family & AR($1$) $\\rho$ or $\\Phi$ & Covariate & $\\hat\\beta$ & SE & SE ratio \\\\",
"\\midrule", b25, "\\bottomrule", "\\end{tabular}", "\\end{table}")

## ---------------- Table S26 -----------------------------------------------
b26 <- character(0)
for (tg in unique(BB$target)) {
  sub <- BB[BB$target == tg, ]
  b26 <- c(b26, sprintf("\\multicolumn{7}{@{}l}{\\emph{%s}}\\\\[1pt]",
    ifelse(grepl("pooled", tg),
           "Pooled 2002--2023 cross-section ($345$ comunas, one row each)",
           "Comuna $\\times$ period panel ($345\\times6$ cells)")))
  for (i in seq_len(nrow(sub))) b26 <- c(b26, sprintf(
    "\\quad %s & $%.3f$ & $%.4f$ & $%.4f$ & $%.2f$ & $%.2f$--$%.2f$ & $%.2f$--$%.2f$ \\\\",
    c(zPov = "Poverty", zRur = "Rurality", zInd = "Indigeneity")[sub$term[i]],
    sub$RR[i], sub$se_model[i], sub$se_boot[i], sub$SE_ratio_boot_over_model[i],
    sub$RR_lo_model[i], sub$RR_hi_model[i], sub$RR_lo_boot[i], sub$RR_hi_boot[i]))
  b26 <- c(b26, "\\addlinespace")
}
S26 <- c(
"\\begin{table}[htbp]", "\\centering\\footnotesize",
sprintf("\\caption{\\textbf{Table S26.} Comuna-block bootstrap standard errors ($%d$ resamples of the $345$ comunas with replacement; each comuna enters as one block, with all of its periods). The block bootstrap makes no assumption about the form of within-comuna dependence, so the ratio (bootstrap SE)$/$(model SE) is the design effect that residual clustering of \\emph{any} kind---serial correlation, unmodelled heterogeneity, extra-negative-binomial overdispersion---costs the reported intervals. The pooled cross-section has a single time point per comuna and therefore no scope for serial correlation: it is included as the reference against which the panel's ratio should be read. Fitting engine for both the reference fit and every replicate: \\texttt{bam(family = nb(), method = ``fREML'', discrete = TRUE)}.}", BB$B_ok[1]),
"\\begin{tabular}{@{}lcccccc@{}}", "\\toprule",
"Covariate & RR & model SE & bootstrap SE & SE ratio & model $95\\%$ CI & bootstrap $95\\%$ CI \\\\",
"\\midrule", b26[-length(b26)], "\\bottomrule", "\\end{tabular}", "\\end{table}")

writeLines(c(S24, "", S25, "", S26), path_tab("tables_S24_S26.tex"))
cat("wrote tables_S24_S26.tex\n")

## ---------------- key numbers for the prose --------------------------------
kn <- function(...) cat(sprintf(...), "\n")
sink(path_log("KEY_NUMBERS.txt"))
kn("=== 6-period panel (345 x 6), deviance residuals, lag 1 ===")
for (i in which(P$resid_type == "deviance" & P$lag == 1))
  kn("%-58s rbar=%+.4f null=%+.4f excess=%+.4f z=%+.2f p1=%.4f  IT=%+.4f ITexcess=%+.4f ITp=%.4f  frac_pos=%.3f",
     P$model[i], P$rbar_obs[i], P$rbar_null_mean[i], P$rbar_excess[i], P$rbar_z[i],
     P$p_upper[i], P$IT_obs[i], P$IT_excess[i], P$IT_p_upper[i], P$frac_comunas_positive[i])
kn("\n=== 6-period panel, lag 2 ===")
for (i in which(P$resid_type == "deviance" & P$lag == 2))
  kn("%-58s rbar=%+.4f null=%+.4f excess=%+.4f z=%+.2f p1=%.4f",
     P$model[i], P$rbar_obs[i], P$rbar_null_mean[i], P$rbar_excess[i], P$rbar_z[i], P$p_upper[i])
kn("\n=== annual panel (345 x 22) ===")
for (i in which(A$resid_type == "deviance"))
  kn("%-46s | %-46s lag%d rbar=%+.4f null=%+.4f excess=%+.4f z=%+.2f p1=%.4f",
     A$model[i], A$panel[i], A$lag[i], A$rbar_obs[i], A$rbar_null_mean[i],
     A$rbar_excess[i], A$rbar_z[i], A$p_upper[i])
kn("\n=== annual sparsity ==="); print(t(SP))
kn("\n=== AR1 status ==="); print(S)
kn("\n=== AR1 comparison ==="); print(M, digits = 4)
kn("\n=== annual gamm corAR1 ==="); print(GA, digits = 4)
kn("\n=== block bootstrap ==="); print(BB, digits = 4)
sink()
cat("wrote KEY_NUMBERS.txt\n")

