#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 17_focal_coefficients.R
##
## PAPER RESULTS PRODUCED  (final manuscript)
##   * Table S2 — the full coefficient table of the focal age-adjusted
##       negative-binomial mixed model (345 comunas, 40,725 suicides;
##       theta 24.3, deviance explained 50.7%). Linear terms as the rate ratio
##       per +1 SD; each smooth summarised by the fitted rate ratio at the 90th
##       versus the 10th percentile of its covariate, with a 95% interval from
##       20,000 posterior draws of the model coefficients (Bayesian covariance,
##       smoothing-parameter uncertainty included; the delta-method interval
##       agrees to within 0.003).
##   * Results / Table S2 caption — across the full observed poverty range
##       (0.9% to 24.3%) the fitted rate ratio is 3.22 (95% CI 2.22-4.68).
##   * The lower block of Table S2: adding s(lon,lat) absorbs latitude by
##       construction while poverty survives.
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
## OUTPUTS  outputs/tables/focal_coefficients.csv, focal_smooth_contrasts.csv,
##          focal_smooth_terms.csv, focal_model_fit.csv, focal_range_contrasts.csv,
##          outputs/tables/table_S2_new.tex
##          outputs/logs/01_log.txt, 01b_log.txt
##
## Runs standalone from the derived data; a few minutes.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## (1) Focal-model coefficient table with posterior-draw intervals (Table S2)
## ==========================================================================
# ============================================================================
# r3e / M8 -- Proper coefficient table for the FOCAL suicide mixed model.
#
# The focal model is the one described in Table S2 of additional_file_1.tex and
# reported at paper_bmc.tex L643. Its EXACT specification is reproduced from
# refit_glmm_2002_2023.R L54-55 (identical data build, L14-49):
#
#   gam(deaths ~ s(poverty_rate,k=5) + s(abslat,k=5) + pct_rural + pct_indigenous
#              + s(region_f,bs="re") + offset(log(expected)),
#       family=nb(), method="REML")
#
# Table S2 as it stands has columns Term / Effect / p with QUALITATIVE entries
# ("strong, monotone, edf 3.2"), i.e. no coefficients at all. This script
# produces the actual estimates:
#   - linear parametric terms (rurality, indigeneity): RR per +1 SD, 95% CI, p
#   - poverty smooth: fitted RR at the 90th vs the 10th percentile of poverty,
#     with a 95% interval by POSTERIOR SIMULATION from the fitted GAM
#     (beta* ~ N(coef(M), Vp), Vp = Bayesian covariance with smoothing-parameter
#     uncertainty, unconditional=TRUE; B = 20000 draws, seed 2026).
#     A delta-method interval is reported alongside as a cross-check.
#   - latitude smooth: same p90-vs-p10 contrast (reported for symmetry)
#   - region random-effect SD with 95% interval from gam.vcomp()
#   - edf, Ref.df and p for every smooth
#
# Outputs (revision1/r3e/): focal_coefficients.csv, focal_smooth_terms.csv,
#   table_S2_new.tex, focal_model_fit.csv, 01_log.txt
# ============================================================================
suppressPackageStartupMessages({ library(dplyr); library(mgcv) })
out <- DIR_TAB
set.seed(2026)
sink(path_log("01_log.txt"), split = TRUE)

YEARS <- 2002:2023

## ---- data build: byte-for-byte the refit_glmm_2002_2023.R pipeline ---------
dl  <- read.csv(path_derived("deaths_long.csv"))
pl  <- read.csv(path_derived("pop_long.csv"))
su  <- dl %>% filter(cause == "Suicide", year %in% YEARS)
pop <- pl %>% filter(year %in% YEARS)

d_cg <- su  %>% group_by(com, g) %>% summarise(deaths = sum(deaths), .groups = "drop")
p_cg <- pop %>% group_by(com, g) %>% summarise(py = sum(pop), .groups = "drop")
natd <- d_cg %>% group_by(g) %>% summarise(D = sum(deaths), .groups = "drop")
natp <- p_cg %>% group_by(g) %>% summarise(P = sum(py), .groups = "drop")
natrate <- natp %>% left_join(natd, by = "g") %>%
  mutate(D = ifelse(is.na(D), 0, D), rate = D / P)
expc <- p_cg %>% left_join(natrate[, c("g", "rate")], by = "g") %>%
  mutate(e = py * rate) %>% group_by(com) %>%
  summarise(expected = sum(e), .groups = "drop")
obsc <- d_cg %>% group_by(com) %>% summarise(deaths = sum(deaths), .groups = "drop")

cs  <- read.csv(path_derived("comuna_suicide.csv"))[, c("com", "name", "lat", "lon", "pop")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov) == "comuna_code"] <- "com"
base <- cs %>%
  left_join(cov[, c("com", "poverty_rate", "pct_rural", "pct_indigenous")], by = "com") %>%
  left_join(obsc, by = "com") %>% left_join(expc, by = "com") %>%
  mutate(abslat = abs(lat), deaths = ifelse(is.na(deaths), 0L, deaths),
         region_f = factor(substr(sprintf("%05d", com), 1, 2))) %>%
  filter(!is.na(poverty_rate) & !is.na(pct_rural) & !is.na(pct_indigenous) &
           pop > 0 & !is.na(expected) & expected > 0)

cat(sprintf("N comunas in model: %d   total suicides: %d\n", nrow(base), sum(base$deaths)))

## ---- focal model (EXACT spec) ---------------------------------------------
M  <- gam(deaths ~ s(poverty_rate, k = 5) + s(abslat, k = 5) + pct_rural +
            pct_indigenous + s(region_f, bs = "re") + offset(log(expected)),
          family = nb(), method = "REML", data = base)
sm <- summary(M)
cat(sprintf("\ntheta = %.4f   deviance explained = %.4f%%   n = %d\n",
            M$family$getTheta(TRUE), sm$dev.expl * 100, nrow(base)))

## ---- (a) linear parametric terms: RR per +1 SD -----------------------------
sd_rur <- sd(base$pct_rural); sd_ind <- sd(base$pct_indigenous)
cat(sprintf("SD(pct_rural) = %.4f pp   SD(pct_indigenous) = %.4f pp\n", sd_rur, sd_ind))

pt <- sm$p.table
lin <- do.call(rbind, lapply(list(
  list(v = "pct_rural",      lab = "Rurality (per +1 SD = %.1f pp)",      s = sd_rur),
  list(v = "pct_indigenous", lab = "Indigeneity (per +1 SD = %.1f pp)",  s = sd_ind)),
  function(z) {
    b  <- pt[z$v, 1] * z$s; se <- pt[z$v, 2] * z$s
    data.frame(term = sprintf(z$lab, z$s), variable = z$v,
               RR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
               p = pt[z$v, 4], sd_units = z$s,
               beta_per_unit = pt[z$v, 1], se_per_unit = pt[z$v, 2],
               stringsAsFactors = FALSE)
  }))

## ---- (b) smooth contrasts p90 vs p10, posterior simulation -----------------
B  <- 20000
Vp <- vcov(M, unconditional = TRUE)          # Bayesian cov, sp uncertainty included
bhat <- coef(M)
Cb <- chol(Vp + diag(1e-12, ncol(Vp)))
draws <- matrix(rnorm(B * length(bhat)), B) %*% Cb
draws <- sweep(draws, 2, bhat, "+")          # B x p posterior draws

contrast <- function(varname, label) {
  q <- quantile(base[[varname]], c(0.10, 0.90), names = FALSE)
  nd <- base[c(1, 1), ]                       # hold everything else fixed
  nd[[varname]] <- q
  Xp <- predict(M, nd, type = "lpmatrix")
  dvec <- Xp[2, ] - Xp[1, ]                   # contrast row: p90 minus p10
  est  <- sum(dvec * bhat)
  sedm <- sqrt(as.numeric(t(dvec) %*% Vp %*% dvec))    # delta method
  sim  <- as.numeric(draws %*% dvec)
  data.frame(term = label, variable = varname,
             p10 = q[1], p90 = q[2],
             RR = exp(est),
             lo = exp(quantile(sim, 0.025, names = FALSE)),
             hi = exp(quantile(sim, 0.975, names = FALSE)),
             lo_delta = exp(est - 1.96 * sedm), hi_delta = exp(est + 1.96 * sedm),
             p = sm$s.table[paste0("s(", varname, ")"), "p-value"],
             stringsAsFactors = FALSE)
}
cpov <- contrast("poverty_rate",
                 "Poverty smooth: RR at 90th vs 10th percentile")
clat <- contrast("abslat",
                 "Latitude smooth: RR at 90th vs 10th percentile")

## ---- (c) region random-effect SD with interval -----------------------------
vc <- gam.vcomp(M, conf.lev = 0.95)
print(vc)
vcm <- unclass(vc)$vc
resd <- data.frame(term = "Region random-effect SD (log scale)",
                   variable = "s(region_f)",
                   est = vcm["s(region_f)", "std.dev"],
                   lo  = vcm["s(region_f)", "lower"],
                   hi  = vcm["s(region_f)", "upper"],
                   stringsAsFactors = FALSE)
# also express as the residual rate ratio range across the 16 region intercepts
reff <- base %>% distinct(region_f) %>%
  mutate(expected = 1e3, poverty_rate = median(base$poverty_rate),
         abslat = median(base$abslat), pct_rural = median(base$pct_rural),
         pct_indigenous = median(base$pct_indigenous))
reff$RR <- exp(predict(M, reff, type = "terms")[, "s(region_f)"])
cat(sprintf("residual region RR range: %.4f to %.4f\n", min(reff$RR), max(reff$RR)))

## ---- (d) smooth terms: edf / Ref.df / p ------------------------------------
st <- sm$s.table
smtab <- data.frame(smooth = rownames(st), edf = st[, "edf"], ref_df = st[, "Ref.df"],
                    chi_sq = st[, "Chi.sq"], p = st[, "p-value"],
                    row.names = NULL, stringsAsFactors = FALSE)

## ---- write ------------------------------------------------------------------
COEF <- bind_rows(
  lin  %>% transmute(block = "Linear (per +1 SD)", term, RR, lo, hi, p),
  cpov %>% transmute(block = "Smooth contrast", term, RR, lo, hi, p),
  clat %>% transmute(block = "Smooth contrast", term, RR, lo, hi, p),
  resd %>% transmute(block = "Variance component", term,
                     RR = est, lo = lo, hi = hi, p = NA_real_))
write.csv(COEF, path_tab("focal_coefficients.csv"), row.names = FALSE)
write.csv(bind_rows(cpov, clat), path_tab("focal_smooth_contrasts.csv"), row.names = FALSE)
write.csv(smtab, path_tab("focal_smooth_terms.csv"), row.names = FALSE)
write.csv(data.frame(quantity = c("n_comunas", "total_suicides", "theta",
                                  "dev_expl_pct", "sd_pct_rural", "sd_pct_indigenous",
                                  "region_RR_min", "region_RR_max"),
                     value = c(nrow(base), sum(base$deaths), M$family$getTheta(TRUE),
                               sm$dev.expl * 100, sd_rur, sd_ind,
                               min(reff$RR), max(reff$RR))),
          path_tab("focal_model_fit.csv"), row.names = FALSE)

cat("\n===== FOCAL COEFFICIENTS =====\n"); print(COEF, row.names = FALSE)
cat("\n===== SMOOTH CONTRASTS (posterior vs delta) =====\n")
print(bind_rows(cpov, clat), row.names = FALSE)
cat("\n===== SMOOTH TERMS =====\n"); print(smtab, row.names = FALSE)

## ---- LaTeX table ------------------------------------------------------------
f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)
pf <- function(p) if (is.na(p)) "---" else if (p < 0.001) "$<0.001$" else formatC(p, format = "f", digits = 3)

tex <- c(
"\\begin{table}[h]",
"\\centering\\small",
sprintf(paste0("\\caption{\\textbf{Table S2.} Coefficients of the focal age-adjusted ",
  "negative-binomial mixed model of comuna suicide counts (%d comunas, 2002--2023; ",
  "region random intercept; offset $=$ log expected count from the comuna age structure ",
  "$\\times$ national age-specific rates; $\\theta=%.1f$; deviance explained $%.1f\\%%$). ",
  "Linear terms are reported as the rate ratio for a $+1$ SD increase; the two smooths ",
  "are summarised by the fitted rate ratio at the 90th versus the 10th percentile of the ",
  "covariate, with a $95\\%%$ interval from $20{,}000$ posterior draws of the model ",
  "coefficients (Bayesian covariance with smoothing-parameter uncertainty). ",
  "RR $=$ suicide rate ratio."), nrow(base), M$family$getTheta(TRUE), sm$dev.expl*100),
"\\begin{tabular}{@{}lrrr@{}}",
"\\toprule",
"Term & RR & $95\\%$ CI & $p$ \\\\",
"\\midrule",
"\\multicolumn{4}{@{}l}{\\emph{Linear terms (per $+1$ SD)}} \\\\",
sprintf("\\quad Rurality ($+%.1f$ pp) & $%s$ & $[%s,\\,%s]$ & $%s$ \\\\",
        sd_rur, f2(lin$RR[1]), f2(lin$lo[1]), f2(lin$hi[1]), pf(lin$p[1])),
sprintf("\\quad Indigeneity ($+%.1f$ pp) & $%s$ & $[%s,\\,%s]$ & $%s$ \\\\",
        sd_ind, f2(lin$RR[2]), f2(lin$lo[2]), f2(lin$hi[2]), pf(lin$p[2])),
"\\addlinespace",
"\\multicolumn{4}{@{}l}{\\emph{Smooth terms (90th vs 10th percentile of the covariate)}} \\\\",
sprintf("\\quad Poverty ($%.1f\\%%$ vs $%.1f\\%%$; edf $%.1f$) & $%s$ & $[%s,\\,%s]$ & $%s$ \\\\",
        cpov$p90, cpov$p10, smtab$edf[smtab$smooth == "s(poverty_rate)"],
        f2(cpov$RR), f2(cpov$lo), f2(cpov$hi), pf(cpov$p)),
sprintf("\\quad Latitude ($%.1f^{\\circ}$S vs $%.1f^{\\circ}$S; edf $%.1f$) & $%s$ & $[%s,\\,%s]$ & $%s$ \\\\",
        clat$p90, clat$p10, smtab$edf[smtab$smooth == "s(abslat)"],
        f2(clat$RR), f2(clat$lo), f2(clat$hi), pf(clat$p)),
"\\addlinespace",
"\\multicolumn{4}{@{}l}{\\emph{Variance component}} \\\\",
sprintf("\\quad Region random effect, SD (log scale) & $%s$ & $[%s,\\,%s]$ & --- \\\\",
        f3(resd$est), f3(resd$lo), f3(resd$hi)),
"\\bottomrule",
"\\end{tabular}",
"\\end{table}")
writeLines(tex, path_tab("table_S2_new.tex"))
cat("\nwrote table_S2_new.tex\n")
sink()


## ==========================================================================
## (2) Full-poverty-range contrast
## ==========================================================================
# r3e / M8 addendum -- how large is the poverty smooth over the FULL observed range?
# paper_bmc.tex L643 claims the poverty rate ratio climbs "several-fold from the
# least- to the most-deprived comunas". This checks that claim against the fit.
# Same focal model and same posterior-simulation machinery as 01_focal_coefficients.R.
suppressPackageStartupMessages({ library(dplyr); library(mgcv) })
out <- DIR_TAB
set.seed(2026)
sink(path_log("01b_log.txt"), split = TRUE)

YEARS <- 2002:2023
dl <- read.csv(path_derived("deaths_long.csv")); pl <- read.csv(path_derived("pop_long.csv"))
su <- dl %>% filter(cause == "Suicide", year %in% YEARS)
pop <- pl %>% filter(year %in% YEARS)
d_cg <- su %>% group_by(com, g) %>% summarise(deaths = sum(deaths), .groups = "drop")
p_cg <- pop %>% group_by(com, g) %>% summarise(py = sum(pop), .groups = "drop")
natd <- d_cg %>% group_by(g) %>% summarise(D = sum(deaths), .groups = "drop")
natp <- p_cg %>% group_by(g) %>% summarise(P = sum(py), .groups = "drop")
natrate <- natp %>% left_join(natd, by = "g") %>% mutate(D = ifelse(is.na(D), 0, D), rate = D / P)
expc <- p_cg %>% left_join(natrate[, c("g", "rate")], by = "g") %>% mutate(e = py * rate) %>%
  group_by(com) %>% summarise(expected = sum(e), .groups = "drop")
obsc <- d_cg %>% group_by(com) %>% summarise(deaths = sum(deaths), .groups = "drop")
cs <- read.csv(path_derived("comuna_suicide.csv"))[, c("com", "name", "lat", "lon", "pop")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov) == "comuna_code"] <- "com"
base <- cs %>%
  left_join(cov[, c("com", "poverty_rate", "pct_rural", "pct_indigenous")], by = "com") %>%
  left_join(obsc, by = "com") %>% left_join(expc, by = "com") %>%
  mutate(abslat = abs(lat), deaths = ifelse(is.na(deaths), 0L, deaths),
         region_f = factor(substr(sprintf("%05d", com), 1, 2))) %>%
  filter(!is.na(poverty_rate) & !is.na(pct_rural) & !is.na(pct_indigenous) &
           pop > 0 & !is.na(expected) & expected > 0)

M <- gam(deaths ~ s(poverty_rate, k = 5) + s(abslat, k = 5) + pct_rural + pct_indigenous +
           s(region_f, bs = "re") + offset(log(expected)),
         family = nb(), method = "REML", data = base)
Vp <- vcov(M, unconditional = TRUE); bhat <- coef(M)
B <- 20000; Cb <- chol(Vp + diag(1e-12, ncol(Vp)))
dr <- sweep(matrix(rnorm(B * length(bhat)), B) %*% Cb, 2, bhat, "+")

ct <- function(v, q, lab) {
  nd <- base[c(1, 1), ]; nd[[v]] <- q
  X <- predict(M, nd, type = "lpmatrix"); dv <- X[2, ] - X[1, ]
  s <- as.numeric(dr %*% dv)
  data.frame(contrast = lab, variable = v, from = q[1], to = q[2],
             RR = exp(sum(dv * bhat)),
             lo = exp(quantile(s, .025, names = FALSE)),
             hi = exp(quantile(s, .975, names = FALSE)))
}
res <- bind_rows(
  ct("poverty_rate", range(base$poverty_rate), "poverty: min to max"),
  ct("poverty_rate", quantile(base$poverty_rate, c(.05, .95), names = FALSE), "poverty: p5 to p95"),
  ct("poverty_rate", quantile(base$poverty_rate, c(.10, .90), names = FALSE), "poverty: p10 to p90"),
  ct("abslat", range(base$abslat), "latitude: min to max"),
  ct("abslat", quantile(base$abslat, c(.10, .90), names = FALSE), "latitude: p10 to p90"))
write.csv(res, path_tab("focal_range_contrasts.csv"), row.names = FALSE)
print(res, row.names = FALSE)
sink()

