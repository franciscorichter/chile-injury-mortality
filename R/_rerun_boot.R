## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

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

