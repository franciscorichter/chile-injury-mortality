#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 22_seasonality_harmonic.R
##
## PAPER RESULTS PRODUCED
##   * Figure 6 (fig:season)  — outputs/figures/fig_seasonality_model.png
##   * Table S4               — harmonic model comparison and coefficients
##   * Results / Discussion   — national peak-to-mean RR 1.13 [1.11,1.15];
##       peak month 11.6 [11.4,11.9]; seasonality LRT chi2_2 = 142.2, p<1e-30;
##       second harmonic chi2_2 = 0.83, p = 0.66; latitude x season interaction
##       chi2_2 = 0.95, p = 0.62; region heterogeneity chi2_28 = 40.9, p = 0.055;
##       Aysen 1.35 [1.18,1.59], Magallanes 1.27 [1.13,1.46],
##       Metropolitana 1.14 [1.11,1.18]; 40,716 suicides with valid month+region.
##
## INPUTS   data/derived/region_month_raw.csv  (region x month suicide counts,
##            extracted once from the raw DEIS microdata; see R/02_build_panel.R)
##          data/derived/pop_long.csv, data/derived/chile_lat.csv
## OUTPUTS  outputs/tables/seasonality_model_comparison.csv,
##          seasonality_model_table.csv, seasonality_model_table.tex,
##          seasonality_region_amplitude_ci.csv,
##          seasonality_latitude_amplitude_curve.csv
##          outputs/figures/fig_seasonality_model.png
##          outputs/logs/22_seasonality_key_numbers.txt
##
## Runs standalone from the derived data.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# ============================================================================
# rc7 / MC7 — Formal harmonic count model for suicide seasonality, 2002-2023.
#
# Replaces the descriptive peak-month / mean amplitude analysis with a
# negative-binomial harmonic regression on region x month suicide counts:
#
#   deaths_{rm} ~ NB(mu_{rm}, theta)
#   log mu_{rm} = region_r + a1*cos(2*pi*m/12) + b1*sin(2*pi*m/12) [+ 2nd harmonic]
#                 + (g1*cos + g2*sin) x south_r          <- latitude interaction
#                 + log(PY_r * dayshare_m)               <- exposure offset
#
# Counts come from the raw DEIS microdata pre-aggregated by
# revision1/rc7 awk step into region_month_raw.csv (EDAD_TIPO==1,
# DIAG2 X60-X84, month from FECHA_DEF, 2002-2023 — same conventions as
# regen_seasonality_2002_2023.R). Exposure: region person-years from
# multiyear/pop_long.csv (comuna -> region by code prefix) x pooled
# days-in-month share (leap years counted).
#
# Inference: LRTs for the 2nd harmonic and for the latitude x seasonality
# interaction; per-region amplitude (peak/mean rate ratio, exp(A)) and peak
# timing with 95% CIs by parametric bootstrap (MVN draws from coef/vcov of
# the saturated region-specific-harmonic model, B = 10000).
# Outputs (all in revision1/rc7/): model_comparison.csv, model_table.csv,
# model_table.tex, region_amplitude_ci.csv, latitude_amplitude_curve.csv,
# fig_seasonality_model.png, key_numbers.txt
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggrepel)
  library(MASS); library(patchwork)
})
set.seed(2026)

sink(path_log("22_seasonality_key_numbers.txt"), split = TRUE)

## ---- 1. counts: region x month (from raw DEIS, awk pre-aggregation) -------
fold <- function(x){x <- tolower(x); x <- chartr("áéíóúñ","aeioun",x); gsub("[^a-z ]","",x)}
rc <- function(nom){f <- fold(nom); dplyr::case_when(grepl("arica",f)~15L, grepl("tarapac",f)~1L,
  grepl("antofagasta",f)~2L, grepl("atacama",f)~3L, grepl("coquimbo",f)~4L, grepl("valpara",f)~5L,
  grepl("metropolitana",f)~13L, grepl("higgins",f)~6L, grepl("maule",f)~7L, grepl("nuble",f)~16L,
  grepl("biobio",f)~8L, grepl("araucan",f)~9L, grepl("los rios",f)~14L, grepl("los lagos",f)~10L,
  grepl("aisen|aysen",f)~11L, grepl("magallanes",f)~12L, TRUE~NA_integer_)}

cnt <- read.table(path_derived("region_month_raw.csv"), sep=";", quote="",
                  col.names=c("region_name","month","n"), stringsAsFactors=FALSE) %>%
  mutate(reg = rc(region_name), month = as.integer(month), n = as.integer(n))
stopifnot(!any(is.na(cnt$reg)), nrow(cnt)==192)
cat(sprintf("Total suicides with valid month + region, 2002-2023: %d\n", sum(cnt$n)))

## ---- 2. exposure: region person-years x pooled days-in-month share --------
pop <- read.csv(path_derived("pop_long.csv")) %>% filter(year %in% 2002:2023) %>%
  mutate(reg = com %/% 1000) %>% group_by(reg) %>% summarise(py = sum(pop), .groups="drop")
stopifnot(nrow(pop)==16)

yrs  <- 2002:2023
dim_ <- c(31,28,31,30,31,30,31,31,30,31,30,31)
days <- dim_ * length(yrs)
days[2] <- days[2] + sum(sapply(yrs, function(y) (y%%4==0 && (y%%100!=0 || y%%400==0))))
share <- days / sum(days)

lat <- read.csv(path_derived("chile_lat.csv"))[, c("reg","lat","lab")]

d <- cnt %>% left_join(pop, by="reg") %>% left_join(lat, by="reg") %>%
  mutate(south = -lat,
         c1 = cos(2*pi*month/12), s1 = sin(2*pi*month/12),
         c2 = cos(4*pi*month/12), s2 = sin(4*pi*month/12),
         off = log(py * share[month]),
         region = factor(reg))

## ---- 3. models -------------------------------------------------------------
m_0    <- glm.nb(n ~ region                                  + offset(off), data=d)
m_h1   <- glm.nb(n ~ region + c1 + s1                        + offset(off), data=d)
m_h2   <- glm.nb(n ~ region + c1 + s1 + c2 + s2              + offset(off), data=d)
m_int1 <- glm.nb(n ~ region + c1 + s1 + south:c1 + south:s1  + offset(off), data=d)
m_int2 <- glm.nb(n ~ region + c1 + s1 + c2 + s2 +
                        south:c1 + south:s1                  + offset(off), data=d)
m_sat  <- glm.nb(n ~ region + region:c1 + region:s1          + offset(off), data=d)

lrt <- function(m0, m1){ ll0 <- as.numeric(logLik(m0)); ll1 <- as.numeric(logLik(m1))
  df <- attr(logLik(m1),"df") - attr(logLik(m0),"df")
  stat <- 2*(ll1-ll0); c(stat=stat, df=df, p=pchisq(stat, df, lower.tail=FALSE)) }

t_seas <- lrt(m_0, m_h1)      # any seasonality at all?
t_h2   <- lrt(m_h1, m_h2)     # 2nd harmonic needed?
t_int  <- lrt(m_h1, m_int1)   # latitude x seasonality (primary test, 2 df)
t_int2 <- lrt(m_h2, m_int2)   # same test with 2nd harmonic retained
t_het  <- lrt(m_int1, m_sat)  # region heterogeneity beyond linear-in-latitude

cmp <- data.frame(
  model = c("M0: region only (no seasonality)",
            "H1: region + 1st harmonic",
            "H2: region + 1st + 2nd harmonic",
            "INT1: H1 + latitude x harmonic",
            "INT2: H2 + latitude x harmonic",
            "SAT: region-specific harmonics"),
  df    = sapply(list(m_0,m_h1,m_h2,m_int1,m_int2,m_sat), function(m) attr(logLik(m),"df")),
  logLik= sapply(list(m_0,m_h1,m_h2,m_int1,m_int2,m_sat), function(m) as.numeric(logLik(m))),
  AIC   = sapply(list(m_0,m_h1,m_h2,m_int1,m_int2,m_sat), AIC))
write.csv(cmp, path_tab("seasonality_model_comparison.csv"), row.names=FALSE)
print(cmp)
cat(sprintf("LRT overall seasonality (M0 -> H1): chi2(%d) = %.2f, p = %.4g\n", t_seas["df"], t_seas["stat"], t_seas["p"]))
cat(sprintf("LRT 2nd harmonic (H1 -> H2):        chi2(%d) = %.2f, p = %.4g\n", t_h2["df"],  t_h2["stat"],  t_h2["p"]))
cat(sprintf("LRT latitude x season (H1 -> INT1): chi2(%d) = %.2f, p = %.4g\n", t_int["df"], t_int["stat"], t_int["p"]))
cat(sprintf("LRT latitude x season (H2 -> INT2): chi2(%d) = %.2f, p = %.4g\n", t_int2["df"],t_int2["stat"],t_int2["p"]))
cat(sprintf("LRT region heterogeneity beyond latitude (INT1 -> SAT): chi2(%d) = %.2f, p = %.4g\n",
            t_het["df"], t_het["stat"], t_het["p"]))

## primary model = INT1 unless the 2nd harmonic is supported
use2 <- t_h2["p"] < 0.05
m_pri <- if (use2) m_int2 else m_int1
cat(sprintf("2nd harmonic %s (AIC H1 %.1f vs H2 %.1f); primary model = %s\n",
            ifelse(use2,"RETAINED","not supported"), AIC(m_h1), AIC(m_h2),
            ifelse(use2,"INT2","INT1")))
cat(sprintf("Primary model theta = %.1f (SE %.1f)\n", m_pri$theta, m_pri$SE.theta))

## coefficient table of the primary model
ct <- summary(m_pri)$coefficients
tab <- data.frame(term=rownames(ct), est=ct[,1], se=ct[,2], z=ct[,3], p=ct[,4],
                  lo=ct[,1]-1.96*ct[,2], hi=ct[,1]+1.96*ct[,2], row.names=NULL)
write.csv(tab, path_tab("seasonality_model_table.csv"), row.names=FALSE)

## ---- 4. amplitude & peak with CIs (parametric bootstrap) -------------------
B <- 10000
amp_fun  <- function(a,b) sqrt(a^2+b^2)                       # log-scale amplitude A
peak_fun <- function(a,b){ p <- (atan2(b,a)/(2*pi)*12) %% 12; ifelse(p < .5, p+12, p) }
circ_ci  <- function(x, ref){                                  # CI for circular month
  y <- (x - ref + 6) %% 12 - 6                                 # center on ref, (-6,6]
  q <- quantile(y, c(.025,.975)); (c(q[1],q[2]) + ref) %% 12 }

## 4a. per-region amplitude/peak from the saturated model
cf <- coef(m_sat); V <- vcov(m_sat)
draws <- MASS::mvrnorm(B, cf, V)
regs <- levels(d$region)
per <- lapply(regs, function(r){
  ia <- paste0("region",r,":c1"); ib <- paste0("region",r,":s1")
  a <- cf[ia]; b <- cf[ib]; da <- draws[,ia]; db <- draws[,ib]
  A <- amp_fun(a,b); Ab <- amp_fun(da,db)
  pk <- peak_fun(a,b); pkb <- peak_fun(da,db); pci <- circ_ci(pkb, pk)
  data.frame(reg=as.integer(r), A=A, ratio=exp(A),
             ratio_lo=exp(quantile(Ab,.025)), ratio_hi=exp(quantile(Ab,.975)),
             peak=pk, peak_lo=pci[1], peak_hi=pci[2])
})
per <- bind_rows(per) %>% left_join(lat, by="reg") %>% mutate(south=-lat) %>%
  left_join(cnt %>% group_by(reg) %>% summarise(total=sum(n), .groups="drop"), by="reg") %>%
  arrange(south)
write.csv(per, path_tab("seasonality_region_amplitude_ci.csv"), row.names=FALSE)
cat("\nPer-region peak-to-mean rate ratio exp(A) [95% CI] and peak month [95% CI]:\n")
print(as.data.frame(per %>% transmute(lab, south=round(south,1), ratio=round(ratio,3),
                        lo=round(ratio_lo,3), hi=round(ratio_hi,3),
                        peak=round(peak,1), pk_lo=round(peak_lo,1), pk_hi=round(peak_hi,1),
                        total)))

## 4b. latitude-trend amplitude curve from the primary model
cfp <- coef(m_pri); Vp <- vcov(m_pri); drp <- MASS::mvrnorm(B, cfp, Vp)
a_at <- function(cc, s) cc["c1"] + cc["c1:south"]*s
b_at <- function(cc, s) cc["s1"] + cc["s1:south"]*s
## name handling: R may store interaction as "c1:south" or "south:c1"
nm <- names(cfp)
ca <- nm[grepl("^(c1:south|south:c1)$", nm)]; sb <- nm[grepl("^(s1:south|south:s1)$", nm)]
grid <- data.frame(south = seq(min(d$south), max(d$south), length.out=80))
curve <- t(sapply(grid$south, function(s){
  a <- cfp["c1"] + cfp[ca]*s; b <- cfp["s1"] + cfp[sb]*s
  Ab <- amp_fun(drp[,"c1"] + drp[,ca]*s, drp[,"s1"] + drp[,sb]*s)
  c(ratio = exp(amp_fun(a,b)), lo = exp(quantile(Ab,.025)), hi = exp(quantile(Ab,.975)))
}))
grid <- cbind(grid, as.data.frame(curve)); names(grid) <- c("south","ratio","lo","hi")
write.csv(grid, path_tab("seasonality_latitude_amplitude_curve.csv"), row.names=FALSE)

## implied amplitudes at 20S and 50S + interaction summary
for (s0 in c(20,50)) {
  a <- cfp["c1"] + cfp[ca]*s0; b <- cfp["s1"] + cfp[sb]*s0
  Ab <- amp_fun(drp[,"c1"] + drp[,ca]*s0, drp[,"s1"] + drp[,sb]*s0)
  cat(sprintf("Model-implied peak/mean ratio at %d S: %.3f (95%% CI %.3f-%.3f)\n",
              s0, exp(amp_fun(a,b)), exp(quantile(Ab,.025)), exp(quantile(Ab,.975))))
}

## national peak timing (pooled): harmonic-only model coefficients
aN <- coef(m_h1)["c1"]; bN <- coef(m_h1)["s1"]
drN <- MASS::mvrnorm(B, coef(m_h1), vcov(m_h1))
pkN <- peak_fun(aN,bN); pkNb <- peak_fun(drN[,"c1"], drN[,"s1"]); pciN <- circ_ci(pkNb, pkN)
AN <- amp_fun(aN,bN); ANb <- amp_fun(drN[,"c1"], drN[,"s1"])
cat(sprintf("National peak month (H1): %.2f (95%% CI %.2f-%.2f); peak/mean ratio %.3f (%.3f-%.3f)\n",
            pkN, pciN[1], pciN[2], exp(AN), exp(quantile(ANb,.025)), exp(quantile(ANb,.975))))

## ---- 5. LaTeX table --------------------------------------------------------
fm <- function(x,d=3) formatC(x, format="f", digits=d)
sel <- tab %>% filter(!grepl("^region|Intercept", term))
tex <- c("\\begin{tabular}{lrrrr}", "\\hline",
  "Term & Estimate & SE & $z$ & $p$ \\\\", "\\hline",
  sprintf("%s & %s & %s & %s & %s \\\\",
          c("$\\cos(2\\pi m/12)$","$\\sin(2\\pi m/12)$",
            "$\\cos \\times$ latitude ($^{\\circ}$S)","$\\sin \\times$ latitude ($^{\\circ}$S)")[
            match(sel$term, c("c1","s1",ca,sb))],
          fm(sel$est,4), fm(sel$se,4), fm(sel$z,2),
          ifelse(sel$p<0.001,"$<0.001$",fm(sel$p,3))),
  "\\hline", "\\end{tabular}")
writeLines(tex, path_tab("seasonality_model_table.tex"))

## ---- 6. figure -------------------------------------------------------------
## Panel A: fitted seasonal curves by latitude band + observed monthly relative rates
band_of <- function(s) cut(s, c(-Inf,30,38,Inf),
                           labels=c("North (<30°S)","Centre (30–38°S)","South (>38°S)"))
d$band <- band_of(d$south)
obs <- d %>% mutate(expo = py*share[month]) %>% group_by(band, month) %>%
  summarise(n=sum(n), expo=sum(expo), .groups="drop") %>% group_by(band) %>%
  mutate(rel = (n/expo) / (sum(n)/sum(expo))) %>% ungroup()
band_lat <- d %>% distinct(reg, south, py, band) %>% group_by(band) %>%
  summarise(south = weighted.mean(south, py), .groups="drop")
mgrid <- expand.grid(m = seq(1,13,length.out=200), band = band_lat$band) %>%
  left_join(band_lat, by="band") %>%
  mutate(a = cfp["c1"] + cfp[ca]*south, b = cfp["s1"] + cfp[sb]*south,
         seas = a*cos(2*pi*m/12) + b*sin(2*pi*m/12))
if (use2) mgrid$seas <- mgrid$seas + cfp["c2"]*cos(4*pi*mgrid$m/12) + cfp["s2"]*sin(4*pi*mgrid$m/12)
mgrid <- mgrid %>% group_by(band) %>%
  mutate(rel = exp(seas)/mean(exp(seas[seq(1,199,length.out=12)]))) %>% ungroup()

LT <- c("North (<30°S)"="dotted","Centre (30–38°S)"="dashed","South (>38°S)"="solid")
SH <- c("North (<30°S)"=1,"Centre (30–38°S)"=0,"South (>38°S)"=16)
names(PAL_BAND) <- names(LT)  # theme names use en-dash; align

pA <- ggplot() +
  geom_hline(yintercept=1, colour="grey80", linewidth=.4) +
  geom_point(data=obs, aes(month, rel, colour=band, shape=band), size=1.9, alpha=.8) +
  geom_line(data=mgrid, aes(m, rel, colour=band, linetype=band), linewidth=.85) +
  scale_colour_manual(values=PAL_BAND, name=NULL) +
  scale_linetype_manual(values=LT, name=NULL) +
  scale_shape_manual(values=SH, name=NULL) +
  scale_x_continuous(breaks=seq(1,12,2), labels=c("Jan","Mar","May","Jul","Sep","Nov"),
                     limits=c(1,13), expand=expansion(add=c(.2,0))) +
  labs(x=NULL, y="Rate relative to annual mean",
       title="Fitted seasonal curves by latitude band",
       subtitle="NB harmonic model with latitude × season interaction;\npoints = observed monthly relative rates") +
  theme(legend.position="bottom")

## Panel B: per-region peak/mean ratio with 95% CI vs latitude + model curve
pB <- ggplot() +
  geom_ribbon(data=grid, aes(south, ymin=lo, ymax=hi), fill=ribbon_fill, alpha=.8) +
  geom_line(data=grid, aes(south, ratio), colour=SUICIDE, linewidth=.85) +
  geom_errorbar(data=per, aes(south, ymin=ratio_lo, ymax=ratio_hi),
                width=0, colour="grey55", linewidth=.45) +
  geom_point(data=per, aes(south, ratio, size=total), colour=SUICIDE, alpha=.85) +
  scale_size_area(max_size=5.5, guide="none") +
  geom_text_repel(data=per, aes(south, ratio, label=lab), size=2.5, colour="grey35",
                  seed=1, max.overlaps=Inf, box.padding=.25) +
  geom_hline(yintercept=1, colour="grey80", linewidth=.4) +
  scale_x_south() +
  labs(x="Latitude", y="Peak-to-mean rate ratio, exp(A)",
       title="Seasonal amplitude against latitude",
       subtitle=sprintf("Region estimates ± 95%% CI (saturated model); curve = latitude trend ± 95%% CI.\nLatitude × season LRT: χ²(%d) = %.1f, p = %.3f", t_int["df"], t_int["stat"], t_int["p"]))

tt <- theme(plot.title=element_text(face="bold", size=rel(1.0), hjust=0, colour=INK, margin=margin(b=2)))
g <- (pA + tt) + (pB + tt + SRC("DEIS, 2002–2023")) + plot_layout(widths=c(1,1))
ggsave(path_fig("fig_seasonality_model.png"), g, width=11, height=4.8, dpi=200, bg="white")
cat("wrote fig_seasonality_model.png\n")
sink()


## ==========================================================================
## Profile-likelihood amplitude intervals (Table S22) — supersede the percentile intervals
## ==========================================================================
# ============================================================================
# r3e / M10 -- Regional seasonal-amplitude intervals that CAN cover the null.
#
# PROBLEM (audit M10b). rc7/seasonal_model.R L127 defines the amplitude as the
# Euclidean norm  A = sqrt(a^2 + b^2)  of the two first-harmonic coefficients,
# and L142-143 takes RAW PERCENTILE quantiles of B = 10000 multivariate-normal
# draws of (a,b).  Because the norm of any draw is strictly positive, every such
# interval excludes A = 0 -- i.e. excludes "no seasonality" -- BY CONSTRUCTION,
# and at small true amplitudes the percentile interval is shifted upward (the
# draws follow a Rice distribution whose median exceeds A when A/sigma is small).
# All 16 published regional intervals therefore exclude a ratio of 1 mechanically
# and cannot be read as evidence of nonzero seasonality in low-amplitude regions.
#
# FIX ADOPTED (primary): PROFILE-LIKELIHOOD (likelihood-ratio) interval for A.
#   Why this one, over BCa and over the basic/reverse-percentile interval:
#   (i)  It is the inversion of exactly the likelihood-ratio machinery the rest
#        of the seasonality analysis already rests on (the paper's conclusions
#        rest on the LRTs, which are unaffected).
#   (ii) It respects the boundary A >= 0: the lower limit simply reaches 0 when
#        the data do not exclude "no seasonality", so the interval can and does
#        cover the null, which is the defect being repaired.
#   (iii) It is invariant to the reparameterization (a,b) <-> (A,phi), whereas
#        percentile/BCa intervals for a norm are not.
#   (iv) BCa needs an acceleration constant; with only 12 month-cells per region
#        a jackknife acceleration is unstable, and BCa still cannot place mass
#        at A = 0.
#
#   Construction. The saturated model of rc7 (`n ~ region + region:c1 +
#   region:s1 + offset(off)`) gives every region its own intercept and its own
#   (a_r, b_r), and with the dispersion held at the saturated-model MLE the
#   log-likelihood separates exactly into 16 independent 12-observation blocks.
#   For region r we therefore profile within its own block:
#       a = A cos(phi),  b = A sin(phi),
#       l_p(A) = max over (intercept, phi) of the NB log-likelihood,
#   and take {A : 2[l_hat - l_p(A)] <= chi2_{1,0.95} = 3.8415}, solved by
#   uniroot on each side.  The lower limit is truncated at A = 0 (the parameter
#   boundary); when 2[l_hat - l_p(0)] does not exceed the critical value the
#   interval reaches the null.
#
#   NULL TEST. At A = 0 the phase phi is unidentified (a Davies problem), so the
#   1-df calibration is not the right one for testing A = 0. We therefore report
#   separately, for each region, the honest 2-df LRT of a_r = b_r = 0 ("no
#   seasonality in this region"), which is the quantity that should carry the
#   evidential claim.
#
# SECONDARY (cross-check, reported alongside): the reverse-percentile ("basic")
#   bootstrap interval  [2*A_hat - q_.975(A*), 2*A_hat - q_.025(A*)]  computed
#   from the SAME MVN draws as the published percentile interval, so the two are
#   directly comparable. It can fall below 0 on the A scale (equivalently below
#   a ratio of 1), which is again the property that lets it cover the null.
#
# ALSO VERIFIED HERE (audit M10a): the two flagged numbers -- the Metropolitan
#   upper limit and the "far-southern point estimates are the largest" claim --
#   read straight off rc7/region_amplitude_ci.csv.
#
# Outputs (revision1/r3e/): region_amplitude_ci_corrected.csv,
#   region_amplitude_comparison.csv, amplitude_ranking_check.csv,
#   table_S27_amplitude.tex, 02_log.txt
# ============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(MASS) })
out <- DIR_TAB
set.seed(2026)
sink(path_log("02_log.txt"), split = TRUE)

## ---- 1. rebuild the rc7 data exactly (seasonal_model.R L39-71) -------------
fold <- function(x) { x <- tolower(x); x <- chartr("áéíóúñ", "aeioun", x); gsub("[^a-z ]", "", x) }
rc <- function(nom) { f <- fold(nom); dplyr::case_when(
  grepl("arica", f) ~ 15L, grepl("tarapac", f) ~ 1L, grepl("antofagasta", f) ~ 2L,
  grepl("atacama", f) ~ 3L, grepl("coquimbo", f) ~ 4L, grepl("valpara", f) ~ 5L,
  grepl("metropolitana", f) ~ 13L, grepl("higgins", f) ~ 6L, grepl("maule", f) ~ 7L,
  grepl("nuble", f) ~ 16L, grepl("biobio", f) ~ 8L, grepl("araucan", f) ~ 9L,
  grepl("los rios", f) ~ 14L, grepl("los lagos", f) ~ 10L, grepl("aisen|aysen", f) ~ 11L,
  grepl("magallanes", f) ~ 12L, TRUE ~ NA_integer_) }

cnt <- read.table(path_derived("region_month_raw.csv"), sep = ";", quote = "",
                  col.names = c("region_name", "month", "n"), stringsAsFactors = FALSE) %>%
  mutate(reg = rc(region_name), month = as.integer(month), n = as.integer(n))
stopifnot(!any(is.na(cnt$reg)), nrow(cnt) == 192)

pop <- read.csv(path_derived("pop_long.csv")) %>% filter(year %in% 2002:2023) %>%
  mutate(reg = com %/% 1000) %>% group_by(reg) %>% summarise(py = sum(pop), .groups = "drop")
yrs <- 2002:2023; dim_ <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
days <- dim_ * length(yrs)
days[2] <- days[2] + sum(sapply(yrs, function(y) (y %% 4 == 0 && (y %% 100 != 0 || y %% 400 == 0))))
share <- days / sum(days)
lat <- read.csv(path_derived("chile_lat.csv"))[, c("reg", "lat", "lab")]

d <- cnt %>% left_join(pop, by = "reg") %>% left_join(lat, by = "reg") %>%
  mutate(south = -lat, c1 = cos(2 * pi * month / 12), s1 = sin(2 * pi * month / 12),
         off = log(py * share[month]), region = factor(reg))
cat(sprintf("Total suicides with valid month + region, 2002-2023: %d\n", sum(d$n)))

## ---- 2. saturated model (rc7 L80) ------------------------------------------
m_sat <- glm.nb(n ~ region + region:c1 + region:s1 + offset(off), data = d)
th <- m_sat$theta
cat(sprintf("Saturated-model theta = %.1f (SE %.1f); logLik = %.4f, df = %d\n",
            th, m_sat$SE.theta, as.numeric(logLik(m_sat)), attr(logLik(m_sat), "df")))

## ---- 3. per-region block likelihood (theta fixed at the saturated MLE) -----
## With theta fixed, the NB log-likelihood separates exactly over regions.
nll_block <- function(par, y, off, c1, s1, theta) {
  mu <- exp(par[1] + par[2] * c1 + par[3] * s1 + off)
  -sum(dnbinom(y, size = theta, mu = mu, log = TRUE))
}
## constrained: amplitude fixed at A, free (intercept, phase)
nll_A <- function(par, A, y, off, c1, s1, theta) {
  a <- A * cos(par[2]); b <- A * sin(par[2])
  mu <- exp(par[1] + a * c1 + b * s1 + off)
  -sum(dnbinom(y, size = theta, mu = mu, log = TRUE))
}

regs <- levels(d$region)
crit1 <- qchisq(0.95, 1)

prof_one <- function(r, theta) {
  dd <- d[d$region == r, ]
  y <- dd$n; off <- dd$off; c1 <- dd$c1; s1 <- dd$s1
  ## unconstrained block MLE
  f0 <- optim(c(log(sum(y) / sum(exp(off))), 0, 0), nll_block, y = y, off = off,
              c1 = c1, s1 = s1, theta = theta, method = "BFGS",
              control = list(reltol = 1e-14, maxit = 2000))
  ahat <- f0$par[2]; bhat <- f0$par[3]
  Ahat <- sqrt(ahat^2 + bhat^2); phihat <- atan2(bhat, ahat)
  ll_hat <- -f0$value
  ## profile at a given A: multi-start over phase
  ll_prof <- function(A) {
    if (A <= 0) {
      g <- optim(f0$par[1], function(p) {
        mu <- exp(p + off); -sum(dnbinom(y, size = theta, mu = mu, log = TRUE)) },
        method = "Brent", lower = -30, upper = 30)
      return(-g$value)
    }
    starts <- c(phihat, phihat + pi/2, phihat - pi/2, phihat + pi)
    best <- -Inf
    for (ph0 in starts) {
      g <- optim(c(f0$par[1], ph0), nll_A, A = A, y = y, off = off, c1 = c1, s1 = s1,
                 theta = theta, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
      best <- max(best, -g$value)
    }
    best
  }
  g <- function(A) 2 * (ll_hat - ll_prof(A)) - crit1
  ## lower limit
  if (g(0) <= 0) { lo <- 0; lo_at_boundary <- TRUE } else {
    lo <- uniroot(g, c(0, Ahat), tol = 1e-8)$root; lo_at_boundary <- FALSE }
  ## upper limit: expand until g > 0
  hi_up <- Ahat + 0.05
  while (g(hi_up) < 0 && hi_up < Ahat + 5) hi_up <- hi_up + 0.05
  hi <- uniroot(g, c(Ahat, hi_up), tol = 1e-8)$root
  ## honest 2-df LRT of a = b = 0 in this region
  lr0 <- 2 * (ll_hat - ll_prof(0))
  data.frame(reg = as.integer(r), A = Ahat, phi = phihat,
             A_lo = lo, A_hi = hi, lo_at_boundary = lo_at_boundary,
             lrt2 = lr0, p_lrt2 = pchisq(lr0, 2, lower.tail = FALSE),
             stringsAsFactors = FALSE)
}

PR <- bind_rows(lapply(regs, prof_one, theta = th))

## sanity: block MLE amplitudes must reproduce the saturated-model amplitudes
cf <- coef(m_sat)
chk <- sapply(regs, function(r) {
  a <- cf[paste0("region", r, ":c1")]; b <- cf[paste0("region", r, ":s1")]
  sqrt(a^2 + b^2) })
cat(sprintf("max |block-MLE amplitude - saturated-model amplitude| = %.2e\n",
            max(abs(PR$A - as.numeric(chk)))))

## theta sensitivity: Poisson limit
PRp <- bind_rows(lapply(regs, prof_one, theta = 1e8))
cat(sprintf("max |profile limits, theta=%.0f vs Poisson limit| : lo %.2e, hi %.2e\n",
            th, max(abs(PR$A_lo - PRp$A_lo)), max(abs(PR$A_hi - PRp$A_hi))))

## ---- 4. the two published methods, recomputed on the same draws ------------
B <- 10000
set.seed(2026)
V <- vcov(m_sat)
draws <- MASS::mvrnorm(B, cf, V)
BOOT <- bind_rows(lapply(regs, function(r) {
  ia <- paste0("region", r, ":c1"); ib <- paste0("region", r, ":s1")
  Ahat <- sqrt(cf[ia]^2 + cf[ib]^2)
  Ab <- sqrt(draws[, ia]^2 + draws[, ib]^2)
  qs <- quantile(Ab, c(.025, .975), names = FALSE)
  data.frame(reg = as.integer(r),
             A_pct_lo = qs[1], A_pct_hi = qs[2],            # published percentile method
             A_boot_med = median(Ab),                        # upward shift diagnostic
             A_basic_lo = 2 * Ahat - qs[2],                  # reverse-percentile (basic)
             A_basic_hi = 2 * Ahat - qs[1],
             stringsAsFactors = FALSE) }))

## ---- 5. assemble comparison table ------------------------------------------
old <- read.csv(path_tab("seasonality_region_amplitude_ci.csv"))
CMP <- PR %>% left_join(BOOT, by = "reg") %>% left_join(lat, by = "reg") %>%
  left_join(old %>% dplyr::select(reg, ratio_old = ratio, lo_old = ratio_lo, hi_old = ratio_hi),
            by = "reg") %>%
  left_join(cnt %>% group_by(reg) %>% summarise(total = sum(n), .groups = "drop"), by = "reg") %>%
  mutate(south = -lat,
         ratio       = exp(A),
         ratio_lo    = exp(A_lo),   ratio_hi    = exp(A_hi),      # PRIMARY (profile LR)
         ratio_bas_lo = exp(A_basic_lo), ratio_bas_hi = exp(A_basic_hi),  # basic bootstrap
         ratio_pct_lo = exp(A_pct_lo),   ratio_pct_hi = exp(A_pct_hi),    # published method
         boot_med_ratio = exp(A_boot_med),
         covers_null = ratio_lo <= 1 + 1e-12) %>%
  arrange(south)

cat(sprintf("\nmax |recomputed percentile limits - published rc7 limits| : lo %.4f, hi %.4f\n",
            max(abs(CMP$ratio_pct_lo - CMP$lo_old)), max(abs(CMP$ratio_pct_hi - CMP$hi_old))))

write.csv(CMP %>% transmute(reg, lab, south, total, A, ratio,
                            ratio_lo, ratio_hi, lo_at_boundary,
                            lrt2, p_lrt2),
          path_tab("region_amplitude_ci_corrected.csv"), row.names = FALSE)
write.csv(CMP %>% transmute(reg, lab, south, total, ratio,
                            old_percentile_lo = ratio_pct_lo, old_percentile_hi = ratio_pct_hi,
                            profileLR_lo = ratio_lo, profileLR_hi = ratio_hi,
                            basicboot_lo = ratio_bas_lo, basicboot_hi = ratio_bas_hi,
                            boot_median_ratio = boot_med_ratio,
                            lrt2_chisq = lrt2, lrt2_p = p_lrt2, covers_null),
          path_tab("region_amplitude_comparison.csv"), row.names = FALSE)

cat("\n===== REGIONAL AMPLITUDE: published percentile vs profile-LR vs basic bootstrap =====\n")
print(as.data.frame(CMP %>% transmute(lab, south = round(south, 1), total,
  ratio = round(ratio, 3),
  old = sprintf("[%.3f,%.3f]", ratio_pct_lo, ratio_pct_hi),
  profLR = sprintf("[%.3f,%.3f]", ratio_lo, ratio_hi),
  basic  = sprintf("[%.3f,%.3f]", ratio_bas_lo, ratio_bas_hi),
  bootmed = round(boot_med_ratio, 3),
  lrt2p = signif(p_lrt2, 3), null = covers_null)), row.names = FALSE)

cat(sprintf("\nRegions whose PROFILE interval covers the null (ratio 1): %d of 16 -- %s\n",
            sum(CMP$covers_null), paste(CMP$lab[CMP$covers_null], collapse = ", ")))
cat(sprintf("Regions whose 2-df LRT does not reject 'no seasonality' at 0.05: %d of 16 -- %s\n",
            sum(CMP$p_lrt2 > 0.05), paste(CMP$lab[CMP$p_lrt2 > 0.05], collapse = ", ")))
cat(sprintf("Regions whose PUBLISHED percentile interval covers the null: %d of 16\n",
            sum(CMP$ratio_pct_lo <= 1)))

## ---- 6. M10(a): the two flagged numbers, read off the published CSV --------
cat("\n===== M10(a) VERIFICATION, straight from rc7/region_amplitude_ci.csv =====\n")
rk <- old %>% arrange(desc(ratio)) %>%
  transmute(rank = row_number(), lab, lat, south = -lat, ratio, ratio_lo, ratio_hi, total)
print(head(as.data.frame(rk), 6), row.names = FALSE)
write.csv(rk, path_tab("amplitude_ranking_check.csv"), row.names = FALSE)
rm_hi <- old$ratio_hi[old$lab == "R.M."]
cat(sprintf("\nR.M. ratio_hi = %.6f -> rounds to %.2f at 2 dp (manuscript prints 1.18: WRONG)\n",
            rm_hi, round(rm_hi, 2)))
cat(sprintf("Rank order of point estimates: 1st %s %.4f (lat %.1f S), 2nd %s %.4f (lat %.1f S), 3rd %s %.4f (lat %.1f S)\n",
            rk$lab[1], rk$ratio[1], rk$south[1], rk$lab[2], rk$ratio[2], rk$south[2],
            rk$lab[3], rk$ratio[3], rk$south[3]))
cat(sprintf("'far-southern estimates are the largest' -> REFUTED: %s (lat %.1f S) outranks %s (lat %.1f S)\n",
            rk$lab[2], rk$south[2], rk$lab[3], rk$south[3]))
cat(sprintf("Counts of the three largest-amplitude regions: %s %d, %s %d, %s %d; national median region count %d\n",
            rk$lab[1], rk$total[1], rk$lab[2], rk$total[2], rk$lab[3], rk$total[3],
            as.integer(median(old$total))))
cat(sprintf("Correlation between region suicide count and amplitude: Spearman rho = %.3f (p = %.4f)\n",
            suppressWarnings(cor(old$total, old$ratio, method = "spearman")),
            suppressWarnings(cor.test(old$total, old$ratio, method = "spearman")$p.value)))
## overlap with the national level (published percentile intervals)
natlo <- 1.113; nathi <- 1.150   # national peak/mean 1.131 (1.113-1.150), rc7 key_numbers.txt
cat("\nOverlap of published regional percentile intervals with the national interval (1.113-1.150):\n")
for (l in c("Aysén", "Magallanes", "Tarapacá")) {
  o <- old[old$lab == l, ]
  cat(sprintf("  %-11s [%.4f, %.4f] -> %s national interval\n", l, o$ratio_lo, o$ratio_hi,
              ifelse(o$ratio_hi >= natlo && o$ratio_lo <= nathi, "OVERLAPS", "DOES NOT OVERLAP")))
}
cat("\nSame check under the corrected PROFILE intervals:\n")
for (l in c("Aysén", "Magallanes", "Tarapacá")) {
  o <- CMP[CMP$lab == l, ]
  cat(sprintf("  %-11s [%.4f, %.4f] -> %s national interval\n", l, o$ratio_lo, o$ratio_hi,
              ifelse(o$ratio_hi >= natlo && o$ratio_lo <= nathi, "OVERLAPS", "DOES NOT OVERLAP")))
}

## ---- 7. LaTeX table S27 -----------------------------------------------------
f3 <- function(x) formatC(x, format = "f", digits = 3)
rows <- sprintf("%s & %s & %d & %s & $[%s,\\,%s]$ & $[%s,\\,%s]$ & %s \\\\",
                CMP$lab, formatC(CMP$south, format = "f", digits = 1), CMP$total,
                f3(CMP$ratio), f3(CMP$ratio_pct_lo), f3(CMP$ratio_pct_hi),
                f3(CMP$ratio_lo), f3(CMP$ratio_hi),
                ifelse(CMP$p_lrt2 < 0.001, "$<0.001$", formatC(CMP$p_lrt2, format = "f", digits = 3)))
tex <- c("\\begin{table}[h]", "\\centering\\small",
"\\caption{\\textbf{Table S27.} Regional seasonal amplitude (peak-to-mean suicide rate ratio) with two interval constructions. The published interval is the percentile interval of $10{,}000$ multivariate-normal draws of the two first-harmonic coefficients; because the amplitude is a Euclidean norm, every such interval excludes a ratio of $1$ by construction. The profile-likelihood interval inverts the likelihood-ratio statistic for the amplitude with the phase profiled out, truncated at the boundary $A=0$, and can therefore reach the null. The last column is the honest $2$-df likelihood-ratio test of no seasonality in that region.}",
"\\begin{tabular}{@{}lrrrccr@{}}", "\\toprule",
"Region & Lat. ($^{\\circ}$S) & Deaths & Ratio & Percentile CI (published) & Profile-LR CI & LRT $p$ \\\\",
"\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tex, path_tab("table_S27_amplitude.tex"))
cat("\nwrote table_S27_amplitude.tex\n")
sink()



## ==========================================================================
## Overlap and count relation of the two interval constructions
## ==========================================================================
# r3e / M10 addendum -- two checks the audit's fix sentence depends on.
# (1) The manuscript compares the far-southern intervals to the METROPOLITAN
#     region's interval ("overlap the national level (1.14, 1.11-1.18 in the
#     Metropolitan region)"), not to the pooled national harmonic interval.
#     Re-run the overlap test against R.M. under both interval constructions.
# (2) Quantify the "these are the small-count regions" reading: amplitude vs
#     region death count, and interval WIDTH vs region death count.
suppressPackageStartupMessages({ library(dplyr) })
out <- DIR_TAB
sink(path_log("02b_log.txt"), split = TRUE)

old <- read.csv(path_tab("seasonality_region_amplitude_ci.csv"))
new <- read.csv(path_tab("region_amplitude_ci_corrected.csv"))
J <- old %>% dplyr::select(reg, lab, total, ratio, pct_lo = ratio_lo, pct_hi = ratio_hi) %>%
  left_join(new %>% dplyr::select(reg, prof_lo = ratio_lo, prof_hi = ratio_hi, p_lrt2), by = "reg")

ov <- function(a1, a2, b1, b2) (a2 >= b1) && (a1 <= b2)
rm_pct <- c(J$pct_lo[J$lab == "R.M."], J$pct_hi[J$lab == "R.M."])
rm_pro <- c(J$prof_lo[J$lab == "R.M."], J$prof_hi[J$lab == "R.M."])
cat(sprintf("R.M. percentile interval  [%.4f, %.4f]\n", rm_pct[1], rm_pct[2]))
cat(sprintf("R.M. profile-LR interval  [%.4f, %.4f]\n", rm_pro[1], rm_pro[2]))
for (l in c("Aysén", "Magallanes", "Tarapacá")) {
  r <- J[J$lab == l, ]
  cat(sprintf("%-11s pct [%.4f,%.4f] %-16s | prof [%.4f,%.4f] %s\n", l,
    r$pct_lo, r$pct_hi, ifelse(ov(r$pct_lo, r$pct_hi, rm_pct[1], rm_pct[2]),
                               "OVERLAPS R.M.", "DOES NOT OVERLAP"),
    r$prof_lo, r$prof_hi, ifelse(ov(r$prof_lo, r$prof_hi, rm_pro[1], rm_pro[2]),
                                 "OVERLAPS R.M.", "DOES NOT OVERLAP")))
}

cat("\n--- amplitude and interval width against region death count ---\n")
J <- J %>% mutate(width_pct = pct_hi - pct_lo, width_prof = prof_hi - prof_lo) %>%
  arrange(total)
print(as.data.frame(J %>% transmute(lab, total, ratio = round(ratio, 3),
      width_pct = round(width_pct, 3), width_prof = round(width_prof, 3))), row.names = FALSE)
cs <- function(x, y, m = "spearman") { t <- suppressWarnings(cor.test(x, y, method = m))
  sprintf("rho = %.3f, p = %.4f", unname(t$estimate), t$p.value) }
cat(sprintf("\ncount vs amplitude        : %s\n", cs(J$total, J$ratio)))
cat(sprintf("count vs profile CI width : %s\n", cs(J$total, J$width_prof)))
cat(sprintf("count vs percentile width : %s\n", cs(J$total, J$width_pct)))
top3 <- J %>% arrange(desc(ratio)) %>% slice(1:3)
cat(sprintf("\nThree largest amplitudes: %s (%d), %s (%d), %s (%d). ",
            top3$lab[1], top3$total[1], top3$lab[2], top3$total[2], top3$lab[3], top3$total[3]))
cat(sprintf("Their count ranks among the 16 regions (1 = fewest deaths): %s. Median region count %d.\n",
            paste(match(top3$total, sort(J$total)), collapse = ", "), as.integer(median(J$total))))
cat(sprintf("Smallest-count region overall: %s (%d), amplitude %.3f; second smallest %s (%d), amplitude %.3f.\n",
            J$lab[1], J$total[1], J$ratio[1], J$lab[2], J$total[2], J$ratio[2]))
write.csv(J, path_tab("amplitude_count_relation.csv"), row.names = FALSE)
sink()



## ==========================================================================
## Figure 7 — seasonality figure v2, drawn with the profile-likelihood intervals
## ==========================================================================
# ============================================================================
# r3e / M10 -- regenerate Figure 6 with the corrected regional amplitude intervals.
#
# Derived from rc7/seasonal_model.R section 6; EVERYTHING is unchanged except
# panel B's error bars, which now show the profile-likelihood intervals computed
# in 02_seasonal_amplitude_ci.R instead of the percentile intervals of the MVN
# draws. The latitude-trend curve and ribbon in panel B come from the primary
# INT1 model and are a smooth function of a 2-parameter contrast, not a norm at
# a single point, so they are left exactly as published; the same goes for the
# whole of panel A and for the LRT quoted in the subtitle.
# Output: revision1/r3e/fig_seasonality_model_v2.png (+ staged copy in figs/).
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggrepel)
  library(MASS); library(patchwork)
})
out <- DIR_TAB
set.seed(2026)

fold <- function(x) { x <- tolower(x); x <- chartr("áéíóúñ", "aeioun", x); gsub("[^a-z ]", "", x) }
rc <- function(nom) { f <- fold(nom); dplyr::case_when(
  grepl("arica", f) ~ 15L, grepl("tarapac", f) ~ 1L, grepl("antofagasta", f) ~ 2L,
  grepl("atacama", f) ~ 3L, grepl("coquimbo", f) ~ 4L, grepl("valpara", f) ~ 5L,
  grepl("metropolitana", f) ~ 13L, grepl("higgins", f) ~ 6L, grepl("maule", f) ~ 7L,
  grepl("nuble", f) ~ 16L, grepl("biobio", f) ~ 8L, grepl("araucan", f) ~ 9L,
  grepl("los rios", f) ~ 14L, grepl("los lagos", f) ~ 10L, grepl("aisen|aysen", f) ~ 11L,
  grepl("magallanes", f) ~ 12L, TRUE ~ NA_integer_) }
cnt <- read.table(path_derived("region_month_raw.csv"), sep = ";", quote = "",
                  col.names = c("region_name", "month", "n"), stringsAsFactors = FALSE) %>%
  mutate(reg = rc(region_name), month = as.integer(month), n = as.integer(n))
pop <- read.csv(path_derived("pop_long.csv")) %>% filter(year %in% 2002:2023) %>%
  mutate(reg = com %/% 1000) %>% group_by(reg) %>% summarise(py = sum(pop), .groups = "drop")
yrs <- 2002:2023; dim_ <- c(31,28,31,30,31,30,31,31,30,31,30,31)
days <- dim_ * length(yrs)
days[2] <- days[2] + sum(sapply(yrs, function(y) (y %% 4 == 0 && (y %% 100 != 0 || y %% 400 == 0))))
share <- days / sum(days)
lat <- read.csv(path_derived("chile_lat.csv"))[, c("reg", "lat", "lab")]
d <- cnt %>% left_join(pop, by = "reg") %>% left_join(lat, by = "reg") %>%
  mutate(south = -lat, c1 = cos(2*pi*month/12), s1 = sin(2*pi*month/12),
         c2 = cos(4*pi*month/12), s2 = sin(4*pi*month/12),
         off = log(py * share[month]), region = factor(reg))

m_h1   <- glm.nb(n ~ region + c1 + s1 + offset(off), data = d)
m_int1 <- glm.nb(n ~ region + c1 + s1 + south:c1 + south:s1 + offset(off), data = d)
lrt <- function(m0, m1) { ll0 <- as.numeric(logLik(m0)); ll1 <- as.numeric(logLik(m1))
  df <- attr(logLik(m1), "df") - attr(logLik(m0), "df")
  st <- 2 * (ll1 - ll0); c(stat = st, df = df, p = pchisq(st, df, lower.tail = FALSE)) }
t_int <- lrt(m_h1, m_int1)
cfp <- coef(m_int1); Vp <- vcov(m_int1); B <- 10000
drp <- MASS::mvrnorm(B, cfp, Vp)
nm <- names(cfp)
ca <- nm[grepl("^(c1:south|south:c1)$", nm)]; sb <- nm[grepl("^(s1:south|south:s1)$", nm)]
amp_fun <- function(a, b) sqrt(a^2 + b^2)
grid <- data.frame(south = seq(min(d$south), max(d$south), length.out = 80))
curve <- t(sapply(grid$south, function(s) {
  a <- cfp["c1"] + cfp[ca]*s; b <- cfp["s1"] + cfp[sb]*s
  Ab <- amp_fun(drp[,"c1"] + drp[,ca]*s, drp[,"s1"] + drp[,sb]*s)
  c(ratio = exp(amp_fun(a,b)), lo = exp(quantile(Ab,.025)), hi = exp(quantile(Ab,.975))) }))
grid <- cbind(grid, as.data.frame(curve)); names(grid) <- c("south","ratio","lo","hi")

## corrected per-region intervals (profile likelihood) from 02_seasonal_amplitude_ci.R
per <- read.csv(path_tab("region_amplitude_ci_corrected.csv"))
stopifnot(nrow(per) == 16, !any(is.na(per$ratio_lo)))

band_of <- function(s) cut(s, c(-Inf,30,38,Inf),
                           labels = c("North (<30°S)","Centre (30–38°S)","South (>38°S)"))
d$band <- band_of(d$south)
obs <- d %>% mutate(expo = py*share[month]) %>% group_by(band, month) %>%
  summarise(n = sum(n), expo = sum(expo), .groups = "drop") %>% group_by(band) %>%
  mutate(rel = (n/expo)/(sum(n)/sum(expo))) %>% ungroup()
band_lat <- d %>% distinct(reg, south, py, band) %>% group_by(band) %>%
  summarise(south = weighted.mean(south, py), .groups = "drop")
mgrid <- expand.grid(m = seq(1,13,length.out=200), band = band_lat$band) %>%
  left_join(band_lat, by = "band") %>%
  mutate(a = cfp["c1"] + cfp[ca]*south, b = cfp["s1"] + cfp[sb]*south,
         seas = a*cos(2*pi*m/12) + b*sin(2*pi*m/12)) %>%
  group_by(band) %>%
  mutate(rel = exp(seas)/mean(exp(seas[seq(1,199,length.out=12)]))) %>% ungroup()

LT <- c("North (<30°S)"="dotted","Centre (30–38°S)"="dashed","South (>38°S)"="solid")
SH <- c("North (<30°S)"=1,"Centre (30–38°S)"=0,"South (>38°S)"=16)
names(PAL_BAND) <- names(LT)

pA <- ggplot() +
  geom_hline(yintercept = 1, colour = "grey80", linewidth = .4) +
  geom_point(data = obs, aes(month, rel, colour = band, shape = band), size = 1.9, alpha = .8) +
  geom_line(data = mgrid, aes(m, rel, colour = band, linetype = band), linewidth = .85) +
  scale_colour_manual(values = PAL_BAND, name = NULL) +
  scale_linetype_manual(values = LT, name = NULL) +
  scale_shape_manual(values = SH, name = NULL) +
  scale_x_continuous(breaks = seq(1,12,2), labels = c("Jan","Mar","May","Jul","Sep","Nov"),
                     limits = c(1,13), expand = expansion(add = c(.2,0))) +
  labs(x = NULL, y = "Rate relative to annual mean",
       title = "Fitted seasonal curves by latitude band",
       subtitle = "NB harmonic model with latitude × season interaction;\npoints = observed monthly relative rates") +
  theme(legend.position = "bottom")

pB <- ggplot() +
  geom_ribbon(data = grid, aes(south, ymin = lo, ymax = hi), fill = ribbon_fill, alpha = .8) +
  geom_line(data = grid, aes(south, ratio), colour = SUICIDE, linewidth = .85) +
  geom_errorbar(data = per, aes(south, ymin = ratio_lo, ymax = ratio_hi),
                width = 0, colour = "grey55", linewidth = .45) +
  geom_point(data = per, aes(south, ratio, size = total), colour = SUICIDE, alpha = .85) +
  scale_size_area(max_size = 5.5, guide = "none") +
  geom_text_repel(data = per, aes(south, ratio, label = lab), size = 2.5, colour = "grey35",
                  seed = 1, max.overlaps = Inf, box.padding = .25) +
  geom_hline(yintercept = 1, colour = "grey80", linewidth = .4) +
  scale_x_south() +
  labs(x = "Latitude", y = "Peak-to-mean rate ratio, exp(A)",
       title = "Seasonal amplitude against latitude",
       subtitle = sprintf("Region estimates ± 95%% profile-likelihood CI; curve = latitude trend ± 95%% CI.\nLatitude × season LRT: χ²(%d) = %.1f, p = %.3f", t_int["df"], t_int["stat"], t_int["p"]))

tt <- theme(plot.title = element_text(face = "bold", size = rel(1.0), hjust = 0, colour = INK,
                                      margin = margin(b = 2)))
g <- (pA + tt) + (pB + tt + SRC("DEIS, 2002–2023")) + plot_layout(widths = c(1,1))
ggsave(path_fig("fig_seasonality_model_v2.png"), g, width = 11, height = 4.8, dpi = 200, bg = "white")
cat("wrote outputs/figures/fig_seasonality_model_v2.png\n")
cat(sprintf("panel B y-range now spans %.3f to %.3f (was %.3f to %.3f)\n",
            min(per$ratio_lo), max(per$ratio_hi), 1.0168, 1.5874))

