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
