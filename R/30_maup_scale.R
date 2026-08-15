#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 30_maup_scale.R
##
## PAPER RESULTS PRODUCED
##   * Table S15 — aggregation-scale (MAUP) sensitivity with 95% CIs:
##       poverty RR 1.22 (comuna, n=345) -> 1.08 (province, n=56) -> 1.00
##       (region, n=16); latitude RR 1.15 -> 1.15 -> 1.10.
##   * Table 2 (tab:diag), MAUP rows — the same point estimates.
##   * Results, "Scale dependence (MAUP)"; Limitations, MAUP paragraph.
##
## Aggregation: deaths and expected counts summed over member comunas;
## covariates population-weighted means; z-scores recomputed within each scale.
## Province / region keys = first 3 / first 2 digits of the 5-digit comuna code.
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
## OUTPUTS  outputs/tables/maup_scales.csv
##
## Runs standalone from the derived data; fast (a few seconds).
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# r2d (R2.9) — MAUP scale-effect analysis, clean re-run with CIs.
# Re-estimates the suicide poverty and latitude associations at three nested
# aggregation scales (comuna n=345, province n=56, region n=16) under the SAME
# negative-binomial specification: deaths ~ z(poverty)+z(abslat)+z(rural)+
# z(indigenous) + offset(log expected), family nb().
# Aggregation: deaths and expected counts SUMMED over member comunas (exact,
# since both are counts); covariates POPULATION-WEIGHTED means (2002-2023 mean
# population from comuna_suicide.csv 'pop'); z-scores recomputed within scale.
# Province/region keys = first 3 / first 2 digits of the 5-digit comuna code
# (official cut-2018 coding). Same construction as multiyear/deep_analysis.R (6),
# now with 95% CIs written to CSV.
suppressPackageStartupMessages({library(dplyr); library(mgcv)})
y0 <- 2002; y1 <- 2023
D  <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon","pop")]
cov<- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"
Dw <- D %>% filter(year>=y0,year<=y1); Pw <- P %>% filter(year>=y0,year<=y1)
py  <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")
Pg  <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")
dcg <- Dw %>% group_by(com,g,cause) %>% summarise(dn=sum(deaths),.groups="drop")
natr<- dcg %>% group_by(cause,g) %>% summarise(Dn=sum(dn),.groups="drop") %>%
       left_join(Pg,by="g") %>% mutate(rate=Dn/Pg)
expc<- py %>% left_join(natr,by="g",relationship="many-to-many") %>% mutate(e=py*rate) %>%
       group_by(cause,com) %>% summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc <- Dw %>% group_by(cause,com) %>% summarise(deaths=sum(deaths),.groups="drop")
base<- cs %>% left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous))
sd <- base %>%
  left_join(subset(dcc,cause=="Suicide") %>% transmute(com,td=deaths),by="com") %>%
  left_join(subset(expc,cause=="Suicide") %>% transmute(com,expected),by="com") %>%
  mutate(deaths=ifelse(is.na(td),0,td),
         expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
cat(sprintf("N comunas=%d suicides=%d\n", nrow(sd), sum(sd$deaths)))

fit_scale <- function(level, name){
  key <- substr(sprintf("%05d",sd$com),1,level)
  g <- sd %>% mutate(k=key) %>% group_by(k) %>%
    summarise(deaths=sum(deaths), expected=sum(expected),
              poverty_rate=weighted.mean(poverty_rate,pop),
              abslat=weighted.mean(abslat,pop),
              pct_rural=weighted.mean(pct_rural,pop),
              pct_indigenous=weighted.mean(pct_indigenous,pop), .groups="drop") %>%
    mutate(expected=ifelse(expected<=0,1e-4,expected))
  m <- gam(deaths ~ scale(poverty_rate)+scale(abslat)+scale(pct_rural)+scale(pct_indigenous)+
             offset(log(expected)), family=nb(), data=g)
  ct <- summary(m)$p.table
  row <- function(v, lab) data.frame(scale=name, n=nrow(g), covariate=lab,
    RR = exp(ct[v,1]), lo = exp(ct[v,1]-1.96*ct[v,2]), hi = exp(ct[v,1]+1.96*ct[v,2]),
    p = ct[v,4])
  rbind(row("scale(poverty_rate)","Poverty"), row("scale(abslat)","Latitude"))
}
res <- rbind(fit_scale(5,"comuna"), fit_scale(3,"province"), fit_scale(2,"region"))
print(res, digits=4)
write.csv(res, path_tab("maup_scales.csv"), row.names=FALSE)
cat("written outputs/tables/maup_scales.csv\n")


## ==========================================================================
## Scale-invariant (fixed-metric) MAUP columns of Table S14
## ==========================================================================
## Integrator verification of audit items M3 (concurvity), M4 (coordinates), M5 (MAUP scale)
suppressPackageStartupMessages({library(dplyr); library(mgcv)})
y0 <- 2002; y1 <- 2023
D <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[, c("com","lat","lon")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"
Dw <- D %>% filter(year>=y0, year<=y1); Pw <- P %>% filter(year>=y0, year<=y1)
py <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop), .groups="drop")
Pg <- py %>% group_by(g) %>% summarise(Pg=sum(py), .groups="drop")
dcg <- Dw %>% group_by(cause,com,g) %>% summarise(dn=sum(deaths), .groups="drop")
natr <- dcg %>% group_by(cause,g) %>% summarise(Dn=sum(dn), .groups="drop") %>%
  left_join(Pg, by="g") %>% mutate(rate=Dn/Pg)
expc <- natr %>% left_join(py, by="g", relationship="many-to-many") %>%
  mutate(e=py*rate) %>% group_by(cause,com) %>% summarise(expected=sum(e,na.rm=TRUE), .groups="drop")
dcc <- Dw %>% group_by(cause,com) %>% summarise(deaths=sum(deaths), .groups="drop")
popc <- py %>% group_by(com) %>% summarise(pop=sum(py)/ (y1-y0+1), .groups="drop")
base <- cs %>% left_join(cov[, c("com","poverty_rate","pct_rural","pct_indigenous")], by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous)) %>%
  mutate(region_f=factor(substr(sprintf("%05d",com),1,2))) %>%
  left_join(popc, by="com")
sd <- base %>% left_join(subset(dcc,cause=="Suicide") %>% transmute(com,td=deaths), by="com") %>%
  left_join(subset(expc,cause=="Suicide") %>% transmute(com,expected), by="com") %>%
  mutate(deaths=ifelse(is.na(td),0,td), expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
cat(sprintf("N=%d suicides=%d\n", nrow(sd), sum(sd$deaths)))

Hmisc_wtd_var <- function(x,w){ mw <- sum(w*x)/sum(w); sum(w*(x-mw)^2)/sum(w) }
## ---- M3 concurvity -------------------------------------------------------
mS <- gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+
          s(region_f,bs="re")+s(lon,lat,k=30)+offset(log(expected)),
          family=nb(), method="REML", data=sd)
w <- concurvity(mS, full=FALSE)$worst; o <- concurvity(mS, full=FALSE)$observed
e <- concurvity(mS, full=FALSE)$estimate
cat("\n=== M3 concurvity vs s(lon,lat) ===\n")
for (t in c("s(poverty_rate)","s(abslat)"))
  cat(sprintf("  %-16s worst=%.3f observed=%.3f estimate=%.3f\n", t,
              w[t,"s(lon,lat)"], o[t,"s(lon,lat)"], e[t,"s(lon,lat)"]))
ft <- concurvity(mS, full=TRUE)
cat("  full=TRUE (term vs all others):\n")
print(round(ft[, c("s(poverty_rate)","s(abslat)","s(lon,lat)")],3))
mp <- gam(poverty_rate ~ s(lon,lat,k=30), data=sd)
cat(sprintf("  dev.expl of poverty ~ s(lon,lat,k=30): %.2f%%\n", summary(mp)$dev.expl*100))

## ---- M4 coordinate systems ----------------------------------------------
cc <- read.csv(path_tab("centroid_check.csv"))
hav <- function(lon1,lat1,lon2,lat2){
  R <- 6371; p <- pi/180
  a <- sin((lat2-lat1)*p/2)^2 + cos(lat1*p)*cos(lat2*p)*sin((lon2-lon1)*p/2)^2
  2*R*asin(pmin(1,sqrt(a)))
}
dd <- hav(cc$lon, cc$lat, cc$lon_ch, cc$lat_ch)
cat("\n=== M4 point-on-surface (4326) vs st_centroid-on-UTM (4674) ===\n")
cat(sprintf("  r(|lat| series) = %.6f;  max |dlat| = %.3f deg; max separation = %.1f km; n>10km = %d\n",
            cor(abs(cc$lat), abs(cc$lat_ch)), max(abs(cc$lat-cc$lat_ch)), max(dd), sum(dd>10)))
cat(sprintf("  largest-separation comuna: %d (%.1f km)\n", cc$com[which.max(dd)], max(dd)))

## ---- M5 MAUP on a common metric -----------------------------------------
cat("\n=== M5 MAUP: standardized vs scale-invariant ===\n")
fit_scale <- function(level, name){
  key <- substr(sprintf("%05d", sd$com), 1, level)
  g <- sd %>% mutate(k=key) %>% group_by(k) %>%
    summarise(deaths=sum(deaths), expected=sum(expected),
              poverty_rate=weighted.mean(poverty_rate,pop), abslat=weighted.mean(abslat,pop),
              pct_rural=weighted.mean(pct_rural,pop), pct_indigenous=weighted.mean(pct_indigenous,pop),
              pop=sum(pop), .groups="drop") %>%
    mutate(expected=ifelse(expected<=0,1e-4,expected))
  sdp <- sqrt(Hmisc_wtd_var(g$poverty_rate, g$pop)); sdl <- sqrt(Hmisc_wtd_var(g$abslat, g$pop))
  m <- gam(deaths ~ scale(poverty_rate)+scale(abslat)+scale(pct_rural)+scale(pct_indigenous)+
             offset(log(expected)), family=nb(), data=g)
  mu <- gam(deaths ~ poverty_rate + abslat + pct_rural + pct_indigenous +
              offset(log(expected)), family=nb(), data=g)
  cu <- summary(mu)$p.table
  data.frame(scale=name, n=nrow(g),
             sd_pov=sd(g$poverty_rate), sd_lat=sd(g$abslat),
             wsd_pov=sdp, wsd_lat=sdl,
             RRz_pov=exp(summary(m)$p.table["scale(poverty_rate)",1]),
             RRz_lat=exp(summary(m)$p.table["scale(abslat)",1]),
             pct_per_deg=100*(exp(cu["abslat",1])-1),
             pct_per_pp =100*(exp(cu["poverty_rate",1])-1),
             RR_lat_5877=exp(cu["abslat",1]*5.877),
             RR_pov_4354=exp(cu["poverty_rate",1]*4.354))
}
Hmisc_wtd_var <- function(x,w){ mw <- sum(w*x)/sum(w); sum(w*(x-mw)^2)/sum(w) }
res <- rbind(fit_scale(5,"comuna"), fit_scale(3,"province"), fit_scale(2,"region"))
print(res, digits=4)
write.csv(res, path_tab("maup_scale_invariant.csv"), row.names=FALSE)
cat("\nDone.\n")

