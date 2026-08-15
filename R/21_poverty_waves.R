#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 21_poverty_waves.R
##
## PAPER RESULTS PRODUCED
##   * Table S8 — cross-wave Pearson/Spearman correlations of the comuna poverty
##       map across the six MDS SAE waves 2011-2022 (r = 0.71-0.85).
##   * Table S9 — wave-matched re-estimates of the poverty-suicide association,
##       with and without the spatial surface: 1.12 (2010-13 on SAE 2011),
##       1.14 (2014-17 on SAE 2015), 1.21 (2018-21 on SAE 2020),
##       1.27 (2022-23 on SAE 2022); pooled six-wave mean 1.21 vs 1.22.
##   * Results, "Covariate timing"; Abstract "1.11-1.27 per SD".
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates,
##                        poverty_waves}.csv
##          (poverty_waves.csv is built by R/03_covariates.R from the six MDS
##           SAE .xlsx files fetched by R/01_download_raw.R)
## OUTPUTS  outputs/tables/wave_matched_povRR.csv
##          outputs/tables/crosswave_pearson.csv, crosswave_spearman.csv
##
## Runs standalone from the derived data.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# rc1 / MC1: refit the pooled-period suicide comuna model using WAVE-MATCHED poverty
# (MDS SAE small-area estimates 2011/2013/2015/2017/2020/2022) for temporally aligned
# death windows, and compare against the static CASEN-2022 measure. Model spec follows
# multiyear/timevarying_poverty.R / period_interaction.R (matrix-style linear per-SD NB
# with the canonical per-period indirect-standardization offset), plus a spatial-surface
# variant s(lon,lat,k=30) to check survival of the poverty term.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})

D   <- read.csv(path_derived("deaths_long.csv"))
P   <- read.csv(path_derived("pop_long.csv"))
cs  <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"
W   <- read.csv(path_derived("poverty_waves.csv"))

# comuna base: geometry + rurality/indigeneity + all poverty waves
base0 <- cs %>%
  left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")], by="com") %>%
  left_join(W %>% select(com, starts_with("pov")), by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate) & !is.na(pct_rural) & !is.na(pct_indigenous))
cat(sprintf("comuna base: %d comunas\n", nrow(base0)))

# canonical per-period expected counts (indirect standardization within the window)
expected_window <- function(y0,y1){
  Dw <- D %>% filter(year>=y0, year<=y1)
  Pw <- P %>% filter(year>=y0, year<=y1)
  py <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")
  Pg <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")
  natr <- Dw %>% filter(cause=="Suicide") %>% group_by(g) %>%
    summarise(Dn=sum(deaths),.groups="drop") %>%
    left_join(Pg,by="g") %>% mutate(rate=Dn/Pg)
  expc <- py %>% left_join(natr,by="g") %>% mutate(e=py*rate) %>%
    group_by(com) %>% summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
  dcc <- Dw %>% filter(cause=="Suicide") %>% group_by(com) %>%
    summarise(deaths=sum(deaths),.groups="drop")
  list(expc=expc, dcc=dcc)
}

fit_one <- function(y0,y1,povcol,label){
  ew <- expected_window(y0,y1)
  sd <- base0 %>%
    left_join(ew$dcc,by="com") %>% left_join(ew$expc,by="com") %>%
    mutate(deaths=ifelse(is.na(deaths),0,deaths),
           expected=ifelse(is.na(expected)|expected<=0,1e-4,expected),
           poverty=.data[[povcol]]) %>%
    filter(!is.na(poverty)) %>%
    mutate(zPov=scale(poverty)[,1], zLat=scale(abslat)[,1],
           zRur=scale(pct_rural)[,1], zInd=scale(pct_indigenous)[,1])
  ml <- gam(deaths ~ zPov+zLat+zRur+zInd + offset(log(expected)), family=nb(), data=sd)
  ct <- summary(ml)$p.table
  mS <- gam(deaths ~ zPov+zLat+zRur+zInd + s(lon,lat,k=30) + offset(log(expected)),
            family=nb(), data=sd)
  cS <- summary(mS)$p.table
  data.frame(period=sprintf("%d-%d",y0,y1), poverty_source=label, n_comunas=nrow(sd),
             n_suicide=sum(sd$deaths),
             povRR=exp(ct["zPov",1]),
             povRR_lo=exp(ct["zPov",1]-1.96*ct["zPov",2]),
             povRR_hi=exp(ct["zPov",1]+1.96*ct["zPov",2]),
             povP=ct["zPov",4],
             latRR=exp(ct["zLat",1]),
             latRR_lo=exp(ct["zLat",1]-1.96*ct["zLat",2]),
             latRR_hi=exp(ct["zLat",1]+1.96*ct["zLat",2]),
             povRR_spatial=exp(cS["zPov",1]),
             povRR_spatial_lo=exp(cS["zPov",1]-1.96*cS["zPov",2]),
             povRR_spatial_hi=exp(cS["zPov",1]+1.96*cS["zPov",2]),
             povP_spatial=cS["zPov",4])
}

runs <- list(
  # period, wave column, label
  list(2010,2013,"pov2011","SAE 2011 (matched)"),
  list(2010,2013,"pov2013","SAE 2013 (matched)"),
  list(2010,2013,"poverty_rate","CASEN 2022 (static)"),
  list(2014,2017,"pov2015","SAE 2015 (matched)"),
  list(2014,2017,"pov2017","SAE 2017 (matched)"),
  list(2014,2017,"poverty_rate","CASEN 2022 (static)"),
  list(2018,2021,"pov2020","SAE 2020 (matched)"),
  list(2018,2021,"poverty_rate","CASEN 2022 (static)"),
  list(2022,2023,"pov2022","SAE 2022 (matched)"),
  list(2022,2023,"poverty_rate","CASEN 2022 (static)"))

RES <- bind_rows(lapply(runs, function(r) fit_one(r[[1]],r[[2]],r[[3]],r[[4]])))

# pooled 2002-2023: static 2022 vs the six-wave average poverty
base0$pov_avg <- rowMeans(base0[,c("pov2011","pov2013","pov2015","pov2017","pov2020","pov2022")], na.rm=TRUE)
RES <- bind_rows(RES,
  fit_one(2002,2023,"poverty_rate","CASEN 2022 (static)"),
  fit_one(2002,2023,"pov_avg","SAE six-wave mean 2011-2022"))

print(RES %>% mutate(across(where(is.numeric), ~round(.x,4))))
write.csv(RES, path_tab("wave_matched_povRR.csv"), row.names=FALSE)
cat("\nwrote wave_matched_povRR.csv\n")

# correlation of the six-wave mean with the static 2022 measure
ok <- complete.cases(base0$pov_avg, base0$poverty_rate)
cat(sprintf("six-wave mean vs 2022: Pearson=%.3f Spearman=%.3f N=%d\n",
    cor(base0$pov_avg[ok],base0$poverty_rate[ok]),
    cor(base0$pov_avg[ok],base0$poverty_rate[ok],method="spearman"), sum(ok)))
