#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 32_measured_mechanisms.R
##
## PAPER RESULTS PRODUCED
##   * Table S10 — measured-mechanism sensitivity: adding centroid altitude
##       (SRTM 90 m) and healthcare-facility density (DEIS registry snapshot
##       2026-08-11, per 10,000 mean 2002-2023 population) to the four-covariate
##       suicide specification. Altitude RR 1.01 [0.97,1.05]; facility density
##       RR 1.01 [0.95,1.07]; poverty unchanged at 1.22; latitude 1.15 -> 1.16;
##       AIC 2888.6 / 2890.3 / 2890.6 / 2892.3.
##   * Results, "Two measured mechanisms"; supplement text: 5,093 operational
##       establishments; altitude-latitude r = -0.51; facility density-rurality
##       r = 0.65; altitude p = .21 in the spatial check.
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
##          data/derived/comuna_elevation.csv
##          data/derived/deis_establecimientos_20260811.csv (frozen registry snapshot)
## OUTPUTS  outputs/tables/measured_mechanisms_models.csv
##          data/derived/comuna_altitude_facilities.csv (rebuilt in place)
##
## Runs standalone from the derived data.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# RC4 feasibility track: add two measured comuna-level covariates to the suicide model
#   (1) altitude: comuna-centroid elevation (m), SRTM90m via opentopodata.org
#   (2) healthcare facility density: operational DEIS establishments per 10,000 population
# Refit the pooled 2002-2023 suicide models (matrix z-model + focal GAM + spatial check)
# following the conventions of multiyear/pooled_identification.R.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})

y0 <- 2002L; y1 <- 2023L

D  <- read.csv(path_derived("deaths_long.csv"))
P  <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[, c("com","lat","lon")]
cov<- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"
cov$com <- as.integer(cov$com)

## ---- new covariate 1: elevation ----
elev <- read.csv(path_derived("comuna_elevation.csv"))

## ---- new covariate 2: healthcare facility density ----
e <- read.csv2(path_derived("deis_establecimientos_20260811.csv"), fileEncoding="latin1")
e$vig <- grepl("^Vigente", e$EstadoFuncionamiento)
e$com <- as.integer(e$ComunaCodigo)
hc <- e %>% filter(vig) %>% group_by(com) %>%
  summarise(n_estab = n(),
            n_cosam = sum(grepl("COSAM", TipoEstablecimientoGlosa)),
            .groups="drop")

## mean annual population 2002-2023 (consistent with the exposure denominators)
Pw <- P %>% filter(year>=y0, year<=y1)
mpop <- Pw %>% group_by(com) %>% summarise(mean_pop = sum(pop)/(y1-y0+1), .groups="drop")

## ---- assemble model frame (identical recipe to pooled_identification.R) ----
py  <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")
Pg  <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")
Dw  <- D %>% filter(year>=y0, year<=y1)
dcg <- Dw %>% group_by(com,g,cause) %>% summarise(dn=sum(deaths),.groups="drop")
natr<- dcg %>% group_by(cause,g) %>% summarise(Dn=sum(dn),.groups="drop") %>%
       left_join(Pg,by="g") %>% mutate(rate=Dn/Pg)
expc<- py %>% left_join(natr,by="g",relationship="many-to-many") %>%
       mutate(e=py*rate) %>% group_by(cause,com) %>% summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc <- Dw %>% group_by(cause,com) %>% summarise(deaths=sum(deaths),.groups="drop")

base <- cs %>% left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous)) %>%
  mutate(region_f=factor(substr(sprintf("%05d",com),1,2))) %>%
  left_join(elev, by="com") %>%
  left_join(hc,   by="com") %>%
  left_join(mpop, by="com") %>%
  mutate(n_estab = ifelse(is.na(n_estab), 0, n_estab),
         n_cosam = ifelse(is.na(n_cosam), 0, n_cosam),
         hc_density = n_estab / mean_pop * 1e4,      # facilities per 10,000
         cosam_density = n_cosam / mean_pop * 1e5)   # COSAM per 100,000

sd <- base %>% left_join(subset(dcc,cause=="Suicide")%>%transmute(com,td=deaths),by="com") %>%
  left_join(subset(expc,cause=="Suicide")%>%transmute(com,expected),by="com") %>%
  mutate(deaths=ifelse(is.na(td),0,td),
         expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))

cat(sprintf("N comunas=%d  suicides=%d  elev NA=%d  hc NA=%d\n",
    nrow(sd), sum(sd$deaths), sum(is.na(sd$elev_m)), sum(is.na(sd$hc_density))))
cat("\nCovariate summaries:\n")
print(summary(sd[,c("elev_m","hc_density","cosam_density")]))
cat("\nCorrelations (Pearson):\n")
cm <- cor(sd[,c("abslat","poverty_rate","pct_rural","pct_indigenous","elev_m","hc_density")])
print(round(cm,3))

## standardize
zs <- function(x) as.numeric(scale(x))
sd <- sd %>% mutate(zPov=zs(poverty_rate), zLat=zs(abslat), zRur=zs(pct_rural),
                    zInd=zs(pct_indigenous), zElev=zs(elev_m), zHC=zs(hc_density))

rrline <- function(m, terms){
  ct <- summary(m)$p.table
  do.call(rbind, lapply(terms, function(t){
    b<-ct[t,1]; se<-ct[t,2]
    data.frame(term=t, RR=exp(b), lo=exp(b-1.96*se), hi=exp(b+1.96*se), p=ct[t,4])
  }))
}

## ---- (A) matrix-recipe linear z-models ----
m4 <- gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)), family=nb(), data=sd, method="REML")
m6 <- gam(deaths~zPov+zLat+zRur+zInd+zElev+zHC+offset(log(expected)), family=nb(), data=sd, method="REML")
m5e<- gam(deaths~zPov+zLat+zRur+zInd+zElev+offset(log(expected)), family=nb(), data=sd, method="REML")
m5h<- gam(deaths~zPov+zLat+zRur+zInd+zHC+offset(log(expected)), family=nb(), data=sd, method="REML")

cat("\n=== A. Linear z-models (matrix recipe), RR per +1 SD ===\n")
cat("\n[baseline 4-covariate]\n"); print(rrline(m4, c("zPov","zLat","zRur","zInd")), digits=3)
cat("\n[+ elevation]\n");          print(rrline(m5e, c("zPov","zLat","zRur","zInd","zElev")), digits=3)
cat("\n[+ healthcare density]\n"); print(rrline(m5h, c("zPov","zLat","zRur","zInd","zHC")), digits=3)
cat("\n[+ both]\n");               print(rrline(m6, c("zPov","zLat","zRur","zInd","zElev","zHC")), digits=3)
cat(sprintf("\nAIC: m4=%.1f  m5e=%.1f  m5h=%.1f  m6=%.1f\n", AIC(m4), AIC(m5e), AIC(m5h), AIC(m6)))

## ---- (B) focal GAM (Eq. 4 conventions) with the two extra covariates, linear ----
f0 <- gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+
            s(region_f,bs="re")+offset(log(expected)), family=nb(), data=sd, method="REML")
f2 <- gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+
            zElev+zHC+s(region_f,bs="re")+offset(log(expected)), family=nb(), data=sd, method="REML")
cat("\n=== B. Focal GAM ===\n")
cat("\n[f0 baseline] s-table:\n"); print(summary(f0)$s.table)
cat("\n[f2 + zElev + zHC] s-table:\n"); print(summary(f2)$s.table)
cat("p-table f2:\n"); print(summary(f2)$p.table)
cat(sprintf("dev.expl f0=%.3f f2=%.3f  AIC f0=%.1f f2=%.1f\n",
    summary(f0)$dev.expl, summary(f2)$dev.expl, AIC(f0), AIC(f2)))

## ---- (C) spatial check with extra covariates ----
fS <- gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+
            zElev+zHC+s(region_f,bs="re")+s(lon,lat,k=30)+offset(log(expected)),
          family=nb(), data=sd, method="REML")
cat("\n=== C. Spatial check (+ s(lon,lat,k=30)) with zElev+zHC ===\n")
print(summary(fS)$s.table); print(summary(fS)$p.table)
cc <- concurvity(fS, full=FALSE)$observed
cat("\nConcurvity (observed) of parametric/smooth terms with s(lon,lat):\n")
print(round(cc["s(lon,lat)", ], 3))
print(round(cc[, "s(lon,lat)"], 3))

## ---- save table ----
res <- rbind(cbind(model="4cov",  rrline(m4, c("zPov","zLat","zRur","zInd"))),
             cbind(model="+elev", rrline(m5e, c("zPov","zLat","zRur","zInd","zElev"))),
             cbind(model="+hc",   rrline(m5h, c("zPov","zLat","zRur","zInd","zHC"))),
             cbind(model="+both", rrline(m6, c("zPov","zLat","zRur","zInd","zElev","zHC"))))
write.csv(res, path_tab("measured_mechanisms_models.csv"), row.names=FALSE)
write.csv(sd[,c("com","elev_m","n_estab","n_cosam","mean_pop","hc_density","cosam_density")],
          path_derived("comuna_altitude_facilities.csv"), row.names=FALSE)
cat("\nSaved outputs/tables/measured_mechanisms_models.csv and data/derived/comuna_altitude_facilities.csv\n")
