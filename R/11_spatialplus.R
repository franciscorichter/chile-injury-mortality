#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 11_spatialplus.R
##
## PAPER RESULTS PRODUCED
##   * Table 2 (tab:diag), Spatial+ block — unadjusted RR 1.22 [1.17,1.27];
##       RR per SD of residualized poverty 1.15 [1.11,1.19];
##       RR per SD of ORIGINAL poverty 1.23 [1.16,1.30];
##       basis sensitivity k = 15-100 -> 1.18-1.23; variant without the outcome
##       surface 1.08 [1.04,1.12].
##   * Methods, "Spatial+ implementation": exposure smooth k=30, edf 24.9,
##       54.7% of poverty variance explained, residual SD 2.93 pp = 67% of 4.35 pp.
##   * Abstract / Results: "1.23 per SD of original poverty".
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
## OUTPUTS  outputs/logs/11_spatialplus_results.txt   (all reported numbers)
##          outputs/tables/spatialplus_k_sensitivity.csv
##
## Runs standalone from the derived data.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# RC3 — Spatial+ documentation & re-standardization (Reviewer 1, MC3).
# Reproduces the published Spatial+ numbers (deep_analysis.R sec. 2), then:
#  (a) documents the spatial basis/k of the exposure regression and outcome model,
#  (b) re-standardizes the residualized poverty and reports RR per 1 SD of the
#      RESIDUAL, the SD of the residual as a fraction of the original poverty SD,
#      and the RR re-expressed per 1 SD of ORIGINAL poverty,
#  (c) runs the FULL Dupont-Wood-Augustin Spatial+ (spatial smooth retained in the
#      outcome model) alongside the published simplified variant,
#  (d) records sensitivity to the basis dimension k (exposure and outcome).
# Data conventions copied verbatim from multiyear/deep_analysis.R (2002-2023 window,
# indirect age standardization to national age-specific rates, NB family).
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
OUT <- path_log("11_spatialplus_results.txt")
say <- function(...) { cat(sprintf(...)); cat(sprintf(...), file=OUT, append=TRUE) }
cat("=== RC3 SPATIAL+ RE-ANALYSIS (2002-2023) ===\n", file=OUT, append=FALSE)

y0<-2002; y1<-2023
D <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon","pop")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"]<-"com"
Dw<-D%>%filter(year>=y0,year<=y1); Pw<-P%>%filter(year>=y0,year<=y1)
py<-Pw%>%group_by(com,g)%>%summarise(py=sum(pop),.groups="drop")
Pg<-py%>%group_by(g)%>%summarise(Pg=sum(py),.groups="drop")
dcg<-Dw%>%group_by(com,g,cause)%>%summarise(dn=sum(deaths),.groups="drop")
natr<-dcg%>%group_by(cause,g)%>%summarise(Dn=sum(dn),.groups="drop")%>%left_join(Pg,by="g")%>%mutate(rate=Dn/Pg)
expc<-py%>%left_join(natr,by="g",relationship="many-to-many")%>%mutate(e=py*rate)%>%
  group_by(cause,com)%>%summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc<-Dw%>%group_by(cause,com)%>%summarise(deaths=sum(deaths),.groups="drop")
base<-cs%>%left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com")%>%
  mutate(abslat=abs(lat))%>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous))%>%
  mutate(region_f=factor(substr(sprintf("%05d",com),1,2)))
sd_<-base%>%left_join(subset(dcc,cause=="Suicide")%>%transmute(com,td=deaths),by="com")%>%
  left_join(subset(expc,cause=="Suicide")%>%transmute(com,expected),by="com")%>%
  mutate(deaths=ifelse(is.na(td),0,td),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
say("N comunas=%d  suicides=%d\n", nrow(sd_), sum(sd_$deaths))

sd_orig_pov <- sd(sd_$poverty_rate)
say("SD(original poverty_rate) = %.4f (percentage points)\n", sd_orig_pov)

## ---- (a) EXPOSURE REGRESSION (documented) --------------------------------
# As in deep_analysis.R: thin-plate regression spline s(lon,lat), k=30, mgcv
# defaults (Gaussian likelihood, GCV smoothness selection), raw geographic
# coordinates (degrees) of the comuna centroid.
K_EXPO <- 30
ge <- gam(poverty_rate ~ s(lon,lat,k=K_EXPO), data=sd_)
rp <- resid(ge)
say("\n-- Exposure regression: poverty_rate ~ s(lon,lat,k=%d), TPRS, GCV --\n", K_EXPO)
say("edf=%.2f  dev.expl=%.1f%%  (spatial surface explains this share of poverty variance)\n",
    summary(ge)$s.table["s(lon,lat)","edf"], summary(ge)$dev.expl*100)
sd_resid <- sd(rp)
say("SD(residualized poverty) = %.4f = %.1f%% of the original SD\n", sd_resid, 100*sd_resid/sd_orig_pov)
gl <- gam(abslat ~ s(lon,lat,k=K_EXPO), data=sd_); rl <- resid(gl)
say("(latitude residual SD = %.4f = %.1f%% of original: absorbed almost entirely, as expected)\n",
    sd(rl), 100*sd(rl)/sd(sd_$abslat))
sd_$pov_r <- rp; sd_$lat_r <- rl

ci <- function(ptab, row) {
  b<-ptab[row,1]; s<-ptab[row,2]
  c(rr=exp(b), lo=exp(b-1.96*s), hi=exp(b+1.96*s), p=ptab[row,4], b=b, se=s) }

## ---- (b) NAIVE model (reproduce published 1.22) --------------------------
mn <- gam(deaths~scale(poverty_rate)+scale(abslat)+pct_rural+pct_indigenous+
          offset(log(expected)),family=nb(),data=sd_)
cn <- ci(summary(mn)$p.table, "scale(poverty_rate)")
say("\n-- Naive linear matrix-style model (no spatial term) --\n")
say("poverty RR per 1 SD ORIGINAL = %.3f [%.3f, %.3f] p=%.2g\n", cn["rr"],cn["lo"],cn["hi"],cn["p"])

## ---- (c) PUBLISHED simplified Spatial+ (residualized covariates, NO smooth in outcome)
mp <- gam(deaths~scale(pov_r)+scale(lat_r)+pct_rural+pct_indigenous+
          offset(log(expected)),family=nb(),data=sd_)
cp <- ci(summary(mp)$p.table, "scale(pov_r)")
say("\n-- Published variant: residualized covariates, outcome WITHOUT s(lon,lat) --\n")
say("poverty RR per 1 SD RESIDUAL = %.3f [%.3f, %.3f] p=%.2g\n", cp["rr"],cp["lo"],cp["hi"],cp["p"])
# re-express per 1 SD of ORIGINAL poverty: beta per unit residual * SD_original
bu <- cp["b"]/sd_resid; seu <- cp["se"]/sd_resid
say("  re-expressed per 1 SD ORIGINAL poverty: RR = %.3f [%.3f, %.3f]\n",
    exp(bu*sd_orig_pov), exp((bu-1.96*seu)*sd_orig_pov), exp((bu+1.96*seu)*sd_orig_pov))

## ---- (d) FULL Spatial+ (Dupont-Wood-Augustin: smooth RETAINED in outcome) --
K_OUT <- 30
mf <- gam(deaths~scale(pov_r)+pct_rural+pct_indigenous+s(lon,lat,k=K_OUT)+
          offset(log(expected)),family=nb(),method="REML",data=sd_)
cf <- ci(summary(mf)$p.table, "scale(pov_r)")
say("\n-- FULL Spatial+ : outcome retains s(lon,lat,k=%d), REML; latitude dropped\n", K_OUT)
say("   (latitude is a coordinate of the retained surface, so it has no separate Spatial+ estimand) --\n")
say("poverty RR per 1 SD RESIDUAL = %.3f [%.3f, %.3f] p=%.2g\n", cf["rr"],cf["lo"],cf["hi"],cf["p"])
buf <- cf["b"]/sd_resid; seuf <- cf["se"]/sd_resid
say("  re-expressed per 1 SD ORIGINAL poverty: RR = %.3f [%.3f, %.3f]\n",
    exp(buf*sd_orig_pov), exp((buf-1.96*seuf)*sd_orig_pov), exp((buf+1.96*seuf)*sd_orig_pov))

## ---- (e) SENSITIVITY TO k -------------------------------------------------
say("\n-- Sensitivity to basis dimension k (same k in exposure and outcome smooth) --\n")
say("%4s %8s %22s %28s %8s\n","k","SDfrac","RR/SD_resid [95%CI]","RR/SD_orig [95%CI]","p")
res <- list()
for (k in c(15,20,30,40,60,100)) {
  rpk <- resid(gam(poverty_rate ~ s(lon,lat,k=k), data=sd_))
  sdk <- sd(rpk); sd_$pov_rk <- rpk
  mk <- gam(deaths~scale(pov_rk)+pct_rural+pct_indigenous+s(lon,lat,k=k)+
            offset(log(expected)),family=nb(),method="REML",data=sd_)
  ck <- ci(summary(mk)$p.table, "scale(pov_rk)")
  buk <- ck["b"]/sdk
  say("%4d %7.1f%% %6.3f [%.3f,%.3f] %10.3f [%.3f,%.3f] %8.2g\n", k, 100*sdk/sd_orig_pov,
      ck["rr"],ck["lo"],ck["hi"],
      exp(buk*sd_orig_pov), exp((ck["b"]-1.96*ck["se"])/sdk*sd_orig_pov), exp((ck["b"]+1.96*ck["se"])/sdk*sd_orig_pov),
      ck["p"])
  res[[as.character(k)]] <- data.frame(k=k, sd_frac=sdk/sd_orig_pov,
    rr_resid=ck["rr"], lo_resid=ck["lo"], hi_resid=ck["hi"], p=ck["p"],
    rr_orig=exp(buk*sd_orig_pov))
}
write.csv(bind_rows(res), path_tab("spatialplus_k_sensitivity.csv"), row.names=FALSE)

## ---- (f) REML vs GCV in the exposure regression (k=30) --------------------
rpR <- resid(gam(poverty_rate ~ s(lon,lat,k=30), method="REML", data=sd_))
say("\nExposure regression REML instead of GCV: SD(resid)=%.4f (%.1f%% of orig); corr with GCV resid=%.4f\n",
    sd(rpR), 100*sd(rpR)/sd_orig_pov, cor(rpR, rp))

say("\n[done]\n")


## ==========================================================================
## Extra Spatial+ sensitivity: alternative smoothness selection and specifications
## ==========================================================================
# RC3 addendum: full Spatial+ with region random effect; and rural/indigenous
# also residualized (all covariates treated symmetrically).
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
OUT <- path_log("11_spatialplus_extra_sensitivity.txt")
say <- function(...) { cat(sprintf(...)); cat(sprintf(...), file=OUT, append=TRUE) }
cat("=== RC3 EXTRA SENSITIVITY ===\n", file=OUT, append=FALSE)

y0<-2002; y1<-2023
D <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon","pop")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"]<-"com"
Dw<-D%>%filter(year>=y0,year<=y1); Pw<-P%>%filter(year>=y0,year<=y1)
py<-Pw%>%group_by(com,g)%>%summarise(py=sum(pop),.groups="drop")
Pg<-py%>%group_by(g)%>%summarise(Pg=sum(py),.groups="drop")
dcg<-Dw%>%group_by(com,g,cause)%>%summarise(dn=sum(deaths),.groups="drop")
natr<-dcg%>%group_by(cause,g)%>%summarise(Dn=sum(dn),.groups="drop")%>%left_join(Pg,by="g")%>%mutate(rate=Dn/Pg)
expc<-py%>%left_join(natr,by="g",relationship="many-to-many")%>%mutate(e=py*rate)%>%
  group_by(cause,com)%>%summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc<-Dw%>%group_by(cause,com)%>%summarise(deaths=sum(deaths),.groups="drop")
base<-cs%>%left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com")%>%
  mutate(abslat=abs(lat))%>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous))%>%
  mutate(region_f=factor(substr(sprintf("%05d",com),1,2)))
sd_<-base%>%left_join(subset(dcc,cause=="Suicide")%>%transmute(com,td=deaths),by="com")%>%
  left_join(subset(expc,cause=="Suicide")%>%transmute(com,expected),by="com")%>%
  mutate(deaths=ifelse(is.na(td),0,td),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))

sd_orig <- sd(sd_$poverty_rate)
sd_$pov_r <- resid(gam(poverty_rate ~ s(lon,lat,k=30), data=sd_))
sdr <- sd(sd_$pov_r)
ci <- function(ptab,row){b<-ptab[row,1];s<-ptab[row,2];c(rr=exp(b),lo=exp(b-1.96*s),hi=exp(b+1.96*s),p=ptab[row,4],b=b,se=s)}

# (i) full Spatial+ + region RE
m1 <- gam(deaths~scale(pov_r)+pct_rural+pct_indigenous+s(region_f,bs="re")+s(lon,lat,k=30)+
          offset(log(expected)),family=nb(),method="REML",data=sd_)
c1 <- ci(summary(m1)$p.table,"scale(pov_r)")
say("full Spatial+ + region RE: RR/SD_resid=%.3f [%.3f,%.3f] p=%.2g | per SD_orig=%.3f\n",
    c1["rr"],c1["lo"],c1["hi"],c1["p"], exp(c1["b"]/sdr*sd_orig))

# (ii) rural & indigenous also residualized
sd_$rur_r <- resid(gam(pct_rural ~ s(lon,lat,k=30), data=sd_))
sd_$ind_r <- resid(gam(pct_indigenous ~ s(lon,lat,k=30), data=sd_))
m2 <- gam(deaths~scale(pov_r)+rur_r+ind_r+s(lon,lat,k=30)+
          offset(log(expected)),family=nb(),method="REML",data=sd_)
c2 <- ci(summary(m2)$p.table,"scale(pov_r)")
say("all covariates residualized:  RR/SD_resid=%.3f [%.3f,%.3f] p=%.2g | per SD_orig=%.3f\n",
    c2["rr"],c2["lo"],c2["hi"],c2["p"], exp(c2["b"]/sdr*sd_orig))
say("[done]\n")

