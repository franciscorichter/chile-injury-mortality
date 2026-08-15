#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 40_undetermined_intent.R
##
## PAPER RESULTS PRODUCED
##   * Table S11 (model rows) and the supplement text on outcome misclassification:
##       reassigning all 115 undetermined-intent deaths (Y10-Y34, Y87.2) to
##       suicide moves the regional gradient from 0.183 to 0.184 per degree
##       south, the comuna latitude RR from 1.1509 to 1.1510 and the poverty RR
##       from 1.2195 to 1.2196.
##   * Methods, "Outcome classification and coding completeness"; Results,
##       "115 deaths vs 40,725 suicides, 0.28 per 100 suicides".
##   * Figure S12 data (rendered by R/50_figures.R).
##
## INPUTS   data/derived/undetermined_comuna_age.csv  (com x age-group counts of
##            undetermined-intent deaths, extracted from the raw DEIS microdata
##            by R/02_build_panel.R; 115 deaths, 113 rows)
##          data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
## OUTPUTS  outputs/tables/undetermined_regional_asr_combined.csv
##          outputs/tables/undetermined_comuna_model_combined.csv
##
## Runs standalone from the derived data.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# MC6 sensitivity analyses: recompute (i) the regional age-standardized suicide
# gradient and (ii) the comuna-level covariate model with suicide + undetermined
# intent (Y10-Y34, Y87.2) combined. Mirrors multiyear/regional_asr_2002_2023.R
# and multiyear/analyze_window.R (2002-2023) exactly, changing only the outcome.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
grp5 <- function(a) pmin(a %/% 5L, 16L)

## undetermined-intent deaths by comuna x age group (from raw extraction)
u <- read.csv(path_derived("undetermined_comuna_age.csv"))   # com, g, ud
cat("undetermined deaths usable:", sum(u$ud), "\n")

D <- read.csv(path_derived("deaths_long.csv")) %>% filter(cause=="Suicide", year>=2002, year<=2023)
P <- read.csv(path_derived("pop_long.csv")) %>% filter(year>=2002, year<=2023)
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"

## suicide-only and combined deaths by com x g
sg <- D %>% group_by(com,g) %>% summarise(sd=sum(deaths),.groups="drop")
cg <- full_join(sg, u, by=c("com","g")) %>%
  mutate(sd=ifelse(is.na(sd),0L,sd), ud=ifelse(is.na(ud),0L,ud), cd=sd+ud)

## ===================== (i) regional ASR, WHO weights ========================
who <- c(8.86,8.69,8.60,8.47,8.22,7.93,7.61,7.15,6.59,6.04,5.37,4.55,3.72,2.96,2.21,1.52,
         0.91+0.44+0.15+0.04+0.005); who <- who/sum(who)
reg <- function(com) com %/% 1000L
pp <- P %>% mutate(reg=reg(com)) %>% group_by(reg,g) %>% summarise(py=sum(pop),.groups="drop")
dd <- cg %>% mutate(reg=reg(com)) %>% group_by(reg,g) %>%
  summarise(suic=sum(sd), comb=sum(cd),.groups="drop")
asr <- expand.grid(reg=1:16, g=0:16) %>% left_join(dd,by=c("reg","g")) %>% left_join(pp,by=c("reg","g")) %>%
  mutate(across(c(suic,comb), ~ifelse(is.na(.),0,.)), w=who[g+1]) %>% group_by(reg) %>%
  summarise(asr_suic=sum(w*suic/py)*1e5, asr_comb=sum(w*comb/py)*1e5,
            n_suic=sum(suic), n_comb=sum(comb),.groups="drop")
rlat <- cs %>% mutate(reg=reg(com)) %>% group_by(reg) %>% summarise(lat=mean(lat),.groups="drop")
asr <- asr %>% left_join(rlat,by="reg") %>% mutate(south=-lat)
m1 <- lm(asr_suic~south, data=asr); m2 <- lm(asr_comb~south, data=asr)
cat(sprintf("\n(i) regional gradient  SUICIDE-ONLY: slope=%.4f ASR/deg south, r=%.4f, p=%.3g\n",
    coef(m1)[2], cor(asr$asr_suic,asr$south), summary(m1)$coefficients[2,4]))
cat(sprintf("(i) regional gradient  COMBINED   : slope=%.4f ASR/deg south, r=%.4f, p=%.3g\n",
    coef(m2)[2], cor(asr$asr_comb,asr$south), summary(m2)$coefficients[2,4]))
cat(sprintf("    max ASR shift in any region: %.4f per 100k (region %d)\n",
    max(asr$asr_comb-asr$asr_suic), asr$reg[which.max(asr$asr_comb-asr$asr_suic)]))
write.csv(asr %>% mutate(across(where(is.numeric), ~round(.,4))),
          path_tab("undetermined_regional_asr_combined.csv"), row.names=FALSE)

## ============== (ii) comuna covariate model, 2002-2023 window ===============
py  <- P %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")
Pg  <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")
base <- cs %>% left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous)) %>%
  mutate(zPov=scale(poverty_rate)[,1],zLat=scale(abslat)[,1],zRur=scale(pct_rural)[,1],
         zInd=scale(pct_indigenous)[,1], region_f=factor(substr(sprintf("%05d",com),1,2)))

fit_one <- function(dcol){
  natr <- cg %>% group_by(g) %>% summarise(Dn=sum(.data[[dcol]]),.groups="drop") %>%
    left_join(Pg,by="g") %>% mutate(rate=Dn/Pg)
  expc <- py %>% left_join(natr,by="g") %>% mutate(e=py*rate) %>%
    group_by(com) %>% summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
  dcc <- cg %>% group_by(com) %>% summarise(deaths=sum(.data[[dcol]]),.groups="drop")
  dd <- base %>% left_join(dcc,by="com") %>% left_join(expc,by="com") %>%
    mutate(deaths=ifelse(is.na(deaths),0,deaths),
           expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
  m <- gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),family=nb(),data=dd)
  ct <- summary(m)$p.table
  ci <- function(t) exp(ct[t,1]+c(-1,1)*1.96*ct[t,2])
  cat(sprintf("  [%s] latRR=%.4f (%.4f-%.4f, p=%.3g)  povRR=%.4f (%.4f-%.4f, p=%.3g)  deaths=%d\n",
    dcol, exp(ct["zLat",1]), ci("zLat")[1], ci("zLat")[2], ct["zLat",4],
    exp(ct["zPov",1]), ci("zPov")[1], ci("zPov")[2], ct["zPov",4], sum(dd$deaths)))
  ## identification check (analyze_window.R lines 52-59)
  m0<-gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+
            offset(log(expected)),family=nb(),data=dd)
  mS<-gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+
            s(lon,lat,k=30)+offset(log(expected)),family=nb(),data=dd)
  ef<-function(m,t)summary(m)$s.table[t,"p-value"]
  cat(sprintf("      identification: lat p_base=%.3g -> p_spatial=%.3f | pov p_base=%.3g -> p_spatial=%.3g\n",
    ef(m0,"s(abslat)"), ef(mS,"s(abslat)"), ef(m0,"s(poverty_rate)"), ef(mS,"s(poverty_rate)")))
  data.frame(outcome=dcol, latRR=exp(ct["zLat",1]), latLo=ci("zLat")[1], latHi=ci("zLat")[2],
    latP=ct["zLat",4], povRR=exp(ct["zPov",1]), povLo=ci("zPov")[1], povHi=ci("zPov")[2],
    povP=ct["zPov",4], deaths=sum(dd$deaths),
    lat_p_spatial=ef(mS,"s(abslat)"), pov_p_spatial=ef(mS,"s(poverty_rate)"))
}
cat("\n(ii) comuna covariate model (2002-2023):\n")
res <- bind_rows(fit_one("sd"), fit_one("cd"))
res$outcome <- c("suicide_only","suicide_plus_undetermined")
write.csv(res, path_tab("undetermined_comuna_model_combined.csv"), row.names=FALSE)
cat("done.\n")
