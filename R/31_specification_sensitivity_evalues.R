#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 31_specification_sensitivity_evalues.R
##
## PAPER RESULTS PRODUCED
##   * Table S14 — all-subsets specification sensitivity of the suicide poverty
##       rate ratio: 16 specifications (every subset of {latitude, rurality,
##       indigeneity}, each with and without s(lon,lat,k=100)); range 1.19-1.24,
##       all p < 1e-15.
##   * Results, "Specification sensitivity" and Limitations — E-values
##       (VanderWeele & Ding 2017): spatially adjusted poverty 1.24 -> E = 1.78
##       (1.63 for the confidence limit); descriptive latitude 1.15 -> E = 1.57
##       (1.46 for the limit).
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
## OUTPUTS  outputs/tables/allsubsets_poverty.csv
##          outputs/tables/evalues.csv
##
## Runs standalone from the derived data; a few minutes (16 GAM fits, 8 with a
## k=100 thin-plate surface).
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# r2d (R2.10) — Specification sensitivity of the suicide poverty association
# + E-values for unmeasured confounding.
#
# (a) All-subsets stability: the poverty rate ratio per +1 SD is re-estimated
#     under every subset of the three non-focal covariates {latitude, rurality,
#     indigeneity} (2^3 = 8 subsets), each fitted WITH and WITHOUT the
#     thin-plate spatial surface s(lon,lat,k=100) (REML) -> 16 specifications.
#     All models: NB GAM, offset(log expected), standardized covariates,
#     same pooled 2002-2023 pipeline as revision1/rc2/spatial_models.R.
#     (The primary spatially adjusted model of the paper = subset {rurality,
#     indigeneity} WITH surface; the descriptive screen = subset {latitude,
#     rurality, indigeneity} WITHOUT surface.)
#
# (b) E-values (VanderWeele & Ding 2017, Ann Intern Med 167:268-274):
#     for a rate ratio RR>1,  E = RR + sqrt(RR*(RR-1));
#     for the CI, apply the same formula to the confidence limit closest to 1
#     (E=1 if the CI crosses 1). The E-value is the minimum strength of
#     association (RR scale) that an unmeasured confounder would need with BOTH
#     the exposure and the outcome, above and beyond the measured covariates,
#     to fully explain away the observed association.
#     Computed for: (i) the spatially adjusted poverty RR (primary model),
#     (ii) the non-spatial descriptive latitude RR.
suppressPackageStartupMessages({library(dplyr); library(mgcv)})
y0 <- 2002; y1 <- 2023
D  <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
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
sd <- cs %>% left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous)) %>%
  mutate(zPov=scale(poverty_rate)[,1], zLat=scale(abslat)[,1],
         zRur=scale(pct_rural)[,1],   zInd=scale(pct_indigenous)[,1]) %>%
  left_join(subset(dcc,cause=="Suicide") %>% transmute(com,td=deaths),by="com") %>%
  left_join(subset(expc,cause=="Suicide") %>% transmute(com,expected),by="com") %>%
  mutate(deaths=ifelse(is.na(td),0,td),
         expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
cat(sprintf("N comunas=%d suicides=%d\n", nrow(sd), sum(sd$deaths)))

others <- c("zLat","zRur","zInd")
subsets <- unlist(lapply(0:3, function(k) combn(others,k,simplify=FALSE)), recursive=FALSE)
res <- do.call(rbind, lapply(subsets, function(ss){
  do.call(rbind, lapply(c(FALSE,TRUE), function(spat){
    rhs <- c("zPov", ss, if(spat) "s(lon,lat,bs='tp',k=100)")
    f <- as.formula(paste("deaths ~", paste(rhs,collapse=" + "), "+ offset(log(expected))"))
    m <- gam(f, family=nb(), method="REML", data=sd)
    ct <- summary(m)$p.table
    data.frame(adjustment = if(length(ss)) paste(sub("^z","",ss),collapse="+") else "(none)",
               surface = spat,
               povRR = exp(ct["zPov",1]),
               lo = exp(ct["zPov",1]-1.96*ct["zPov",2]),
               hi = exp(ct["zPov",1]+1.96*ct["zPov",2]),
               p = ct["zPov",4])
  }))
}))
print(res, digits=4)
write.csv(res, path_tab("allsubsets_poverty.csv"), row.names=FALSE)
cat(sprintf("\npoverty RR range across %d specifications: %.3f - %.3f (all p<%.1e)\n",
            nrow(res), min(res$povRR), max(res$povRR), max(res$p)))

## ---- E-values ------------------------------------------------------------
evalue <- function(rr){ if(rr<1) rr <- 1/rr; rr + sqrt(rr*(rr-1)) }
# (i) primary spatially adjusted poverty RR: subset {Rur,Ind} + surface
pri <- res %>% filter(adjustment=="Rur+Ind", surface==TRUE)
# (ii) descriptive latitude RR from the non-spatial screening model (4 covariates)
mlat <- gam(deaths ~ zPov+zLat+zRur+zInd + offset(log(expected)), family=nb(), data=sd)
ct <- summary(mlat)$p.table
latRR <- exp(ct["zLat",1]); latLO <- exp(ct["zLat",1]-1.96*ct["zLat",2])
ev <- data.frame(
  estimand = c("Poverty RR/SD (spatially adjusted primary model)",
               "Latitude RR/SD (non-spatial descriptive screen)"),
  RR  = c(pri$povRR, latRR),
  ci_near_null = c(pri$lo, latLO),
  E_point = c(evalue(pri$povRR), evalue(latRR)),
  E_ci    = c(evalue(pri$lo),    evalue(latLO)))
print(ev, digits=4)
write.csv(ev, path_tab("evalues.csv"), row.names=FALSE)
cat("written outputs/tables/allsubsets_poverty.csv and evalues.csv\n")
