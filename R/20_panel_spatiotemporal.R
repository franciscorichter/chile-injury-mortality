#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 20_panel_spatiotemporal.R
##
## PAPER RESULTS PRODUCED
##   * Table S13(a) — spatio-temporal panel model comparison (models A-D on the
##       345 x 6 = 2,070 comuna x period array): poverty RR 1.22 [1.17,1.27]
##       non-spatial; 1.23 [1.17,1.29] spatial; AIC 11092.6 / 11092.2 / 11066.1
##       / 11042.2; comuna RE SD 0.21, surface SD 0.06, space-time SD ~0.02.
##   * Table S13(b) — period-specific spatially adjusted poverty RR (1.17-1.32).
##   * Results, "Temporal structure: spatio-temporal panel models"
##       (poverty x period interaction p = 1.1e-6; Delta AIC = 50 for ti()).
##   * Methods, "Design rationale": the sparsity numbers (19% of 7,590
##       comuna-years with zero suicides; 136 of 345 comunas < 2/yr;
##       median 55 suicides per comuna when pooled).
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
## OUTPUTS  outputs/tables/panel_gamm_headline.csv, panel_gamm_periodFE.csv,
##          panel_gamm_povRR_by_period.csv, panel_gamm_LRT.csv,
##          panel_gamm_aic.csv, sparsity_summary.csv
##          outputs/models/panel_gamm_models.rds (large; git-ignored)
##
## Runs standalone from the derived data. SLOW: ~10-20 minutes and several GB of
## RAM (four negative-binomial GAMMs with k=100 surfaces on 2,070 cells).
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# r2c [R2.8 / R2.11] — spatio-temporal sensitivity models on the comuna x period panel.
# Panel: 345 comunas x 6 periods (2,070 rows), same construction as
# multiyear/period_interaction.R (per-period indirect-standardization offset).
# Models (mgcv, NB, ML for likelihood comparisons):
#   A  non-spatial panel GAMM: zLat+zPov+zRur+zInd + period FE + comuna RE
#   B  spatial panel GAMM (primary-spec analogue): zPov+zRur+zInd + s(lon,lat,k=100)
#      + period FE + comuna RE
#   C  = B + poverty x period interaction
#   D  = B + spatio-temporal interaction smooth ti(lon,lat,pidx) — does the spatial
#      surface itself change across periods?
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
out <- DIR_TAB

blocks <- list(c(2002,2005),c(2006,2009),c(2010,2013),c(2014,2017),c(2018,2021),c(2022,2023))

D   <- read.csv(path_derived("deaths_long.csv"))
P   <- read.csv(path_derived("pop_long.csv"))
cs  <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"

base0 <- cs %>% left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous))

mkpanel <- function(b){
  y0<-b[1]; y1<-b[2]
  Dw <- D %>% filter(year>=y0,year<=y1)
  Pw <- P %>% filter(year>=y0,year<=y1)
  py <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")
  Pg <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")
  dcg<- Dw %>% group_by(com,g,cause) %>% summarise(dn=sum(deaths),.groups="drop")
  natr<-dcg %>% filter(cause=="Suicide") %>% group_by(g) %>% summarise(Dn=sum(dn),.groups="drop") %>%
        left_join(Pg,by="g") %>% mutate(rate=Dn/Pg)
  expc<-py %>% left_join(natr,by="g") %>% mutate(e=py*rate) %>%
        group_by(com) %>% summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
  dcc <- Dw %>% filter(cause=="Suicide") %>% group_by(com) %>% summarise(deaths=sum(deaths),.groups="drop")
  base0 %>%
    left_join(dcc,by="com") %>% left_join(expc,by="com") %>%
    mutate(deaths=ifelse(is.na(deaths),0,deaths),
           expected=ifelse(is.na(expected)|expected<=0,1e-4,expected),
           period=sprintf("%d-%d",y0,y1))
}
pan <- bind_rows(lapply(blocks,mkpanel)) %>% mutate(
  zPov=scale(poverty_rate)[,1], zLat=scale(abslat)[,1],
  zRur=scale(pct_rural)[,1],    zInd=scale(pct_indigenous)[,1],
  period=factor(period, levels=sapply(blocks,function(b)sprintf("%d-%d",b[1],b[2]))),
  pidx=as.numeric(period),
  com_f=factor(com))

cat(sprintf("panel rows=%d comunas=%d periods=%d suicides=%d\n",
            nrow(pan), n_distinct(pan$com), n_distinct(pan$period), sum(pan$deaths)))

grab <- function(m, v){ct<-summary(m)$p.table
  if(!v %in% rownames(ct)) return(rep(NA,4))
  c(exp(ct[v,1]), exp(ct[v,1]-1.96*ct[v,2]), exp(ct[v,1]+1.96*ct[v,2]), ct[v,4])}

t0<-Sys.time()
mA <- gam(deaths ~ zLat + zPov + zRur + zInd + period +
            s(com_f,bs="re") + offset(log(expected)),
          family=nb(), data=pan, method="ML")
mB <- gam(deaths ~ zPov + zRur + zInd + period +
            s(lon,lat,bs="tp",k=100) + s(com_f,bs="re") + offset(log(expected)),
          family=nb(), data=pan, method="ML")
mC <- gam(deaths ~ zPov*period + zRur + zInd +
            s(lon,lat,bs="tp",k=100) + s(com_f,bs="re") + offset(log(expected)),
          family=nb(), data=pan, method="ML")
mD <- gam(deaths ~ zPov + zRur + zInd + period +
            s(lon,lat,bs="tp",k=100) +
            ti(lon,lat,pidx,d=c(2,1),bs=c("tp","cr"),k=c(25,4)) +
            s(com_f,bs="re") + offset(log(expected)),
          family=nb(), data=pan, method="ML")
cat(sprintf("fit time: %.1f min; converged A,B,C,D: %s\n",
    as.numeric(difftime(Sys.time(),t0,units="mins")),
    paste(c(mA$converged,mB$converged,mC$converged,mD$converged),collapse=" ")))

## ---- headline coefficients ----
res <- rbind(
  data.frame(model="A nonspatial panel GAMM", term="Latitude", t(grab(mA,"zLat"))),
  data.frame(model="A nonspatial panel GAMM", term="Poverty",  t(grab(mA,"zPov"))),
  data.frame(model="B spatial panel GAMM",    term="Poverty",  t(grab(mB,"zPov"))),
  data.frame(model="B spatial panel GAMM",    term="Rurality", t(grab(mB,"zRur"))),
  data.frame(model="B spatial panel GAMM",    term="Indigeneity", t(grab(mB,"zInd"))),
  data.frame(model="D + ti(lon,lat,period)",  term="Poverty",  t(grab(mD,"zPov"))))
names(res)[3:6] <- c("RR","lo","hi","p")
cat("\n=== Headline RRs (per +1 SD) ===\n"); print(res, digits=4, row.names=FALSE)

## ---- period fixed effects (model B): national level shifts ----
ctB <- summary(mB)$p.table
pfx <- ctB[grepl("^period",rownames(ctB)),,drop=FALSE]
pfe <- data.frame(period=sub("period","",rownames(pfx)),
                  RR=exp(pfx[,1]), lo=exp(pfx[,1]-1.96*pfx[,2]),
                  hi=exp(pfx[,1]+1.96*pfx[,2]), p=pfx[,4])
cat("\n=== Period fixed effects, model B (vs 2002-2005; offset already per-period-standardized) ===\n")
print(pfe, digits=4, row.names=FALSE)

## ---- per-period poverty RR under spatial adjustment + comuna RE (model C) ----
cf <- coef(mC); V <- vcov(mC); levs <- levels(pan$period)
povC <- do.call(rbind, lapply(levs, function(p){
  terms <- "zPov"
  if(p!=levs[1]){
    ix <- names(cf)[grepl("zPov",names(cf),fixed=TRUE) & grepl(p,names(cf),fixed=TRUE) &
                    grepl(":",names(cf),fixed=TRUE)]
    terms <- c(terms, ix)}
  est <- sum(cf[terms]); se <- sqrt(sum(V[terms,terms,drop=FALSE]))
  data.frame(period=p, RR=exp(est), lo=exp(est-1.96*se), hi=exp(est+1.96*se))}))
cat("\n=== Per-period poverty RR, spatially adjusted panel GAMM (model C) ===\n")
print(povC, digits=4, row.names=FALSE)

## ---- LRT / AIC ----
lrt <- function(small,big,label){
  ll_s<-logLik(small); ll_b<-logLik(big)
  dd <- as.numeric(2*(ll_b-ll_s)); ddf <- attr(ll_b,"df")-attr(ll_s,"df")
  data.frame(test=label, chi2=dd, df=ddf, p=pchisq(dd,ddf,lower.tail=FALSE),
             dAIC=AIC(small)-AIC(big))}
LRT <- rbind(lrt(mB,mC,"poverty x period | spatial surface + comuna RE"),
             lrt(mB,mD,"spatio-temporal surface ti(lon,lat,period)"))
cat("\n=== LRTs ===\n"); print(LRT, digits=4, row.names=FALSE)
cat(sprintf("AIC: A=%.1f B=%.1f C=%.1f D=%.1f\n",AIC(mA),AIC(mB),AIC(mC),AIC(mD)))

## ---- variance components & smooth summaries ----
cat("\n=== Model B smooth terms ===\n"); print(summary(mB)$s.table, digits=4)
cat("\n=== Model D smooth terms ===\n"); print(summary(mD)$s.table, digits=4)
vc <- function(m,l){v<-tryCatch(gam.vcomp(m),error=function(e)NULL)
  if(!is.null(v)){cat(sprintf("\nvariance components (%s):\n",l)); print(v)}}
vc(mB,"model B"); vc(mD,"model D")
cat(sprintf("\ntheta (NB): A=%.2f B=%.2f C=%.2f D=%.2f\n",
    mA$family$getTheta(TRUE),mB$family$getTheta(TRUE),
    mC$family$getTheta(TRUE),mD$family$getTheta(TRUE)))

## ---- save ----
write.csv(res,  file.path(out,"panel_gamm_headline.csv"), row.names=FALSE)
write.csv(pfe,  file.path(out,"panel_gamm_periodFE.csv"), row.names=FALSE)
write.csv(povC, file.path(out,"panel_gamm_povRR_by_period.csv"), row.names=FALSE)
write.csv(LRT,  file.path(out,"panel_gamm_LRT.csv"), row.names=FALSE)
aics <- data.frame(model=c("A","B","C","D"),
                   AIC=c(AIC(mA),AIC(mB),AIC(mC),AIC(mD)),
                   logLik=c(logLik(mA),logLik(mB),logLik(mC),logLik(mD)),
                   edf_total=c(sum(mA$edf),sum(mB$edf),sum(mC$edf),sum(mD$edf)),
                   theta=c(mA$family$getTheta(TRUE),mB$family$getTheta(TRUE),
                           mC$family$getTheta(TRUE),mD$family$getTheta(TRUE)))
write.csv(aics, file.path(out,"panel_gamm_aic.csv"), row.names=FALSE)
dir.create(file.path(DIR_OUT,"models"), showWarnings=FALSE, recursive=TRUE)
saveRDS(list(mA=mA,mB=mB,mC=mC,mD=mD), file.path(DIR_OUT,"models","panel_gamm_models.rds"))
cat("\nwrote panel_gamm_{headline,periodFE,povRR_by_period,LRT,aic}.csv + models.rds\n")


## ==========================================================================
## Sparsity of the annual comuna panel (Methods, 'Design rationale')
## ==========================================================================
# r2c [R2.4] — quantify comuna x YEAR sparsity of suicide counts, to motivate the
# pooled 2002-2023 cross-section as the primary specification.
suppressPackageStartupMessages({library(dplyr); library(tidyr)})
D  <- read.csv(path_derived("deaths_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))   # the 345 analysis comunas
coms <- sort(unique(cs$com)); yrs <- 2002:2023

cy <- D %>% filter(cause=="Suicide", com %in% coms, year %in% yrs) %>%
  group_by(com, year) %>% summarise(d=sum(deaths), .groups="drop") %>%
  complete(com=coms, year=yrs, fill=list(d=0))

stopifnot(nrow(cy)==345*22, sum(cy$d)==40725)

tot <- cy %>% group_by(com) %>% summarise(total=sum(d), meanyr=total/22, .groups="drop")

s <- list(
  n_comuna_years            = nrow(cy),
  share_cy_zero             = mean(cy$d==0),
  share_cy_lt2              = mean(cy$d<2),
  share_cy_le2              = mean(cy$d<=2),
  median_annual_count       = median(cy$d),
  share_comunas_mean_lt1    = mean(tot$meanyr<1),
  share_comunas_mean_lt2    = mean(tot$meanyr<2),
  share_comunas_mean_lt5    = mean(tot$meanyr<5),
  n_comunas_mean_lt2        = sum(tot$meanyr<2),
  n_comunas_mean_lt1        = sum(tot$meanyr<1),
  median_pooled_total       = median(tot$total),
  min_pooled_total          = min(tot$total),
  n_comunas_pooled_zero     = sum(tot$total==0),
  n_comunas_pooled_lt10     = sum(tot$total<10)
)
out <- data.frame(stat=names(s), value=unlist(s))
print(out, row.names=FALSE, digits=4)
write.csv(out, path_tab("sparsity_summary.csv"), row.names=FALSE)

# distribution of annual comuna counts
cat("\nDistribution of annual comuna suicide counts:\n")
print(quantile(cy$d, c(.1,.25,.5,.75,.9,.95,.99,1)))
cat("\nDistribution of pooled 22-yr comuna totals:\n")
print(quantile(tot$total, c(.1,.25,.5,.75,.9,.95,.99,1)))
cat("\nwrote outputs/tables/sparsity_summary.csv\n")

