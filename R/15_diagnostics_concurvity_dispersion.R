#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 15_diagnostics_concurvity_dispersion.R
##
## PAPER RESULTS PRODUCED  (Table 2, tab:diag, and the sentences that quote it)
##   * Concurvity with s(lon,lat), observed: poverty smooth 0.03, latitude
##     smooth 0.98 (Results, "An identification check"; Figure 3 caption).
##   * Dispersion, Poisson vs negative binomial: Delta AIC (Poisson - NB) = 825;
##     Poisson Pearson dispersion 5.15 (Methods, "Dispersion, influence and
##     small counts").
##   * Basis-adequacy sweep of the suicide identification check, k = 15-100
##     (Methods, "Basis-dimension and coordinate sensitivity": p < .001
##     throughout).
##   * The corrected Moran's I on the non-spatial matrix model with the three
##     weight definitions, and the covariate-free baseline I = 0.45.
##   * Table 2's "focal model (+region+smooth)" residual Moran's I — computed
##     on the focal suicide model carrying BOTH the region random effect and
##     s(lon,lat), on the paper's k=8 weights with a 999-permutation null.
##   * The simplified Spatial+ variant and the MAUP three-scale point estimates
##     (superseded, with confidence intervals, by R/11 and R/30 respectively;
##     retained here because this is the script the published Table 2 was read
##     from).
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
## OUTPUTS  outputs/logs/15_deep_diagnostics.txt
##
## Runs standalone from the derived data; a few minutes.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## Concurvity, Spatial+, dispersion, basis adequacy, Moran's I, MAUP
## ==========================================================================
# Deep-review analyses for the Chile injury paper (read-only on repo data).
# Reproduces the focal/spatial models from multiyear/analyze_window.R (2002-2023),
# then adds: (1) concurvity, (2) Spatial+, (3) dispersion test, (4) basis adequacy,
# (5) corrected Moran's I on the non-spatial matrix model + neighbor sensitivity,
# (6) MAUP multi-scale (comuna/province/region).
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
OUT <- path_log("15_deep_diagnostics.txt")
say <- function(...) { cat(sprintf(...)); cat(sprintf(...), file=OUT, append=TRUE) }
cat("=== DEEP ANALYSIS (2002-2023) ===\n", file=OUT, append=FALSE)

y0<-2002; y1<-2023
causes <- c("Suicide","Falls","Drowning","Fire","Poisoning","Transport","Homicide")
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
  mutate(zPov=scale(poverty_rate)[,1],zLat=scale(abslat)[,1],zRur=scale(pct_rural)[,1],
         zInd=scale(pct_indigenous)[,1], region_f=factor(substr(sprintf("%05d",com),1,2)))
sd<-base%>%left_join(subset(dcc,cause=="Suicide")%>%transmute(com,td=deaths),by="com")%>%
  left_join(subset(expc,cause=="Suicide")%>%transmute(com,expected),by="com")%>%
  mutate(deaths=ifelse(is.na(td),0,td),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
say("N comunas=%d  suicides=%d\n", nrow(sd), sum(sd$deaths))

m0<-gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+offset(log(expected)),family=nb(),method="REML",data=sd)
mS<-gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+s(lon,lat,k=30)+offset(log(expected)),family=nb(),method="REML",data=sd)
say("\n-- reproduce published --\n")
say("theta=%.1f dev=%.1f%% | lat p base=%.3g spatial=%.3f | pov p base=%.3g spatial=%.3g\n",
    m0$family$getTheta(TRUE), summary(m0)$dev.expl*100,
    summary(m0)$s.table["s(abslat)","p-value"], summary(mS)$s.table["s(abslat)","p-value"],
    summary(m0)$s.table["s(poverty_rate)","p-value"], summary(mS)$s.table["s(poverty_rate)","p-value"])

## (1) CONCURVITY ---------------------------------------------------------
say("\n=== (1) CONCURVITY of mS (worst/observed/estimate per term) ===\n")
cc<-tryCatch({ w<-concurvity(mS,full=FALSE)$worst; o<-concurvity(mS,full=FALSE)$observed; e<-concurvity(mS,full=FALSE)$estimate
  fw<-concurvity(mS,full=TRUE)
  list(w=w,o=o,e=e,fw=fw)},error=function(e){say("concurvity error: %s\n",conditionMessage(e));NULL})
if(!is.null(cc)){
  say("full=TRUE (each term vs rest): %s\n", paste(sprintf("%s=%.2f",names(cc$fw),cc$fw),collapse="  "))
  trg<-c("s(poverty_rate)","s(abslat)","s(lon,lat)")
  for(t in trg) if(t %in% rownames(cc$w))
    say("  %-16s worst=%.2f observed=%.2f estimate=%.2f\n", t, cc$w[t,"s(lon,lat)"], cc$o[t,"s(lon,lat)"], cc$e[t,"s(lon,lat)"])
  say("  (values are concurvity of the ROW term with s(lon,lat); 1=fully confounded)\n")
}

## (2) SPATIAL+ (Dupont/Wood/Augustin 2022) --------------------------------
say("\n=== (2) SPATIAL+ : residualize covariates on s(lon,lat), refit ===\n")
sp<-tryCatch({
  rp<-resid(gam(poverty_rate~s(lon,lat,k=30),data=sd))
  rl<-resid(gam(abslat~s(lon,lat,k=30),data=sd))
  sd2<-sd; sd2$pov_r<-rp; sd2$lat_r<-rl
  # naive linear matrix-style (for an interpretable RR per SD)
  mn<-gam(deaths~scale(poverty_rate)+scale(abslat)+pct_rural+pct_indigenous+offset(log(expected)),family=nb(),data=sd)
  # spatial+ : covariate replaced by its spatial residual
  mp<-gam(deaths~scale(pov_r)+scale(lat_r)+pct_rural+pct_indigenous+offset(log(expected)),family=nb(),data=sd2)
  cn<-summary(mn)$p.table; cp<-summary(mp)$p.table
  say("naive   : poverty RR/SD=%.3f (p=%.2g) | latitude RR/SD=%.3f (p=%.2g)\n",
      exp(cn["scale(poverty_rate)",1]),cn["scale(poverty_rate)",4],exp(cn["scale(abslat)",1]),cn["scale(abslat)",4])
  say("spatial+: poverty RR/SD=%.3f (p=%.2g) | latitude RR/SD=%.3f (p=%.2g)\n",
      exp(cp["scale(pov_r)",1]),cp["scale(pov_r)",4],exp(cp["scale(lat_r)",1]),cp["scale(lat_r)",4])
  # 95% CI for spatial+ poverty
  b<-cp["scale(pov_r)",1]; s<-cp["scale(pov_r)",2]
  say("spatial+ poverty 95%% CI: %.3f-%.3f\n", exp(b-1.96*s), exp(b+1.96*s))
  TRUE},error=function(e){say("spatial+ error: %s\n",conditionMessage(e));NULL})

## (3) DISPERSION: Poisson vs NB -------------------------------------------
say("\n=== (3) DISPERSION (Poisson vs NB), focal suicide ===\n")
tryCatch({
  mp<-gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+offset(log(expected)),family=poisson(),method="REML",data=sd)
  say("AIC Poisson=%.1f  AIC NB=%.1f  dAIC(P-NB)=%.1f  | NB theta=%.1f\n",
      AIC(mp),AIC(m0),AIC(mp)-AIC(m0), m0$family$getTheta(TRUE))
  pr<-sum(residuals(mp,type="pearson")^2)/mp$df.residual
  say("Poisson Pearson dispersion=%.2f (>>1 => overdispersion => NB justified)\n", pr)
},error=function(e)say("dispersion error: %s\n",conditionMessage(e)))
# per-cause theta
say("per-cause NB theta: ")
for(t in causes){ dd<-base%>%left_join(subset(dcc,cause==t)%>%transmute(com,td=deaths),by="com")%>%
  left_join(subset(expc,cause==t)%>%transmute(com,expected),by="com")%>%
  mutate(deaths=ifelse(is.na(td),0,td),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
  mm<-try(gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),family=nb(),data=dd),silent=TRUE)
  if(!inherits(mm,"try-error")) say("%s=%.1f ",t,mm$family$getTheta(TRUE)) }
say("\n")

## (4) BASIS ADEQUACY (k-index / edf) --------------------------------------
say("\n=== (4) BASIS ADEQUACY of mS (gam.check k-index) ===\n")
tryCatch({ kc<-k.check(mS); for(i in 1:nrow(kc)) say("  %-16s k'=%.0f edf=%.2f k-index=%.2f p=%.2f\n",
   rownames(kc)[i],kc[i,"k'"],kc[i,"edf"],kc[i,"k-index"],kc[i,"p-value"]) },
   error=function(e)say("k.check error: %s\n",conditionMessage(e)))

## (5) MORAN'S I on NON-SPATIAL matrix model + neighbor sensitivity --------
say("\n=== (5) MORAN'S I on suicide matrix model (no spatial term/no region RE) ===\n")
tryCatch({
  suppressPackageStartupMessages(library(spdep))
  mm<-gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),family=nb(),data=sd)
  r<-residuals(mm,type="deviance"); xy<-as.matrix(sd[,c("lon","lat")])
  for(kk in c(4,8)){ nb<-knn2nb(knearneigh(xy,k=kk)); lw<-nb2listw(nb,style="W")
    mt<-moran.mc(r,lw,nsim=999)
    say("  kNN k=%d : Moran I=%.3f  perm p=%.3f\n", kk, mt$statistic, mt$p.value) }
  # distance band (median NN distance -> ~2x)
  d1<-nbdists(knn2nb(knearneigh(xy,k=1)),xy); thr<-quantile(unlist(d1),0.9)*2
  nb<-dnearneigh(xy,0,thr); if(!any(card(nb)==0)){ lw<-nb2listw(nb,style="W")
    mt<-moran.mc(r,lw,nsim=999); say("  dist-band(%.2f deg): Moran I=%.3f perm p=%.3f\n",thr,mt$statistic,mt$p.value)
  } else say("  dist-band skipped (empty neighbors)\n")
  # baseline (no covariates) for contrast
  m_raw<-gam(deaths~1+offset(log(expected)),family=nb(),data=sd); rr<-residuals(m_raw,type="deviance")
  nb<-knn2nb(knearneigh(xy,k=8)); lw<-nb2listw(nb,style="W"); mt<-moran.mc(rr,lw,nsim=999)
  say("  baseline SMR (no covariates) k=8: Moran I=%.3f perm p=%.3f  [shows raw autocorrelation]\n",mt$statistic,mt$p.value)

  ## FOCAL suicide model, the row Table 2 reports as "focal model
  ## (+region+smooth)". m0 carries the region random effect only; mS adds the
  ## thin-plate surface. Same k=8 row-standardized weights and 999-permutation
  ## null as every other Moran's I in the paper.
  lw8 <- nb2listw(knn2nb(knearneigh(xy,k=8)), style="W")
  mt0 <- moran.mc(residuals(m0,type="deviance"), lw8, nsim=999)
  mtS <- moran.mc(residuals(mS,type="deviance"), lw8, nsim=999)
  say("  focal model (+region RE, no smooth)   k=8: Moran I=%.3f perm p=%.3f\n", mt0$statistic, mt0$p.value)
  say("  focal model (+region RE +s(lon,lat))  k=8: Moran I=%.3f perm p=%.3f   <- Table 2 row\n", mtS$statistic, mtS$p.value)
},error=function(e)say("moran error: %s\n",conditionMessage(e)))

## (6) MAUP multi-scale (comuna / province / region) -----------------------
say("\n=== (6) MAUP: suicide poverty/latitude RR per SD at 3 scales ===\n")
tryCatch({
  agg<-function(level){ # level=5 comuna,3 province,2 region (digits of code)
    key<-substr(sprintf("%05d",sd$com),1,level)
    g<-sd%>%mutate(k=key)%>%group_by(k)%>%
      summarise(deaths=sum(deaths),expected=sum(expected),
        poverty_rate=weighted.mean(poverty_rate,pop),abslat=weighted.mean(abslat,pop),
        pct_rural=weighted.mean(pct_rural,pop),pct_indigenous=weighted.mean(pct_indigenous,pop),.groups="drop")%>%
      mutate(expected=ifelse(expected<=0,1e-4,expected))
    m<-gam(deaths~scale(poverty_rate)+scale(abslat)+scale(pct_rural)+scale(pct_indigenous)+offset(log(expected)),family=nb(),data=g)
    ct<-summary(m)$p.table; c(n=nrow(g),povRR=exp(ct["scale(poverty_rate)",1]),povP=ct["scale(poverty_rate)",4],
      latRR=exp(ct["scale(abslat)",1]),latP=ct["scale(abslat)",4]) }
  for(lv in c(5,3,2)){ a<-agg(lv); nm<-c(`5`="comuna",`3`="province",`2`="region")[as.character(lv)]
    say("  %-9s n=%-3.0f  povRR/SD=%.3f (p=%.2g)  latRR/SD=%.3f (p=%.2g)\n",nm,a["n"],a["povRR"],a["povP"],a["latRR"],a["latP"]) }
},error=function(e)say("MAUP error: %s\n",conditionMessage(e)))

say("\n[done]\n")

