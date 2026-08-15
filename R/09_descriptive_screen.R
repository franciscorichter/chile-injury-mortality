#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 09_descriptive_screen.R
##
## PAPER RESULTS PRODUCED
##   * Table S3 / Figure S11 — the 28-cell NON-SPATIAL descriptive screen
##     (4 covariates x 7 causes), rate ratio per +1 SD with 95% CI and BH q.
##     Suicide: poverty 1.22 [1.17,1.27], latitude 1.15 [1.11,1.19],
##     rurality 1.01, indigeneity 1.01. Latitude column: drowning 1.52,
##     fire/smoke 1.50, poisoning 1.14, homicide 1.13, transport 1.05,
##     falls 0.99.
##   * Discussion — variance-inflation factors (latitude 1.10, poverty 1.51,
##     rurality 1.43, indigeneity 1.25).
##   * Results / Discussion — poverty-latitude correlation r = -0.09.
##   * Table S2 — the focal suicide mixed model and its identification check
##     (latitude absorbed / poverty survives when s(lon,lat) is added).
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
## OUTPUTS  outputs/tables/matrix_full_2002_2023.csv
##
## This is the canonical non-spatial pipeline that R/10, R/11, R/12, R/13, R/20,
## R/21, R/30, R/31, R/32 and R/40 each reproduce verbatim before adding their
## own layer; it is kept separate so the screen can be checked on its own.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## Non-spatial 28-cell matrix, VIFs, poverty-latitude correlation, focal model
## ==========================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
y0<-2002; y1<-2023
causes <- c("Suicide","Falls","Drowning","Fire","Poisoning","Transport","Homicide")
D<-read.csv(path_derived("deaths_long.csv")); P<-read.csv(path_derived("pop_long.csv"))
cs<-read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov<-read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"]<-"com"
Dw<-D%>%filter(year>=y0,year<=y1); Pw<-P%>%filter(year>=y0,year<=y1)
py<-Pw%>%group_by(com,g)%>%summarise(py=sum(pop),.groups="drop")
Pg<-py%>%group_by(g)%>%summarise(Pg=sum(py),.groups="drop")
dcg<-Dw%>%group_by(com,g,cause)%>%summarise(dn=sum(deaths),.groups="drop")
natr<-dcg%>%group_by(cause,g)%>%summarise(Dn=sum(dn),.groups="drop")%>%left_join(Pg,by="g")%>%mutate(rate=Dn/Pg)
expc<-py%>%left_join(natr,by="g",relationship="many-to-many")%>%mutate(e=py*rate)%>%group_by(cause,com)%>%summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc<-Dw%>%group_by(cause,com)%>%summarise(deaths=sum(deaths),.groups="drop")
base<-cs%>%left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com")%>%mutate(abslat=abs(lat))%>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous))%>%
  mutate(zPov=scale(poverty_rate)[,1],zLat=scale(abslat)[,1],zRur=scale(pct_rural)[,1],zInd=scale(pct_indigenous)[,1],region_f=factor(substr(sprintf("%05d",com),1,2)))
COV<-c("zPov","zLat","zRur","zInd"); LAB<-c("Poverty","Latitude","Rurality","Indigeneity")
rows<-list()
for(t in causes){
 dd<-base%>%left_join(subset(dcc,cause==t)%>%transmute(com,td=deaths),by="com")%>%left_join(subset(expc,cause==t)%>%transmute(com,expected),by="com")%>%
   mutate(deaths=ifelse(is.na(td),0,td),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
 m<-gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),family=nb(),data=dd); ct<-summary(m)$p.table
 for(k in 1:4) rows[[paste(t,k)]]<-data.frame(cause=t,cov=LAB[k],RR=exp(ct[COV[k],1]),p=ct[COV[k],4],
   lo=exp(ct[COV[k],1]-1.96*ct[COV[k],2]),hi=exp(ct[COV[k],1]+1.96*ct[COV[k],2]))
}
M<-bind_rows(rows); M$q<-p.adjust(M$p,"BH")
M$star<-ifelse(M$q<.001,"***",ifelse(M$q<.01,"**",ifelse(M$q<.05,"*","")))
write.csv(M,path_tab("matrix_full_2002_2023.csv"),row.names=FALSE)
cat("=== 28-CELL MATRIX (RR [95% CI] q-stars), pooled 2002-2023 ===\n")
for(t in causes){cat(sprintf("%-10s ",t)); for(k in LAB){r<-M[M$cause==t&M$cov==k,];cat(sprintf("%s %.2f[%.2f,%.2f]%s  ",substr(k,1,3),r$RR,r$lo,r$hi,r$star))}; cat("\n")}
# focal suicide model
sd<-base%>%left_join(subset(dcc,cause=="Suicide")%>%transmute(com,td=deaths),by="com")%>%left_join(subset(expc,cause=="Suicide")%>%transmute(com,expected),by="com")%>%mutate(deaths=ifelse(is.na(td),0,td),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
m0<-gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+offset(log(expected)),family=nb(),data=sd)
mS<-gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+s(lon,lat,k=30)+offset(log(expected)),family=nb(),data=sd)
st0<-summary(m0); stS<-summary(mS)

cat(sprintf("\n=== FOCAL SUICIDE MODEL (pooled 2002-2023, N=%d suicides) ===\n",sum(sd$deaths)))
cat(sprintf("dev=%.1f%% theta=%.1f\n",st0$dev.expl*100,m0$family$getTheta(TRUE)))
cat(sprintf("poverty smooth edf=%.1f p=%.2g | latitude smooth edf=%.1f p=%.2g\n",st0$s.table["s(poverty_rate)","edf"],st0$s.table["s(poverty_rate)","p-value"],st0$s.table["s(abslat)","edf"],st0$s.table["s(abslat)","p-value"]))
cat(sprintf("rurality p=%.2g | indigeneity p=%.2g\n",st0$p.table["pct_rural",4],st0$p.table["pct_indigenous",4]))
cat(sprintf("region random-effect SD (log): %.3f\n", tryCatch(gam.vcomp(m0)["s(region_f)","std.dev"],error=function(e)NA)))
cat(sprintf("+s(lon,lat): latitude edf=%.1f p_spatial=%.3f (ABSORBED) | poverty edf=%.1f p_spatial=%.2g (SURVIVES)\n",
 stS$s.table["s(abslat)","edf"],stS$s.table["s(abslat)","p-value"],stS$s.table["s(poverty_rate)","edf"],stS$s.table["s(poverty_rate)","p-value"]))
# VIF + poverty-lat corr + Moran
X<-base[,c("poverty_rate","abslat","pct_rural","pct_indigenous")];names(X)<-LAB
cat("VIFs: ");for(v in LAB){r2<-summary(lm(X[[v]]~.,data=X[setdiff(LAB,v)]))$r.squared;cat(sprintf("%s %.2f ",v,1/(1-r2)))};cat("\n")
cat(sprintf("poverty-latitude r = %.2f\n",cor(base$poverty_rate,base$abslat)))
co<-as.matrix(base[,c("lon","lat")]);n<-nrow(co);Dm<-as.matrix(dist(co));diag(Dm)<-Inf
W<-t(apply(Dm,1,function(x){w<-rep(0,n);w[order(x)[1:8]]<-1/8;w}));rsd<-residuals(m0,type="deviance");z<-rsd-mean(rsd)
cat(sprintf("residual Moran's I (k=8) = %.3f\n",(n/sum(W))*sum(W*outer(z,z))/sum(z^2)))

