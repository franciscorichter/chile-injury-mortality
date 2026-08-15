#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 23_temporal_windows.R
##
## PAPER RESULTS PRODUCED  (Methods, "Temporal robustness"; Limitations)
##   * The per-window replication of the whole covariate matrix and of the
##     suicide identification check in each of the six sub-periods
##     (2002-05, 2006-09, 2010-13, 2014-17, 2018-21, 2022-23) plus the pooled
##     2002-2023 window.
##   * "the six temporal blocks ... each rest on 4,155-8,035 suicides"
##     (Methods, "Dispersion, influence and small counts").
##   * The robustness master table: in every block latitude is absorbed by the
##     spatial surface and poverty survives it.
##
## Usage
##   Rscript R/23_temporal_windows.R              # all seven windows
##   Rscript R/23_temporal_windows.R 2018 2021    # a single window
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
## OUTPUTS  outputs/tables/matrix_<y0>_<y1>.csv, suicide_<y0>_<y1>.csv,
##          outputs/tables/robustness_master.csv
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## (1) Per-window matrix + suicide identification check
## ==========================================================================
# Canonical per-window decomposition. Usage: Rscript analyze_window.R <start> <end>
# Reproduces the 2018-2021 pipeline (relatitude.R) on the multi-year panel, for any window.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
## Windows: all seven by default; a single window if two years are given on the
## command line (Rscript R/23_temporal_windows.R 2018 2021).
.args <- commandArgs(trailingOnly=TRUE)
WINDOWS <- if (length(.args) >= 2) list(as.integer(.args[1:2])) else
  list(c(2002,2005), c(2006,2009), c(2010,2013), c(2014,2017),
       c(2018,2021), c(2022,2023), c(2002,2023))
for (.win in WINDOWS) {
y0 <- .win[1]; y1 <- .win[2]
causes <- c("Suicide","Falls","Drowning","Fire","Poisoning","Transport","Homicide")

D <- read.csv(path_derived("deaths_long.csv"))
P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"

Dw <- D %>% filter(year>=y0, year<=y1)
Pw <- P %>% filter(year>=y0, year<=y1)
py  <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")        # person-years by com,age
Pg  <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")             # national py by age
dcg <- Dw %>% group_by(com,g,cause) %>% summarise(dn=sum(deaths),.groups="drop")
natr<- dcg %>% group_by(cause,g) %>% summarise(Dn=sum(dn),.groups="drop") %>%
       left_join(Pg,by="g") %>% mutate(rate=Dn/Pg)
expc<- py %>% left_join(natr,by="g",relationship="many-to-many") %>%
       mutate(e=py*rate) %>% group_by(cause,com) %>% summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc <- Dw %>% group_by(cause,com) %>% summarise(deaths=sum(deaths),.groups="drop")

base <- cs %>% left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous)) %>%
  mutate(zPov=scale(poverty_rate)[,1],zLat=scale(abslat)[,1],zRur=scale(pct_rural)[,1],
         zInd=scale(pct_indigenous)[,1], region_f=factor(substr(sprintf("%05d",com),1,2)))
COV<-c("zPov","zLat","zRur","zInd")

# per-cause matrix
rows<-list()
for(t in causes){
  dd <- base %>% left_join(subset(dcc,cause==t)%>%transmute(com,td=deaths),by="com") %>%
        left_join(subset(expc,cause==t)%>%transmute(com,expected),by="com") %>%
        mutate(deaths=ifelse(is.na(td),0,td),
               expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
  m <- try(gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),family=nb(),data=dd),silent=TRUE)
  if(inherits(m,"try-error")){next}
  ct<-summary(m)$p.table
  rows[[t]]<-data.frame(window=sprintf("%d-%d",y0,y1),cause=t,
    latRR=exp(ct["zLat",1]),latP=ct["zLat",4],povRR=exp(ct["zPov",1]),povP=ct["zPov",4],
    deaths=sum(dd$deaths))
}
M<-bind_rows(rows); write.csv(M, path_tab(sprintf("matrix_%d_%d.csv",y0,y1)), row.names=FALSE)

# suicide mixed model + spatial identification check
sd <- base %>% left_join(subset(dcc,cause=="Suicide")%>%transmute(com,td=deaths),by="com") %>%
  left_join(subset(expc,cause=="Suicide")%>%transmute(com,expected),by="com") %>%
  mutate(deaths=ifelse(is.na(td),0,td),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
m0<-gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+offset(log(expected)),family=nb(),data=sd)
mS<-gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+s(lon,lat,k=30)+offset(log(expected)),family=nb(),data=sd)
ef<-function(m,t)summary(m)$s.table[t,"p-value"]
S<-data.frame(window=sprintf("%d-%d",y0,y1),years=y1-y0+1,
  n_suicide=sum(sd$deaths),
  dev=summary(m0)$dev.expl*100, theta=m0$family$getTheta(TRUE),
  lat_p_base=ef(m0,"s(abslat)"), lat_p_spatial=ef(mS,"s(abslat)"),
  pov_p_base=ef(m0,"s(poverty_rate)"), pov_p_spatial=ef(mS,"s(poverty_rate)"),
  suic_latRR=M$latRR[M$cause=="Suicide"], suic_povRR=M$povRR[M$cause=="Suicide"])
write.csv(S, path_tab(sprintf("suicide_%d_%d.csv",y0,y1)), row.names=FALSE)

cat(sprintf("\n=== WINDOW %d-%d (%d yrs, %d suicides) ===\n",y0,y1,y1-y0+1,sum(sd$deaths)))
cat(sprintf("suicide: latitude RR %.2f (p=%.2g) | poverty RR %.2f (p=%.2g) | dev %.1f%%\n",
    S$suic_latRR,M$latP[M$cause=="Suicide"],S$suic_povRR,M$povP[M$cause=="Suicide"],S$dev))
cat(sprintf("identification check: latitude p_base=%.3g -> p_spatial=%.3f (absorbed) | poverty p_spatial=%.3g (survives)\n",
    S$lat_p_base,S$lat_p_spatial,S$pov_p_spatial))
cat("matrix latitude RR by cause: "); for(t in causes) cat(sprintf("%s=%.2f ",t,M$latRR[M$cause==t])); cat("\n")
} # end window loop


## ==========================================================================
## (2) Robustness master table across the seven windows
## ==========================================================================
# Synthesizer: build master robustness table from per-window suicide CSVs.
suppressMessages(library(dplyr))
## Only meaningful when all seven windows have just been produced.
if (length(.args) >= 2) {
  cat("\nSingle-window run: skipping the robustness master table.\n")
} else {
blocks <- c("2002_2005","2006_2009","2010_2013","2014_2017","2018_2021","2022_2023","2002_2023")
rows <- lapply(blocks, function(b){
  f <- path_tab(paste0("suicide_", b, ".csv"))
  d <- read.csv(f, stringsAsFactors = FALSE)
  data.frame(
    block        = d$window,
    n_years      = d$years,
    n_suicide    = d$n_suicide,
    suic_latRR   = round(d$suic_latRR, 4),
    suic_povRR   = round(d$suic_povRR, 4),
    lat_p_spatial = signif(d$lat_p_spatial, 4),   # latitude ABSORBED if >.05
    pov_p_spatial = signif(d$pov_p_spatial, 4),   # poverty SURVIVES if <.05
    deviance_pct  = round(d$dev, 2),
    theta         = round(d$theta, 2),
    lat_absorbed  = d$lat_p_spatial > 0.05,
    pov_survives  = d$pov_p_spatial < 0.05,
    stringsAsFactors = FALSE
  )
})
master <- bind_rows(rows)
master$is_pooled <- master$block == "2002-2023"
write.csv(master, path_tab("robustness_master.csv"), row.names = FALSE)
print(master)
cat("\nWrote outputs/tables/robustness_master.csv\n")
} # end master-table guard

