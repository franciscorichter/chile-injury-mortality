#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 04_documentation_audit.R
##
## PAPER RESULTS PRODUCED  (Methods: "Study units, coverage and exclusions";
## "Age standardization"; "Spatial coordinates"; "Residual spatial
## autocorrelation"; "Dispersion, influence and small counts"; "Small-area rate
## stabilization")
##   * 345 of 346 comunas analysed; the omission is Antartica (12202),
##     2,164 person-years and 3 injury deaths, ~98 inhabitants per year.
##   * 388,700,395 person-years of exposure across the 345 comunas, 2002-2023.
##   * 40,725 suicides in the analysed comunas.
##   * Evidence that DEIS ships retrospectively harmonized comuna codes
##     (Nuble 16xxx present pre-2018; no legacy 84xx codes).
##   * Centroid latitude span 37.3 deg; 67-106 km per degree of longitude across
##     the inhabited range, against 111.3 km per degree of latitude.
##   * Moran's I weight specification: median nearest-neighbour centroid
##     distance, the 0.38 deg distance band, 63 comunas with no band neighbour.
##   * Figure 1 map layer: national reference rate 10.5 per 100,000 per year;
##     stabilized rate range 5.5-19.3, median 12.6; surface k=40, edf 25.5.
##   * Jackknife influence checks for the three rarest causes (drowning
##     1.52 -> 1.59; fire 1.50 -> 1.54 / 1.51; poisoning 1.14 -> 1.13 / 1.14).
##   * Record-level exclusion partition (143,088 deaths in the seven cause
##     groups; 323 lacking age in completed years; 29 unknown residence; 352
##     excluded; 142,733 analysed) — RAW-DATA GATED, part (3).
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates,
##                        comuna_stab_rate}.csv ; chilemapas
##          part (3) additionally needs the raw DEIS CSV in data/raw/
## OUTPUTS  outputs/logs/04_panel_audit.txt
##          outputs/tables/stab_rate_rederived.csv
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## (1) Panel audit: comuna universe, person-years, code harmonization, coordinates, Moran spec, Figure 1 smoothing
## ==========================================================================
# rc5 (MC5) — panel-level documentation audit. READ-ONLY on repo files; all
# outputs go to revision1/rc5/. Answers:
#   (a) which comuna of the official 346 is excluded and why
#   (b) person-year accumulation 2002-2023 (Eq. 2 denominators)
#   (c) panel-side handling of boundary/coding changes + unknown-comuna code
#   (d) Figure 1 smoothing construction (re-derivation, compared to committed CSV)
#   (e) coordinate system: ranges + anisotropy numbers for the degree justification
#   (f) Moran's I spec: weights, distance band value, permutation scheme
suppressPackageStartupMessages({library(dplyr); library(mgcv); library(chilemapas)})
OUT <- DIR_TAB
sink(path_log("04_panel_audit.txt"), split=TRUE)

ct  <- chilemapas::codigos_territoriales
geo <- chilemapas::mapa_comunas
cs  <- read.csv(path_derived("comuna_suicide.csv"))
cov <- read.csv(path_derived("comuna_covariates.csv"), colClasses=c(comuna_code="character"))
D   <- read.csv(path_derived("deaths_long.csv"))
P   <- read.csv(path_derived("pop_long.csv"))

cat("=== (a) Comuna universe ===\n")
cat("official codigos_territoriales:", nrow(ct), " | mapa_comunas geometries:", nrow(geo),
    " | analysis spine (comuna_suicide.csv):", nrow(cs), "\n")
miss <- setdiff(as.integer(ct$codigo_comuna), cs$com)
cat("official-but-not-analysed:", paste(miss, collapse=","), "->",
    ct$nombre_comuna[as.integer(ct$codigo_comuna) %in% miss], "\n")
ant_py <- sum(P$pop[P$com==12202 & P$year>=2002 & P$year<=2023])
ant_d  <- D %>% filter(com==12202, year>=2002, year<=2023) %>% summarise(n=sum(deaths)) %>% pull(n)
cat(sprintf("Antartica (12202): person-years 2002-2023 = %d ; injury-panel deaths = %d\n", ant_py, ant_d))
cat(sprintf("Antartica mean annual population = %.1f\n", ant_py/22))

cat("\n=== (c-panel) Unknown-comuna code in the panel ===\n")
d99 <- D %>% filter(com==99999, year>=2002, year<=2023)
tot <- D %>% filter(year>=2002, year<=2023) %>% summarise(n=sum(deaths)) %>% pull(n)
cat(sprintf("panel deaths with com=99999: %d of %d (%.3f%%)\n", sum(d99$deaths), tot, 100*sum(d99$deaths)/tot))
print(d99 %>% group_by(cause) %>% summarise(deaths=sum(deaths), .groups="drop"))

cat("\n=== (b) Person-years, Eq. 2 denominators ===\n")
P22 <- P %>% filter(year>=2002, year<=2023)
py_model <- P22 %>% filter(com %in% cs$com) %>% summarise(py=sum(pop)) %>% pull(py)
py_all   <- sum(P22$pop)
cat(sprintf("total person-years 2002-2023, 345 analysed comunas: %.0f\n", py_model))
cat(sprintf("total person-years 2002-2023, all 346 comunas:      %.0f\n", py_all))
cat("age groups g:", paste(sort(unique(P22$g)), collapse=","), " (17 five-year groups, 80+ top)\n")
cat(sprintf("mean annual national population (345 comunas): %.0f\n", py_model/22))
su <- D %>% filter(cause=="Suicide", year>=2002, year<=2023, com %in% cs$com) %>% summarise(n=sum(deaths)) %>% pull(n)
cat(sprintf("suicides 2002-2023 in analysed comunas: %d (manuscript: 40725)\n", su))

cat("\n=== (c-panel) 2004-created comunas & Nuble in the harmonised panel ===\n")
new04 <- c(1107, 8112, 8314, 9121)   # Alto Hospicio, Hualpen, Alto Biobio, Cholchol
for(cc in new04){
  py02 <- sum(P$pop[P$com==cc & P$year==2002])
  d0203 <- D %>% filter(com==cc, year %in% 2002:2003) %>% summarise(n=sum(deaths)) %>% pull(n)
  cat(sprintf("com %5d: pop_2002=%7d ; deaths 2002-2003 in panel = %d\n", cc, py02, d0203))
}
nub <- D %>% filter(com %/% 1000 == 16, year %in% 2002:2017) %>% summarise(n=sum(deaths)) %>% pull(n)
cat(sprintf("deaths 2002-2017 already under Nuble 16xxx codes in panel: %d (region created 2018)\n", nub))
cat("pop years for 16xxx codes:", paste(range(P$year[P$com %/% 1000 == 16]), collapse="-"), "\n")

cat("\n=== (e) Coordinate system ===\n")
cat(sprintf("centroid latitude range: %.2f to %.2f (span %.1f deg)\n", max(cs$lat), min(cs$lat), diff(range(cs$lat))))
cat(sprintf("centroid longitude range: %.2f to %.2f (span %.1f deg)\n", min(cs$lon), max(cs$lon), diff(range(cs$lon))))
cat(sprintf("km per deg lon at 17.5S: %.1f ; at 33.5S: %.1f ; at 53S: %.1f (vs 111.3 km/deg lat)\n",
            111.32*cos(17.5*pi/180), 111.32*cos(33.5*pi/180), 111.32*cos(53*pi/180)))

cat("\n=== (f) Moran's I specification (replicating multiyear/moran_manual.R) ===\n")
y0<-2002; y1<-2023
covj <- cov; names(covj)[names(covj)=="comuna_code"]<-"com"; covj$com <- as.integer(covj$com)
Dw<-D%>%filter(year>=y0,year<=y1,cause=="Suicide");Pw<-P%>%filter(year>=y0,year<=y1)
py<-Pw%>%group_by(com,g)%>%summarise(py=sum(pop),.groups="drop")
Pg<-py%>%group_by(g)%>%summarise(Pg=sum(py),.groups="drop")
dcg<-Dw%>%group_by(com,g)%>%summarise(dn=sum(deaths),.groups="drop")
natr<-dcg%>%group_by(g)%>%summarise(Dn=sum(dn),.groups="drop")%>%left_join(Pg,by="g")%>%mutate(rate=Dn/Pg)
expc<-py%>%left_join(natr,by="g")%>%mutate(e=py*rate)%>%group_by(com)%>%summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc<-Dw%>%group_by(com)%>%summarise(deaths=sum(deaths),.groups="drop")
base<-cs[,c("com","lat","lon")]%>%left_join(covj[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com")%>%
  mutate(abslat=abs(lat))%>%filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous))%>%
  mutate(zPov=scale(poverty_rate)[,1],zLat=scale(abslat)[,1],zRur=scale(pct_rural)[,1],zInd=scale(pct_indigenous)[,1])
sdta<-base%>%left_join(dcc,by="com")%>%left_join(expc,by="com")%>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
xy<-as.matrix(sdta[,c("lon","lat")]); n<-nrow(xy)
Dm<-as.matrix(dist(xy))
knnW<-function(k){W<-matrix(0,n,n);for(i in 1:n){o<-order(Dm[i,]);j<-o[2:(k+1)];W[i,j]<-1};W/rowSums(W)}
dbW<-function(thr){W<-(Dm>0&Dm<=thr)*1;rs<-rowSums(W);rs[rs==0]<-1;W/rs}
moran<-function(r,W,nsim=999){rc<-r-mean(r);I<-(n/sum(W))*sum(W*outer(rc,rc))/sum(rc^2)
  set.seed(7);perm<-replicate(nsim,{p<-sample(rc);(n/sum(W))*sum(W*outer(p,p))/sum(p^2)})
  list(I=I,p=(1+sum(perm>=I))/(1+nsim))}
mm<-gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),family=nb(),data=sdta)
r<-residuals(mm,type="deviance")
m0<-gam(deaths~1+offset(log(expected)),family=nb(),data=sdta);r0<-residuals(m0,type="deviance")
cat("n comunas:", n, "\n")
nnd <- apply(Dm+diag(Inf,n),1,min)
thr <- 2*median(nnd)
cat(sprintf("median nearest-neighbour centroid distance = %.3f deg ; distance band threshold (2x median) = %.3f deg (~%.0f km at 35S)\n",
            median(nnd), thr, thr*111.32*mean(c(1,cos(35*pi/180)))))
Wdb <- (Dm>0&Dm<=thr)*1
cat(sprintf("distance-band neighbours per comuna: median %.0f, range %d-%d; %d comunas with zero neighbours\n",
            median(rowSums(Wdb)), min(rowSums(Wdb)), max(rowSums(Wdb)), sum(rowSums(Wdb)==0)))
for(k in c(4,8)){mt<-moran(r,knnW(k));cat(sprintf("matrix-model resid, kNN k=%d (row-std): I=%.3f p=%.3f\n",k,mt$I,mt$p))}
mt<-moran(r,dbW(thr));cat(sprintf("matrix-model resid, dist-band %.3f deg (row-std): I=%.3f p=%.3f\n",thr,mt$I,mt$p))
mt0<-moran(r0,knnW(8));cat(sprintf("baseline (intercept-only) resid, kNN k=8: I=%.3f p=%.3f\n",mt0$I,mt0$p))

cat("\n=== (d) Figure 1 map layer: stabilized rate re-derivation (stabilized_rates.R logic) ===\n")
sdD <- D %>% filter(cause=="Suicide", year>=2002, year<=2023)
dc  <- sdD %>% group_by(com) %>% summarise(deaths=sum(deaths), .groups="drop")
dag <- sdD %>% group_by(g)   %>% summarise(dn=sum(deaths),   .groups="drop")
pca <- P22 %>% group_by(com,g) %>% summarise(py=sum(pop), .groups="drop")
natpop  <- pca %>% group_by(g) %>% summarise(Pp=sum(py), .groups="drop")
natrate <- dag %>% left_join(natpop, by="g") %>% mutate(r=dn/Pp)
expc2 <- pca %>% left_join(natrate, by="g") %>% mutate(e=py*r) %>%
  group_by(com) %>% summarise(expected=sum(e,na.rm=TRUE), py=sum(py), .groups="drop")
df <- cs[,c("com","pop","lat","lon")] %>% left_join(dc,by="com") %>% left_join(expc2,by="com") %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths),
         expected=ifelse(is.na(expected)|expected<=0,1e-3,expected)) %>%
  filter(!is.na(py) & py>0)
Rref <- sum(df$deaths)/sum(df$py)*1e5
m <- gam(deaths ~ s(lon,lat,k=40) + offset(log(expected)), family=nb(), data=df)
df$smr  <- predict(m,type="response")/df$expected
df$rate <- df$smr * Rref
cat(sprintf("national reference rate = %.2f /100k/yr; stabilized rate min %.1f median %.1f max %.1f (n=%d)\n",
            Rref, min(df$rate), median(df$rate), max(df$rate), nrow(df)))
cat(sprintf("smoother: thin-plate s(lon,lat), k=40, NB family, offset log(expected); fitted edf %.1f\n",
            sum(summary(m)$s.table[,"edf"])))
committed <- read.csv(path_derived("comuna_stab_rate.csv"))
cmp <- df %>% select(com, rate) %>% inner_join(committed, by="com", suffix=c("_new","_repo"))
cat(sprintf("max |diff| vs committed comuna_stab_rate.csv = %.6f (n=%d)\n",
            max(abs(cmp$rate_new-cmp$rate_repo)), nrow(cmp)))
write.csv(df[,c("com","rate")], path_tab("stab_rate_rederived.csv"), row.names=FALSE)
sink()
cat("done\n")


## ==========================================================================
## (2) Jackknife influence checks for the three rarest causes
## ==========================================================================
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(mgcv)})
D<-read.csv(path_derived("deaths_long.csv"));P<-read.csv(path_derived("pop_long.csv"))
cs<-read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov<-read.csv(path_derived("comuna_covariates.csv"));names(cov)[names(cov)=="comuna_code"]<-"com"

# code overlap check deaths vs pop, by era
cat("=== Comuna code overlap deaths vs pop ===\n")
for(w in list(c(2002,2005),c(2018,2021),c(2022,2023))){
  dc<-unique(D$com[D$year>=w[1]&D$year<=w[2]]); pc<-unique(P$com[P$year>=w[1]&P$year<=w[2]])
  cat(sprintf("%d-%d: deaths codes=%d pop codes=%d; in deaths not pop=%d; in pop not deaths=%d\n",
    w[1],w[2],length(dc),length(pc),length(setdiff(dc,pc)),length(setdiff(pc,dc))))
}

buildpooled<-function(t){
  Dw<-D%>%filter(year>=2002,year<=2023);Pw<-P%>%filter(year>=2002,year<=2023)
  py<-Pw%>%group_by(com,g)%>%summarise(py=sum(pop),.groups="drop")
  Pg<-py%>%group_by(g)%>%summarise(Pg=sum(py),.groups="drop")
  dcg<-Dw%>%group_by(com,g,cause)%>%summarise(dn=sum(deaths),.groups="drop")
  natr<-dcg%>%group_by(cause,g)%>%summarise(Dn=sum(dn),.groups="drop")%>%left_join(Pg,by="g")%>%mutate(rate=Dn/Pg)
  expc<-py%>%left_join(natr,by="g",relationship="many-to-many")%>%mutate(e=py*rate)%>%group_by(cause,com)%>%summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
  dcc<-Dw%>%group_by(cause,com)%>%summarise(deaths=sum(deaths),.groups="drop")
  base<-cs%>%left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com")%>%
    mutate(abslat=abs(lat))%>%filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous))%>%
    mutate(zPov=scale(poverty_rate)[,1],zLat=scale(abslat)[,1],zRur=scale(pct_rural)[,1],zInd=scale(pct_indigenous)[,1])
  dd<-base%>%left_join(subset(dcc,cause==t)%>%transmute(com,td=deaths),by="com")%>%
    left_join(subset(expc,cause==t)%>%transmute(com,expected),by="com")%>%
    mutate(deaths=ifelse(is.na(td),0,td),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
  dd
}
rr<-function(dd){m<-gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),family=nb(),data=dd);ct<-summary(m)$p.table;c(RR=exp(ct["zLat",1]),p=ct["zLat",4])}

cat("\n=== Pooled 2002-2023 latitude RR + jackknife by southernmost comunas ===\n")
for(t in c("Drowning","Fire","Poisoning")){
  dd<-buildpooled(t); full<-rr(dd)
  # drop the 10 southernmost comunas (highest abslat)
  drop10<-dd%>%arrange(desc(abslat))%>%slice(1:10)%>%pull(com)
  d2<-rr(dd%>%filter(!com%in%drop10))
  # drop top-10 by deaths (most influential)
  dropD<-dd%>%arrange(desc(deaths))%>%slice(1:10)%>%pull(com)
  d3<-rr(dd%>%filter(!com%in%dropD))
  cat(sprintf("%-9s full RR=%.3f p=%.2e | drop 10 southernmost: RR=%.3f p=%.2e | drop 10 deadliest: RR=%.3f p=%.2e\n",
    t,full["RR"],full["p"],d2["RR"],d2["p"],d3["RR"],d3["p"]))
}


## ==========================================================================
## (3) Record-level exclusion partition from the RAW DEIS microdata
## ==========================================================================
if (!have_raw_deis()) {
  message("[04] SKIPPED part (3): the raw DEIS microdata CSV is not in data/raw/. Run R/01_download_raw.R first.")
} else {
suppressPackageStartupMessages({library(data.table)})
d <- fread(DEIS_CSV,
           sep=";", encoding="Latin-1", select=c(1,4,5,6,18),
           col.names=c("ANIO","EDAD_TIPO","EDAD_CANT","COD_COMUNA","DIAG2"),
           colClasses="character", showProgress=FALSE)
d[, year := as.integer(ANIO)]; d <- d[year>=2002 & year<=2023]
d[, `:=`(L=substr(DIAG2,1,1), N=suppressWarnings(as.integer(substr(DIAG2,2,3))))]
d[, cause := fifelse(L=="X" & N>=60 & N<=84, "Suicide",
           fifelse(L=="V", "Transport",
           fifelse(L=="W" & N>=0 & N<=19, "Falls",
           fifelse(L=="W" & N>=65 & N<=74, "Drowning",
           fifelse(L=="X" & N>=40 & N<=49, "Poisoning",
           fifelse(L=="X" & N>=0 & N<=9, "Fire",
           fifelse((L=="X" & N>=85) | (L=="Y" & N<=9), "Homicide", NA_character_)))))))]
e <- d[!is.na(cause)]
e[, `:=`(etipo=as.integer(EDAD_TIPO), com=suppressWarnings(as.integer(COD_COMUNA)))]
agebad <- is.na(e$etipo) | e$etipo!=1
cat("age-bad:", sum(agebad), "\n")
cat("age-ok & com 99999:", e[!agebad & com==99999, .N], "\n")
cat("age-ok & com 12202:", e[!agebad & com==12202, .N], "\n")
cat("age-bad & com 99999:", e[agebad & com==99999, .N], "\n")
cat("age-bad & com 12202:", e[agebad & com==12202, .N], "\n")
cat("age-bad by etipo x cause (top):\n"); print(e[agebad, .N, by=.(etipo,cause)][order(-N)][1:12])
} # end raw-data gate
