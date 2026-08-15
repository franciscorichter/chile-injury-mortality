#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 10_primary_spatial_models.R
##
## PAPER RESULTS PRODUCED
##   * Table 1  (tab:spatmatrix) — spatially adjusted RR per +1 SD, 95% CI, p, BH q,
##                                  for 3 social covariates x 7 injury causes
##   * Figure 4 (fig:matrix)      — data layer (rendered by R/50_figures.R)
##   * Table S3                   — non-spatial descriptive screen, 28 cells
##   * Figure S11                 — data layer of the non-spatial matrix
##   * Table S5                   — per-cause diagnostics (theta, dev.expl, surface edf,
##                                  residual Moran's I before/after adjustment)
##   * Table S6                   — basis-dimension (k = 25/50/100) and projected-
##                                  coordinate sensitivity
##   * Table 2  (tab:diag)        — the Moran's I rows (non-spatial screen k=8/k=4/band;
##                                  primary spatial models per cause)
##   * In-text: suicide poverty RR 1.24 (1.18-1.30); drowning 1.05 (0.96-1.14);
##              homicide rurality 0.77 (0.70-0.83); all matrix cells.
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
##          comuna geometries from the chilemapas R package (EPSG:4674)
## OUTPUTS  outputs/tables/spatial_matrix_primary.csv
##          outputs/tables/spatial_matrix_4cov_variant.csv
##          outputs/tables/nonspatial_matrix_reproduction.csv
##          outputs/tables/spatial_diagnostics.csv
##          outputs/tables/k_sensitivity_poverty.csv
##          outputs/tables/projection_sensitivity.csv
##          outputs/tables/centroid_check.csv
##
## Runs standalone from the derived data; the 829 MB raw microdata are NOT needed.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# rc2 / MC2 — Spatially adjusted PRIMARY models for all 7 injury causes.
#
# Reproduces the canonical matrix pipeline (multiyear/rebuild_numbers.R: pooled
# 2002-2023 comuna death counts, expected counts by indirect age standardization,
# NB models on standardized covariates) and then fits, for EACH cause, a
# spatially adjusted negative-binomial GAM:
#
#   PRIMARY  : deaths ~ zPov + zRur + zInd + s(lon,lat,bs="tp",k=100)
#              + offset(log expected), family nb(), method REML
#              (latitude is NOT entered as a linear term: it is a coordinate of
#               the surface, which absorbs it by construction; MC4)
#   VARIANT  : + zLat (4-covariate variant, shows the structural concurvity)
#
# Coordinates: comuna centroids from chilemapas (geometry EPSG:4674, SIRGAS 2000
# geographic). Centroids computed on the PROJECTED geometry (EPSG:32719, UTM 19S)
# and transformed back to lon/lat degrees for the primary smooth; a full
# sensitivity refit uses the projected x,y in km directly.
#
# Diagnostics per cause: RR/SD + 95% CI + p for each covariate, BH q across all
# cause x covariate tests, smooth EDF, spatial-term p, theta, deviance explained,
# residual Moran's I BEFORE (non-spatial 4-covariate matrix model, deviance
# residuals) vs AFTER (primary spatial model) on k=8 nearest-neighbour
# row-standardized weights with a 999-permutation null (seed 7), plus a
# distance-band (2 x median NN distance, row-standardized) sensitivity —
# the same weight specifications as multiyear/moran_manual.R.
# Sensitivity: basis dimension k = 25 / 50 / 100.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv); library(sf); library(chilemapas)})
out  <- DIR_TAB
y0 <- 2002; y1 <- 2023
causes <- c("Suicide","Falls","Drowning","Fire","Poisoning","Transport","Homicide")

## ---- 1. canonical matrix pipeline (identical to multiyear/rebuild_numbers.R) ----
D  <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov<- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"
Dw <- D %>% filter(year>=y0, year<=y1); Pw <- P %>% filter(year>=y0, year<=y1)
py  <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")
Pg  <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")
dcg <- Dw %>% group_by(com,g,cause) %>% summarise(dn=sum(deaths),.groups="drop")
natr<- dcg %>% group_by(cause,g) %>% summarise(Dn=sum(dn),.groups="drop") %>% left_join(Pg,by="g") %>% mutate(rate=Dn/Pg)
expc<- py %>% left_join(natr,by="g",relationship="many-to-many") %>% mutate(e=py*rate) %>%
       group_by(cause,com) %>% summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc <- Dw %>% group_by(cause,com) %>% summarise(deaths=sum(deaths),.groups="drop")

## ---- 2. comuna centroids from chilemapas, projected then back-transformed ----
geo <- sf::st_as_sf(chilemapas::mapa_comunas)                 # EPSG:4674 (SIRGAS 2000, geographic)
geo$com <- as.integer(geo$codigo_comuna)
gp  <- sf::st_transform(geo, 32719)                           # UTM 19S, metres
ctp <- sf::st_centroid(sf::st_geometry(gp))                   # centroid on projected geometry
xy_p <- sf::st_coordinates(ctp)/1000                          # km
ctg <- sf::st_coordinates(sf::st_transform(ctp, 4674))        # back to lon/lat degrees
cen <- data.frame(com=geo$com, lon_ch=ctg[,1], lat_ch=ctg[,2], x_km=xy_p[,1], y_km=xy_p[,2])

base <- cs %>% left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous)) %>%
  mutate(zPov=scale(poverty_rate)[,1], zLat=scale(abslat)[,1],
         zRur=scale(pct_rural)[,1],   zInd=scale(pct_indigenous)[,1]) %>%
  left_join(cen, by="com")
stopifnot(!any(is.na(base$x_km)))
cat(sprintf("N comunas in model = %d\n", nrow(base)))
cat(sprintf("centroid check vs comuna_suicide.csv: max |dlat| = %.4f deg, max |dlon| = %.4f deg\n",
            max(abs(base$lat-base$lat_ch)), max(abs(base$lon-base$lon_ch))))
write.csv(base %>% select(com, lat, lon, lat_ch, lon_ch, x_km, y_km),
          file.path(out,"centroid_check.csv"), row.names=FALSE)
# use the projected-then-backtransformed chilemapas centroids as the canonical coordinates
base$LON <- base$lon_ch; base$LAT <- base$lat_ch

## ---- 3. Moran machinery (same weight specs as multiyear/moran_manual.R) ----
xy <- as.matrix(base[,c("LON","LAT")]); n <- nrow(xy)
Dm <- as.matrix(dist(xy))
knnW <- function(k){W<-matrix(0,n,n); for(i in 1:n){o<-order(Dm[i,]); W[i,o[2:(k+1)]]<-1}; W/rowSums(W)}
dbW  <- function(thr){W<-(Dm>0&Dm<=thr)*1; rs<-rowSums(W); rs[rs==0]<-1; W/rs}
W8   <- knnW(8)
thr  <- 2*median(apply(Dm+diag(Inf,n),1,min))
Wdb  <- dbW(thr)
moran <- function(r, W, nsim=999){rc<-r-mean(r); I<-(n/sum(W))*sum(W*outer(rc,rc))/sum(rc^2)
  set.seed(7); perm<-replicate(nsim,{p<-sample(rc);(n/sum(W))*sum(W*outer(p,p))/sum(p^2)})
  list(I=I, p=(1+sum(perm>=I))/(1+nsim))}
cat(sprintf("distance-band threshold = %.3f degrees (2 x median NN distance)\n", thr))

## ---- 4. per-cause fits ----
mkdat <- function(t) base %>%
  left_join(subset(dcc,cause==t)%>%transmute(com,td=deaths),by="com") %>%
  left_join(subset(expc,cause==t)%>%transmute(com,expected),by="com") %>%
  mutate(deaths=ifelse(is.na(td),0,td),
         expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
grab <- function(m, v){ct<-summary(m)$p.table
  if(!v %in% rownames(ct)) return(c(NA,NA,NA,NA))
  c(exp(ct[v,1]), exp(ct[v,1]-1.96*ct[v,2]), exp(ct[v,1]+1.96*ct[v,2]), ct[v,4])}

LAB3 <- c(zPov="Poverty", zRur="Rurality", zInd="Indigeneity")
LAB4 <- c(zPov="Poverty", zLat="Latitude", zRur="Rurality", zInd="Indigeneity")
prim <- list(); var4 <- list(); diag <- list(); ksen <- list(); proj <- list(); nsl <- list()
for(t in causes){
  dd <- mkdat(t)
  ## BEFORE: non-spatial 4-covariate matrix model (rebuild_numbers.R spec)
  m_ns <- gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)), family=nb(), data=dd)
  for(v in names(LAB4)){g<-grab(m_ns,v)
    nsl[[paste(t,v)]] <- data.frame(cause=t,cov=LAB4[v],RR=g[1],lo=g[2],hi=g[3],p=g[4])}
  ## PRIMARY: 3 social covariates + spatial surface (lon/lat degrees, tp, k=100)
  m_sp <- gam(deaths~zPov+zRur+zInd+s(LON,LAT,bs="tp",k=100)+offset(log(expected)),
              family=nb(), data=dd, method="REML")
  ss <- summary(m_sp)
  for(v in names(LAB3)){g<-grab(m_sp,v)
    prim[[paste(t,v)]] <- data.frame(cause=t,cov=LAB3[v],RR=g[1],lo=g[2],hi=g[3],p=g[4])}
  ## VARIANT: + zLat (structural concurvity demonstration)
  m_s4 <- gam(deaths~zPov+zLat+zRur+zInd+s(LON,LAT,bs="tp",k=100)+offset(log(expected)),
              family=nb(), data=dd, method="REML")
  for(v in names(LAB4)){g<-grab(m_s4,v)
    var4[[paste(t,v)]] <- data.frame(cause=t,cov=LAB4[v],RR=g[1],lo=g[2],hi=g[3],p=g[4])}
  ## PROJECTED-COORDINATE sensitivity (EPSG:32719, km)
  m_pj <- gam(deaths~zPov+zRur+zInd+s(x_km,y_km,bs="tp",k=100)+offset(log(expected)),
              family=nb(), data=dd, method="REML")
  for(v in names(LAB3)){g<-grab(m_pj,v); gd<-grab(m_sp,v)
    proj[[paste(t,v)]] <- data.frame(cause=t,cov=LAB3[v],RR_deg=gd[1],RR_km=g[1],
                                     p_deg=gd[4],p_km=g[4])}
  ## k sensitivity (poverty RR)
  for(kk in c(25,50,100)){
    mk <- if(kk==100) m_sp else gam(deaths~zPov+zRur+zInd+s(LON,LAT,bs="tp",k=kk)+offset(log(expected)),
                                    family=nb(), data=dd, method="REML")
    g <- grab(mk,"zPov"); sk<-summary(mk)
    ksen[[paste(t,kk)]] <- data.frame(cause=t,k=kk,povRR=g[1],lo=g[2],hi=g[3],p=g[4],
                                      edf=sk$s.table[1,"edf"])}
  ## Moran BEFORE/AFTER
  r_ns <- residuals(m_ns,type="deviance"); r_sp <- residuals(m_sp,type="deviance")
  mb8 <- moran(r_ns,W8);  ma8 <- moran(r_sp,W8)
  mbd <- moran(r_ns,Wdb); mad <- moran(r_sp,Wdb)
  diag[[t]] <- data.frame(cause=t, theta=m_sp$family$getTheta(TRUE),
    dev_expl=ss$dev.expl*100, edf=ss$s.table["s(LON,LAT)","edf"],
    edf_ref=ss$s.table["s(LON,LAT)","Ref.df"], spatial_p=ss$s.table["s(LON,LAT)","p-value"],
    moran_before_k8=mb8$I, moran_before_k8_p=mb8$p,
    moran_after_k8=ma8$I,  moran_after_k8_p=ma8$p,
    moran_before_db=mbd$I, moran_before_db_p=mbd$p,
    moran_after_db=mad$I,  moran_after_db_p=mad$p)
  cat(sprintf("%-10s edf=%5.1f  Moran k8: %.3f (p=%.3f) -> %.3f (p=%.3f)\n",
      t, ss$s.table["s(LON,LAT)","edf"], mb8$I, mb8$p, ma8$I, ma8$p))
}

PR <- bind_rows(prim); PR$q <- p.adjust(PR$p,"BH")           # BH across all 21 primary tests
V4 <- bind_rows(var4); V4$q <- p.adjust(V4$p,"BH")           # BH across all 28 variant tests
NS <- bind_rows(nsl);  NS$q <- p.adjust(NS$p,"BH")           # non-spatial screen (28), reproduction
DG <- bind_rows(diag); KS <- bind_rows(ksen); PJ <- bind_rows(proj)
PJ$max_absdiff_RR <- abs(PJ$RR_km-PJ$RR_deg)
write.csv(PR, file.path(out,"spatial_matrix_primary.csv"), row.names=FALSE)
write.csv(V4, file.path(out,"spatial_matrix_4cov_variant.csv"), row.names=FALSE)
write.csv(NS, file.path(out,"nonspatial_matrix_reproduction.csv"), row.names=FALSE)
write.csv(DG, file.path(out,"spatial_diagnostics.csv"), row.names=FALSE)
write.csv(KS, file.path(out,"k_sensitivity_poverty.csv"), row.names=FALSE)
write.csv(PJ, file.path(out,"projection_sensitivity.csv"), row.names=FALSE)

cat("\n=== PRIMARY spatially adjusted matrix (RR [95% CI], BH q over 21 tests) ===\n")
for(t in causes){cat(sprintf("%-10s ",t))
  for(v in c("Poverty","Rurality","Indigeneity")){r<-PR[PR$cause==t&PR$cov==v,]
    cat(sprintf("%s %.2f[%.2f,%.2f] q=%.2g  ",substr(v,1,3),r$RR,r$lo,r$hi,r$q))}; cat("\n")}
cat("\n=== 4-cov variant, Latitude cells (structural concurvity) ===\n")
print(subset(V4,cov=="Latitude"), row.names=FALSE)
cat("\n=== diagnostics ===\n"); print(DG, row.names=FALSE)
cat("\n=== k sensitivity (poverty RR) ===\n")
print(KS %>% select(cause,k,povRR) %>% pivot_wider(names_from=k,values_from=povRR,names_prefix="k"), n=21)
cat("\n=== projection sensitivity: max |RR_km - RR_deg| = ",
    sprintf("%.4f", max(PJ$max_absdiff_RR)), "\n")
cat("\nDone.\n")


## ==========================================================================
## beta_latitude: the SD of absolute latitude and the per-degree reading of the screen
## ==========================================================================
# r2b: numbers supporting the beta(latitude) interpretation paragraph (R2.5)
# Latitude SD across the 345 analysed comunas, and per-degree re-expression of
# the non-spatial suicide latitude rate ratio (Table S3 / rc2 output).
cent <- read.csv(path_tab("centroid_check.csv"))
stopifnot(nrow(cent) == 345)
sd_abslat <- sd(abs(cent$lat))
rng <- range(abs(cent$lat))

scr <- read.csv(path_tab("nonspatial_matrix_reproduction.csv"))
rr_lat_suicide <- scr$RR[scr$cause == "Suicide" & scr$cov == "Latitude"]
per_degree <- exp(log(rr_lat_suicide) / sd_abslat)

out <- c(
  sprintf("n comunas: %d", nrow(cent)),
  sprintf("SD of absolute centroid latitude: %.4f degrees", sd_abslat),
  sprintf("absolute-latitude range: %.2f--%.2f (span %.1f degrees)", rng[1], rng[2], diff(rng)),
  sprintf("non-spatial suicide latitude RR per +1 SD (rc2/nonspatial_matrix_reproduction.csv): %.4f", rr_lat_suicide),
  sprintf("re-expressed per degree south: %.4f (~%.1f%% per degree)", per_degree, 100 * (per_degree - 1))
)
writeLines(out, path_log("10_beta_latitude_numbers.txt"))
cat(paste(out, collapse = "\n"), "\n")

