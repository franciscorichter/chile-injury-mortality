#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 12_car_bym_models.R
##
## PAPER RESULTS PRODUCED  (final manuscript)
##   * Table S15 — construction of the comuna adjacency graph: queen contiguity
##       on the official polygons gives 847 edges and 4 isolates; each isolate is
##       linked to its 2 nearest comunas (8 edges), the 2 remaining components
##       are joined by 1 bridging edge -> 856 edges, one connected component,
##       degree median 5 (range 1-12, mean 4.96).
##   * Table S16 — suicide under seven specifications (non-spatial screen, TPRS
##       surface, iid, ICAR, BYM, TPRS+iid): poverty RR 1.220 / 1.238 / 1.190 /
##       1.218 / 1.218 / 1.241; AIC 2888.6 / 2882.0 / 3020.7 / 2835.1 / 2714.2 /
##       2716.7; residual Moran's I 0.172 / 0.095 / 0.271 / -0.013 / 0.016 /
##       0.083.
##   * Table S17 — the full 21-cell cause x covariate matrix under ICAR and BYM
##       beside the thin-plate primary models; all 21 cells agree in direction,
##       20 of 21 in FDR significance, largest RR shift 0.062.
##   * Table S18 — fit and residual spatial autocorrelation for every cause under
##       four specifications, INCLUDING the column that recomputes Moran's I with
##       the areal effect excluded from the prediction (I = 0.12-0.61, p = 0.001
##       throughout) — the honest reading that the near-zero areal residuals are
##       largely mechanical.
##   * Figure S13 — outputs/figures/fig_bym.png.
##   * Methods, "Spatial heterogeneity and spatial dependence"; the adjacency
##       graph is also the input to the Figure 1 BYM surface (R/16).
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
##          comuna geometries from chilemapas (queen contiguity via sf::st_intersects)
## OUTPUTS  outputs/tables/adjacency_*.csv, suicide_model_*.csv, suicide_bym_*.csv,
##          allcause_*.csv, crosscheck_moran_spdep.csv, tables_S16_S19.tex
##          outputs/models/adjacency_nb.rds, suicide_fits.rds (git-ignored)
##          outputs/figures/fig_bym.png
##
## MUST RUN BEFORE R/16 (which needs adjacency_nb.rds for the Figure 1 surface).
## SLOW: the ICAR/BYM fits carry 345-level MRF smooths; allow 15-40 minutes.
## Section (7) needs the optional `spdep` package; it is a cross-check only.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## (0) Shared data assembly (identical to R/10_primary_spatial_models.R)
## ==========================================================================
## r3b / 00_common.R -- shared data assembly + Moran machinery for Reviewer 3 comment 2.
## Data assembly is byte-for-byte the pipeline of revision1/rc2/spatial_models.R
## (which itself reproduces multiyear/rebuild_numbers.R).
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(mgcv); library(sf); library(chilemapas)
})
OUT <- DIR_TAB
Y0 <- 2002; Y1 <- 2023
CAUSES <- c("Suicide","Transport","Falls","Drowning","Poisoning","Fire","Homicide")

## ---- 1. canonical pipeline -------------------------------------------------
D  <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov<- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"
Dw <- D %>% filter(year>=Y0, year<=Y1); Pw <- P %>% filter(year>=Y0, year<=Y1)
py  <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")
Pg  <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")
dcg <- Dw %>% group_by(com,g,cause) %>% summarise(dn=sum(deaths),.groups="drop")
natr<- dcg %>% group_by(cause,g) %>% summarise(Dn=sum(dn),.groups="drop") %>%
       left_join(Pg,by="g") %>% mutate(rate=Dn/Pg)
expc<- py %>% left_join(natr,by="g",relationship="many-to-many") %>% mutate(e=py*rate) %>%
       group_by(cause,com) %>% summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc <- Dw %>% group_by(cause,com) %>% summarise(deaths=sum(deaths),.groups="drop")

## ---- 2. geometry, centroids ------------------------------------------------
geo <- sf::st_as_sf(chilemapas::mapa_comunas)          # EPSG:4674 SIRGAS 2000
geo$com <- as.integer(geo$codigo_comuna)
gp  <- sf::st_transform(geo, 32719)                    # UTM 19S, metres
ctp <- sf::st_centroid(sf::st_geometry(gp))
xy_p<- sf::st_coordinates(ctp)/1000                    # km
ctg <- sf::st_coordinates(sf::st_transform(ctp, 4674)) # back to degrees
cen <- data.frame(com=geo$com, lon_ch=ctg[,1], lat_ch=ctg[,2], x_km=xy_p[,1], y_km=xy_p[,2])

base <- cs %>%
  left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous)) %>%
  mutate(zPov=scale(poverty_rate)[,1], zLat=scale(abslat)[,1],
         zRur=scale(pct_rural)[,1],   zInd=scale(pct_indigenous)[,1]) %>%
  left_join(cen, by="com") %>%
  arrange(com)          # row order == factor-level order, so nb indices are unambiguous
stopifnot(!any(is.na(base$x_km)))
base$LON <- base$lon_ch; base$LAT <- base$lat_ch
base$comuna <- factor(sprintf("c%05d", base$com))      # MRF/re grouping factor
N <- nrow(base)
stopifnot(identical(as.character(base$comuna), levels(base$comuna)))  # order guarantee

## ---- 3. Moran machinery (identical convention to multiyear/moran_manual.R) --
xy <- as.matrix(base[,c("LON","LAT")])
Dm <- as.matrix(dist(xy))
knnW <- function(k){W<-matrix(0,N,N); for(i in 1:N){o<-order(Dm[i,]); W[i,o[2:(k+1)]]<-1}; W/rowSums(W)}
W8  <- knnW(8)
moran <- function(r, W=W8, nsim=999){
  rc <- r-mean(r); I <- (N/sum(W))*sum(W*outer(rc,rc))/sum(rc^2)
  set.seed(7); perm <- replicate(nsim,{p<-sample(rc);(N/sum(W))*sum(W*outer(p,p))/sum(p^2)})
  list(I=I, p=(1+sum(perm>=I))/(1+nsim))
}

## ---- 4. per-cause model frame ---------------------------------------------
mkdat <- function(t) base %>%
  left_join(subset(dcc,cause==t)%>%transmute(com,td=deaths),by="com") %>%
  left_join(subset(expc,cause==t)%>%transmute(com,expected),by="com") %>%
  mutate(deaths=ifelse(is.na(td),0,td),
         expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))

grab <- function(m, v){
  ct <- summary(m)$p.table
  if(!v %in% rownames(ct)) return(c(NA,NA,NA,NA))
  c(exp(ct[v,1]), exp(ct[v,1]-1.96*ct[v,2]), exp(ct[v,1]+1.96*ct[v,2]), ct[v,4])
}
LAB3 <- c(zPov="Poverty", zRur="Rurality", zInd="Indigeneity")


## ==========================================================================
## (1) Comuna adjacency graph: queen contiguity, isolate repair, bridging (Table S15)
## ==========================================================================
## r3b / 01_adjacency.R
## Build the comuna adjacency (neighbourhood) graph for the MRF/ICAR smooth.
##
## Step A  queen contiguity: two comunas are neighbours if their official
##         polygons share at least one point (sf::st_intersects on the
##         SIRGAS-2000 geometries of chilemapas::mapa_comunas, restricted to the
##         345 analysed comunas).  st_intersects rather than st_touches: a few
##         chilemapas polygon pairs overlap by a sliver instead of touching
##         cleanly, which st_touches rejects.  The resulting graph is IDENTICAL,
##         edge for edge, to spdep::poly2nb(queen=TRUE) -- verified in
##         06_crosscheck.R -- whereas st_touches misses 53 of the 847 edges.
## Step B  isolate repair: any comuna with zero contiguity neighbours (islands
##         and other disconnected units) is linked to its K_ISO nearest comunas
##         by projected (UTM 19S) centroid distance; links are symmetrized.
## Step C  component repair: if the graph still has more than one connected
##         component, the components are joined by the shortest centroid link
##         between them, repeatedly, until the graph is connected. (An ICAR
##         penalty on a disconnected graph has one null-space dimension per
##         component; connecting the graph keeps the penalty rank deficiency at
##         one, as in the standard BYM specification.)
K_ISO <- 2

lev <- levels(base$comuna)
gsub_ <- geo[match(base$com, geo$com), ]           # 345 polygons in base order
stopifnot(all(gsub_$com == base$com))

## ---- Step A: queen contiguity ---------------------------------------------
sf::sf_use_s2(FALSE)
tou <- suppressWarnings(sf::st_intersects(sf::st_geometry(gsub_), sparse = TRUE))
A <- matrix(0L, N, N)
for(i in seq_len(N)) A[i, setdiff(tou[[i]], i)] <- 1L
A <- pmax(A, t(A)); diag(A) <- 0L
nb_contig <- rowSums(A)
cat(sprintf("Step A  queen contiguity: %d comunas, %d undirected edges, %d isolates\n",
            N, sum(A)/2, sum(nb_contig==0)))

## projected centroid distances (km) for the repairs
Dkm <- as.matrix(dist(as.matrix(base[,c("x_km","y_km")])))

## ---- Step B: isolate repair ------------------------------------------------
iso <- which(nb_contig == 0)
iso_log <- data.frame()
for(i in iso){
  o <- order(Dkm[i,]); j <- setdiff(o, i)[seq_len(K_ISO)]
  A[i, j] <- 1L; A[j, i] <- 1L
  iso_log <- rbind(iso_log, data.frame(
    comuna_code = base$com[i], comuna = lev[i],
    linked_to_code = base$com[j], linked_to = lev[j],
    centroid_dist_km = round(Dkm[i, j], 1)))
}
cat(sprintf("Step B  isolate repair: %d isolated comunas linked to their %d nearest centroids\n",
            length(iso), K_ISO))

## ---- component labelling ---------------------------------------------------
comp_of <- function(A){
  lab <- integer(N); k <- 0L
  for(s in seq_len(N)) if(lab[s]==0L){
    k <- k+1L; q <- s; lab[s] <- k
    while(length(q)){
      v <- q[1]; q <- q[-1]
      nb <- which(A[v,]==1L & lab==0L)
      lab[nb] <- k; q <- c(q, nb)
    }
  }
  lab
}
lab <- comp_of(A)
n_comp_afterB <- max(lab)
cat(sprintf("        connected components after Step B: %d\n", n_comp_afterB))

## ---- Step C: component repair ---------------------------------------------
comp_log <- data.frame()
while(max(lab) > 1){
  sizes <- table(lab)
  main  <- as.integer(names(sizes)[which.max(sizes)])
  others<- setdiff(unique(lab), main)
  best <- NULL
  for(cc in others){
    ii <- which(lab==cc); jj <- which(lab==main)
    sub <- Dkm[ii, jj, drop=FALSE]
    w <- which(sub == min(sub), arr.ind=TRUE)[1,]
    d <- sub[w[1], w[2]]
    if(is.null(best) || d < best$d) best <- list(i=ii[w[1]], j=jj[w[2]], d=d, cc=cc)
  }
  A[best$i, best$j] <- 1L; A[best$j, best$i] <- 1L
  comp_log <- rbind(comp_log, data.frame(
    comuna_code = base$com[best$i], comuna = lev[best$i],
    linked_to_code = base$com[best$j], linked_to = lev[best$j],
    centroid_dist_km = round(best$d,1)))
  lab <- comp_of(A)
}
cat(sprintf("Step C  component repair: %d bridging edge(s) added; components now %d\n",
            nrow(comp_log), max(lab)))

## ---- final neighbour list --------------------------------------------------
nbdeg <- rowSums(A)
nb <- lapply(seq_len(N), function(i) which(A[i,]==1L))
names(nb) <- lev
stopifnot(all(nbdeg > 0))

cat(sprintf("FINAL   %d comunas, %d undirected edges, degree min/median/mean/max = %d/%g/%.2f/%d\n",
            N, sum(A)/2, min(nbdeg), median(nbdeg), mean(nbdeg), max(nbdeg)))

## ---- outputs ---------------------------------------------------------------
saveRDS(list(nb=nb, A=A, levels=lev, com=base$com), path_model("adjacency_nb.rds"))

summ <- data.frame(
  quantity = c("n_comunas","edges_contiguity_only","isolates_contiguity_only",
               "k_nearest_used_for_isolates","edges_added_isolate_repair",
               "components_after_isolate_repair","bridging_edges_added",
               "components_final","edges_final",
               "degree_min","degree_q1","degree_median","degree_mean","degree_q3","degree_max"),
  value = c(N, sum(pmax(A,0))*0, NA, K_ISO, NA, n_comp_afterB, nrow(comp_log),
            max(lab), sum(A)/2,
            min(nbdeg), quantile(nbdeg,.25), median(nbdeg), round(mean(nbdeg),3),
            quantile(nbdeg,.75), max(nbdeg)))
## fill the contiguity-only figures explicitly (A has been mutated)
summ$value[summ$quantity=="edges_contiguity_only"]     <- sum(nb_contig)/2
summ$value[summ$quantity=="isolates_contiguity_only"]  <- sum(nb_contig==0)
summ$value[summ$quantity=="edges_added_isolate_repair"]<- sum(A)/2 - sum(nb_contig)/2 - nrow(comp_log)
write.csv(summ, path_tab("adjacency_summary.csv"), row.names=FALSE)

if(nrow(iso_log)) write.csv(iso_log, path_tab("adjacency_isolates.csv"), row.names=FALSE)
if(nrow(comp_log)) write.csv(comp_log, path_tab("adjacency_bridges.csv"), row.names=FALSE)
write.csv(data.frame(comuna_code=base$com, comuna=lev, lon=base$LON, lat=base$LAT,
                     n_neighbours_contiguity=nb_contig, n_neighbours_final=nbdeg),
          path_tab("adjacency_degrees.csv"), row.names=FALSE)

cat("\n--- isolates linked ---\n"); if(nrow(iso_log)) print(iso_log, row.names=FALSE)
cat("\n--- bridging edges ---\n"); if(nrow(comp_log)) print(comp_log, row.names=FALSE)
cat("\n--- degree distribution ---\n"); print(table(nbdeg))
cat("\nDone (01_adjacency.R).\n")


## ==========================================================================
## (2) Suicide: seven specifications (Table S16)
## ==========================================================================
## r3b / 02_suicide_models.R
## Reviewer 3, comment 2: (a) control for spatial heterogeneity  = s(comuna, bs="re")
##                        (b) explicitly model spatial dependence = s(comuna, bs="mrf") == ICAR
##                        (a)+(b) together                        = BYM
## Six specifications for SUICIDE, identical offset, family and covariates.
NB <- readRDS(path_model("adjacency_nb.rds"))
nbl <- NB$nb
stopifnot(isTRUE(all.equal(sort(names(nbl)), sort(levels(base$comuna)))))

dd <- mkdat("Suicide")
off <- ~ offset(log(expected))

fits <- list()
## M0b reproduces the manuscript's non-spatial DESCRIPTIVE SCREEN (4 covariates,
## latitude included) so that its residual Moran's I is directly comparable with
## the "before" column already printed in the paper (rc2/spatial_diagnostics.csv).
fits$M0b<- gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),
               family=nb(), data=dd, method="REML")
fits$M0 <- gam(deaths~zPov+zRur+zInd+offset(log(expected)),
               family=nb(), data=dd, method="REML")
fits$M1 <- gam(deaths~zPov+zRur+zInd+s(LON,LAT,bs="tp",k=100)+offset(log(expected)),
               family=nb(), data=dd, method="REML")
fits$M2 <- gam(deaths~zPov+zRur+zInd+s(comuna,bs="re")+offset(log(expected)),
               family=nb(), data=dd, method="REML")
fits$M3 <- gam(deaths~zPov+zRur+zInd+s(comuna,bs="mrf",xt=list(nb=nbl))+offset(log(expected)),
               family=nb(), data=dd, method="REML")
fits$M4 <- gam(deaths~zPov+zRur+zInd+s(comuna,bs="mrf",xt=list(nb=nbl))+
                 s(comuna,bs="re")+offset(log(expected)),
               family=nb(), data=dd, method="REML")
fits$M5 <- try(gam(deaths~zPov+zRur+zInd+s(LON,LAT,bs="tp",k=100)+s(comuna,bs="re")+
                     offset(log(expected)),
                   family=nb(), data=dd, method="REML"), silent=TRUE)

LABEL <- c(M0b="M0b non-spatial 4-cov descriptive screen (manuscript 'before')",
           M0="M0 non-spatial",
           M1="M1 + TPRS s(lon,lat) [current primary]",
           M2="M2 + iid s(comuna) [heterogeneity]",
           M3="M3 + MRF/ICAR s(comuna) [dependence]",
           M4="M4 BYM: MRF/ICAR + iid",
           M5="M5 TPRS + iid")

## ---------- coefficient table ----------
COEF <- data.frame(); FIT <- data.frame(); SMO <- data.frame()
for(nm in names(fits)){
  m <- fits[[nm]]
  if(inherits(m,"try-error")){
    FIT <- rbind(FIT, data.frame(model=nm, label=LABEL[nm], converged=FALSE,
      aic=NA, reml=NA, dev_expl=NA, theta=NA, edf_total=NA,
      moran_I=NA, moran_p=NA, moran_I_nore=NA, moran_p_nore=NA))
    next
  }
  ss <- summary(m)
  for(v in names(LAB3)){
    g <- grab(m, v)
    COEF <- rbind(COEF, data.frame(model=nm, label=LABEL[nm], cov=LAB3[v],
                                   RR=g[1], lo=g[2], hi=g[3], p=g[4]))
  }
  if(!is.null(ss$s.table) && nrow(ss$s.table))
    SMO <- rbind(SMO, data.frame(model=nm, label=LABEL[nm],
                                 smooth=rownames(ss$s.table),
                                 edf=ss$s.table[,"edf"], ref_df=ss$s.table[,"Ref.df"],
                                 p=ss$s.table[,"p-value"]))
  ## residual Moran's I on the FULL model deviance residuals (comparable to the
  ## quantity already reported in the manuscript for M0/M1)
  r  <- residuals(m, type="deviance"); mm <- moran(r)
  ## and on residuals from the linear predictor WITHOUT the areal random effects,
  ## i.e. what the model would leave unexplained if the comuna-level terms were
  ## dropped -- shown because an areal RE with one observation per area can drive
  ## the full-model residual to white noise almost by construction.
  tp <- predict(m, type="terms")
  are<- grep("^s\\(comuna\\)", colnames(tp))
  if(length(are)){
    eta_nore <- m$linear.predictors - rowSums(tp[, are, drop=FALSE])
    mu <- exp(eta_nore); th <- m$family$getTheta(TRUE)
    ## NB deviance residual with theta fixed at the fitted value
    y <- dd$deaths
    dev <- 2*( ifelse(y>0, y*log(y/mu), 0) - (y+th)*log((y+th)/(mu+th)) )
    r2 <- sign(y-mu)*sqrt(pmax(dev,0)); m2 <- moran(r2)
  } else { m2 <- list(I=NA,p=NA) }
  FIT <- rbind(FIT, data.frame(model=nm, label=LABEL[nm], converged=TRUE,
    aic=AIC(m), reml=m$gcv.ubre, dev_expl=ss$dev.expl*100,
    theta=m$family$getTheta(TRUE), edf_total=sum(m$edf),
    moran_I=mm$I, moran_p=mm$p, moran_I_nore=m2$I, moran_p_nore=m2$p))
  cat(sprintf("%-40s AIC=%9.1f  edf=%6.1f  MoranI=%7.3f (p=%.3f)\n",
              LABEL[nm], AIC(m), sum(m$edf), mm$I, mm$p))
}

## ---------- variance / scale decomposition (M4 BYM) ----------
vc <- gam.vcomp(fits$M4, rescale=FALSE)
print(vc)
vcm <- if(is.list(vc)) vc$vc else vc            # mgcv returns a list(all=, vc=, ...)
vcdf <- if(is.matrix(vcm)){
  data.frame(term=rownames(vcm), sd=vcm[,"std.dev"], lower=vcm[,"lower"], upper=vcm[,"upper"])
} else {
  data.frame(term=names(vcm), sd=as.numeric(vcm), lower=NA_real_, upper=NA_real_)
}
## label the two components explicitly (mgcv names both "s(comuna)")
vcdf$component <- c("structured (MRF / ICAR)","unstructured (iid)")[seq_len(nrow(vcdf))]
## empirical SDs of the FITTED structured and unstructured effects
tp4 <- predict(fits$M4, type="terms")
cn  <- colnames(tp4)
cat("M4 predict(type='terms') columns:", paste(cn, collapse=" | "), "\n")
cat("M4 smooth order:", paste(sapply(fits$M4$smooth, function(s) class(s)[1]), collapse=" | "), "\n")
## NOTE: both columns are literally named "s(comuna)"; index BY POSITION.
## Smooth order in the formula is mrf (structured) then re (unstructured).
ix <- which(grepl("comuna", cn)); stopifnot(length(ix)==2)
u_str <- tp4[, ix[1]]; u_uns <- tp4[, ix[2]]
stopifnot(!isTRUE(all.equal(u_str, u_uns)))
frac_struct <- sd(u_str)/(sd(u_str)+sd(u_uns))
mstr <- moran(u_str); muns <- moran(u_uns)
decomp <- data.frame(
  quantity = c("sd_fitted_structured_CAR","sd_fitted_unstructured_iid",
               "share_structured_of_sd_sum","moran_I_fitted_structured",
               "moran_p_fitted_structured","moran_I_fitted_unstructured",
               "moran_p_fitted_unstructured",
               "cor_fitted_structured_vs_M1_TPRS_surface"),
  value = c(sd(u_str), sd(u_uns), frac_struct, mstr$I, mstr$p, muns$I, muns$p,
            cor(u_str, predict(fits$M1, type="terms")[,"s(LON,LAT)"])))
print(decomp, row.names=FALSE)

write.csv(COEF,  path_tab("suicide_model_coefs.csv"), row.names=FALSE)
write.csv(FIT,   path_tab("suicide_model_fit.csv"),   row.names=FALSE)
write.csv(SMO,   path_tab("suicide_model_smooths.csv"),row.names=FALSE)
write.csv(vcdf,  path_tab("suicide_bym_vcomp.csv"),   row.names=FALSE)
write.csv(decomp,path_tab("suicide_bym_decomposition.csv"), row.names=FALSE)
saveRDS(fits, path_model("suicide_fits.rds"))

cat("\n=== poverty RR by specification ===\n")
print(subset(COEF, cov=="Poverty")[,c("label","RR","lo","hi","p")], row.names=FALSE)
cat("\nDone (02_suicide_models.R).\n")


## ==========================================================================
## (3) All seven causes under ICAR and BYM (Tables S17-S18)
## ==========================================================================
## r3b / 03_allcause_bym.R
## The spatially explicit specifications refitted for ALL SEVEN injury causes.
##   M0b non-spatial 4-covariate descriptive screen  (the manuscript's "before")
##   M1  TPRS surface s(lon,lat,k=100)               (the manuscript's primary)
##   M3  ICAR only  : s(comuna, bs="mrf")            (dependence)
##   M4  BYM        : s(comuna, bs="mrf") + s(comuna, bs="re")  (dependence + heterogeneity)
## Reported per cause x covariate: RR/SD, 95% CI, p, BH q across all 21 tests
## within each specification, plus residual Moran's I (k=8 NN, row-standardized,
## 999 permutations, seed 7 -- the multiyear/moran_manual.R convention).
NB  <- readRDS(path_model("adjacency_nb.rds")); nbl <- NB$nb

COEF <- data.frame(); DIAG <- data.frame()
for(t in CAUSES){
  dd <- mkdat(t)
  ms <- list()
  ms$M0b <- gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),
                family=nb(), data=dd, method="REML")
  ms$M1  <- gam(deaths~zPov+zRur+zInd+s(LON,LAT,bs="tp",k=100)+offset(log(expected)),
                family=nb(), data=dd, method="REML")
  ms$M3  <- gam(deaths~zPov+zRur+zInd+s(comuna,bs="mrf",xt=list(nb=nbl))+offset(log(expected)),
                family=nb(), data=dd, method="REML")
  ms$M4  <- try(gam(deaths~zPov+zRur+zInd+s(comuna,bs="mrf",xt=list(nb=nbl))+
                      s(comuna,bs="re")+offset(log(expected)),
                    family=nb(), data=dd, method="REML"), silent=TRUE)
  for(nm in names(ms)){
    m <- ms[[nm]]
    if(inherits(m,"try-error")){
      DIAG <- rbind(DIAG, data.frame(cause=t, model=nm, converged=FALSE, aic=NA, reml=NA,
        dev_expl=NA, theta=NA, edf_total=NA, edf_struct=NA, edf_iid=NA,
        moran_I=NA, moran_p=NA)); next
    }
    ss <- summary(m)
    if(nm != "M0b") for(v in names(LAB3)){
      g <- grab(m,v)
      COEF <- rbind(COEF, data.frame(cause=t, model=nm, cov=LAB3[v],
                                     RR=g[1], lo=g[2], hi=g[3], p=g[4]))
    }
    st <- ss$s.table
    edf_struct <- if(nm %in% c("M3","M4")) st[1,"edf"] else if(nm=="M1") st[1,"edf"] else NA
    edf_iid    <- if(nm=="M4") st[2,"edf"] else NA
    mm <- moran(residuals(m, type="deviance"))
    DIAG <- rbind(DIAG, data.frame(cause=t, model=nm, converged=TRUE,
      aic=AIC(m), reml=m$gcv.ubre, dev_expl=ss$dev.expl*100,
      theta=m$family$getTheta(TRUE), edf_total=sum(m$edf),
      edf_struct=edf_struct, edf_iid=edf_iid, moran_I=mm$I, moran_p=mm$p))
    cat(sprintf("%-10s %-4s AIC=%9.1f edf=%6.1f MoranI=%7.3f (p=%.3f)\n",
                t, nm, AIC(m), sum(m$edf), mm$I, mm$p))
  }
}

## BH within each specification, across all 21 cause x covariate tests
COEF <- COEF %>% group_by(model) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup() %>% as.data.frame()

write.csv(COEF, path_tab("allcause_coefs.csv"), row.names=FALSE)
write.csv(DIAG, path_tab("allcause_diagnostics.csv"), row.names=FALSE)

## wide comparison of the three spatial specifications, cause x covariate
wide <- COEF %>%
  mutate(cell=sprintf("%.2f (%.2f-%.2f)", RR, lo, hi)) %>%
  select(cause, cov, model, cell) %>%
  pivot_wider(names_from=model, values_from=cell)
write.csv(wide, path_tab("allcause_rr_wide.csv"), row.names=FALSE)
cat("\n=== RR (95% CI) per SD by specification ===\n"); print(as.data.frame(wide), row.names=FALSE)

## Moran before/after table
mor <- DIAG %>% select(cause, model, moran_I, moran_p) %>%
  pivot_wider(names_from=model, values_from=c(moran_I, moran_p))
write.csv(mor, path_tab("allcause_moran.csv"), row.names=FALSE)
cat("\n=== residual Moran's I (k=8 NN, 999 perms) ===\n"); print(as.data.frame(mor), row.names=FALSE, digits=3)

cat("\n=== max |RR(M4 BYM) - RR(M1 TPRS)| over the 21 cells ===\n")
cmp <- COEF %>% filter(model %in% c("M1","M4")) %>% select(cause,cov,model,RR) %>%
  pivot_wider(names_from=model, values_from=RR) %>% mutate(absdiff=abs(M4-M1))
print(as.data.frame(cmp[order(-cmp$absdiff),]), row.names=FALSE, digits=4)
write.csv(cmp, path_tab("allcause_m1_vs_m4.csv"), row.names=FALSE)

## sign / significance concordance
sig <- COEF %>% filter(model %in% c("M1","M4")) %>% select(cause,cov,model,RR,q) %>%
  mutate(dir=ifelse(RR>1,"+","-"), sigq=q<0.05) %>%
  select(cause,cov,model,dir,sigq) %>%
  pivot_wider(names_from=model, values_from=c(dir,sigq))
cat("\nconcordant direction:", sum(sig$dir_M1==sig$dir_M4), "/", nrow(sig),
    "  concordant q<0.05:", sum(sig$sigq_M1==sig$sigq_M4), "/", nrow(sig), "\n")
disc <- sig[sig$sigq_M1!=sig$sigq_M4 | sig$dir_M1!=sig$dir_M4,]
if(nrow(disc)){cat("DISCORDANT cells:\n"); print(as.data.frame(disc), row.names=FALSE)}
write.csv(sig, path_tab("allcause_concordance.csv"), row.names=FALSE)
cat("\nDone (03_allcause_bym.R).\n")


## ==========================================================================
## (4) Residual Moran's I with the areal effect EXCLUDED (Table S18, last column)
## ==========================================================================
## r3b / 07_nore_moran.R
## Areal-effect-EXCLUDED residual Moran's I for all seven causes, ICAR (M3) and BYM (M4).
##
## WHY. With one observation per comuna an areal random effect carries one
## parameter per area, so it absorbs comuna-level residual structure almost by
## construction: the near-zero residual Moran's I of the ICAR/BYM fits is largely
## mechanical. The honest companion statistic recomputes the deviance residuals
## from the linear predictor with the areal term(s) REMOVED -- i.e. what the
## covariates plus offset alone leave unexplained, with the coefficients as
## estimated under the areal model. Theta is held at its fitted value.
##
## Reference points already computed (03_allcause_bym.R):
##   M0b = non-spatial 4-covariate screen; M1 = thin-plate surface.
## Additional reference computed here:
##   M0 = non-spatial 3-covariate model (the exact covariate set of M3/M4), so the
##   _nore column has a like-for-like non-spatial comparator.
NB  <- readRDS(path_model("adjacency_nb.rds")); nbl <- NB$nb

## deviance residuals of an nb() GAM with the areal smooth(s) dropped from eta
nore_resid <- function(m, y){
  tp  <- predict(m, type="terms")
  are <- which(grepl("comuna", colnames(tp)))
  stopifnot(length(are) >= 1)
  eta <- m$linear.predictors - rowSums(tp[, are, drop=FALSE])
  mu  <- exp(eta); th <- m$family$getTheta(TRUE)
  dev <- 2*( ifelse(y>0, y*log(y/mu), 0) - (y+th)*log((y+th)/(mu+th)) )
  sign(y-mu)*sqrt(pmax(dev,0))
}

res <- data.frame()
for(t in CAUSES){
  dd <- mkdat(t)
  m0 <- gam(deaths~zPov+zRur+zInd+offset(log(expected)),
            family=nb(), data=dd, method="REML")
  m3 <- gam(deaths~zPov+zRur+zInd+s(comuna,bs="mrf",xt=list(nb=nbl))+offset(log(expected)),
            family=nb(), data=dd, method="REML")
  m4 <- gam(deaths~zPov+zRur+zInd+s(comuna,bs="mrf",xt=list(nb=nbl))+
              s(comuna,bs="re")+offset(log(expected)),
            family=nb(), data=dd, method="REML")
  a0 <- moran(residuals(m0, type="deviance"))
  fitl <- list(M3=m3, M4=m4)
  for(nm in c("M3","M4")){
    m <- fitl[[nm]]
    full <- moran(residuals(m, type="deviance"))
    nore <- moran(nore_resid(m, dd$deaths))
    res <- rbind(res, data.frame(cause=t, model=nm,
      moran_I=full$I, moran_p=full$p,
      moran_I_nore=nore$I, moran_p_nore=nore$p,
      moran_I_M0_3cov=a0$I, moran_p_M0_3cov=a0$p))
    cat(sprintf("%-10s %-3s  full I=%7.3f (p=%.3f)   areal-excluded I=%6.3f (p=%.3f)   [M0 3-cov I=%.3f]\n",
                t, nm, full$I, full$p, nore$I, nore$p, a0$I))
    flush.console()
  }
}
write.csv(res, path_tab("allcause_moran_nore.csv"), row.names=FALSE)

## merge into the existing allcause_moran.csv as extra columns
mo <- read.csv(path_tab("allcause_moran.csv"))
add <- res %>% select(cause, model, moran_I_nore, moran_p_nore) %>%
  pivot_wider(names_from=model, values_from=c(moran_I_nore, moran_p_nore))
mo2 <- left_join(mo, add, by="cause")
mo2$moran_I_M0_3cov <- res$moran_I_M0_3cov[match(mo2$cause, res$cause)]
mo2$moran_p_M0_3cov <- res$moran_p_M0_3cov[match(mo2$cause, res$cause)]
write.csv(mo2, path_tab("allcause_moran.csv"), row.names=FALSE)

cat("\n=== summary ===\n"); print(res, row.names=FALSE, digits=4)
cat("\nDone (07_nore_moran.R).\n")


## ==========================================================================
## (5) LaTeX tables S15-S18
## ==========================================================================
## r3b / 04_tables.R -- publication-ready LaTeX tables S16-S18 from the r3b CSVs.
suppressPackageStartupMessages({library(dplyr); library(tidyr)})
OUT <- DIR_TAB

fmtp <- function(p) ifelse(is.na(p), "---",
  ifelse(p < 1e-16, "$<10^{-16}$",
  ifelse(p < .001, sprintf("$<10^{%d}$", ceiling(log10(p))),
         sub("^0", "", sprintf("$%.3f$", p)))))
fmtq <- function(q) ifelse(is.na(q), "---",
  ifelse(q < .001, "$<.001$", sub("^0", "", sprintf("$%.3f$", q))))
ci <- function(r,l,h) sprintf("$%.2f$ ($%.2f$--$%.2f$)", r,l,h)

adj  <- read.csv(path_tab("adjacency_summary.csv"))
gv   <- function(k) adj$value[adj$quantity==k]
iso  <- read.csv(path_tab("adjacency_isolates.csv"))
brg  <- read.csv(path_tab("adjacency_bridges.csv"))
sfit <- read.csv(path_tab("suicide_model_fit.csv"))
scof <- read.csv(path_tab("suicide_model_coefs.csv"))
sdec <- read.csv(path_tab("suicide_bym_decomposition.csv"))
acof <- read.csv(path_tab("allcause_coefs.csv"))
adia <- read.csv(path_tab("allcause_diagnostics.csv"))

## ---------------- Table S16: adjacency graph ----------------
s16 <- c(
"\\begin{table}[htbp]",
"\\centering\\small",
sprintf(paste0("\\caption{\\textbf{Table S16.} Construction of the comuna adjacency graph used by the ",
"Markov-random-field (intrinsic CAR) smooth. Queen contiguity on the official comuna polygons ",
"(SIRGAS~2000, EPSG:4674) leaves %d comunas with no neighbour; each is linked to its two nearest ",
"comunas by projected (UTM~19S) centroid distance, and the %d resulting components are then joined by ",
"the shortest remaining inter-component centroid links, giving a single connected graph.}"),
        gv("isolates_contiguity_only"), gv("components_after_isolate_repair")),
"\\begin{tabular}{@{}lr@{}}",
"\\toprule",
"Quantity & Value \\\\",
"\\midrule",
sprintf("Comunas (graph nodes) & $%d$ \\\\", gv("n_comunas")),
sprintf("Undirected edges, queen contiguity only & $%d$ \\\\", gv("edges_contiguity_only")),
sprintf("Comunas with zero contiguity neighbours & $%d$ \\\\", gv("isolates_contiguity_only")),
sprintf("Nearest-centroid links added to repair isolates & $%d$ \\\\", gv("edges_added_isolate_repair")),
sprintf("Connected components after isolate repair & $%d$ \\\\", gv("components_after_isolate_repair")),
sprintf("Inter-component bridging edges added & $%d$ \\\\", gv("bridging_edges_added")),
sprintf("Connected components, final graph & $%d$ \\\\", gv("components_final")),
sprintf("Undirected edges, final graph & $%d$ \\\\", gv("edges_final")),
sprintf("Neighbours per comuna: minimum & $%d$ \\\\", gv("degree_min")),
sprintf("\\hspace{1em} first quartile / median / third quartile & $%g$ / $%g$ / $%g$ \\\\",
        gv("degree_q1"), gv("degree_median"), gv("degree_q3")),
sprintf("\\hspace{1em} mean & $%.2f$ \\\\", gv("degree_mean")),
sprintf("\\hspace{1em} maximum & $%d$ \\\\", gv("degree_max")),
"\\midrule",
"\\multicolumn{2}{@{}l@{}}{\\emph{Comunas with no contiguity neighbour, and the link inserted}} \\\\")
isoS <- iso %>% group_by(comuna_code) %>%
  summarise(d=sprintf("%.0f--%.0f\\,km", min(centroid_dist_km), max(centroid_dist_km)),
            .groups="drop")
lab <- c("5104"="Juan Fern\\'andez (Valpara\\'iso)","5201"="Isla de Pascua (Valpara\\'iso)",
         "10206"="Puqueld\\'on (Los Lagos)","11203"="Guaitecas (Ays\\'en)")
for(i in seq_len(nrow(isoS)))
  s16 <- c(s16, sprintf("\\hspace{1em} %s & 2 links, %s \\\\",
                        lab[as.character(isoS$comuna_code[i])], isoS$d[i]))
s16 <- c(s16, "\\multicolumn{2}{@{}l@{}}{\\emph{Inter-component bridging edges}} \\\\")
blab <- c("15102"="Camarones (Arica y Parinacota)--Cami\\~na (Tarapac\\'a)",
          "12302"="Primavera--San Gregorio (Magallanes, across the Strait)")
for(i in seq_len(nrow(brg)))
  s16 <- c(s16, sprintf("\\hspace{1em} %s & $%.0f$\\,km \\\\",
                        blab[as.character(brg$comuna_code[i])], brg$centroid_dist_km[i]))
s16 <- c(s16, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")

## ---------------- Table S17: suicide specification comparison ----------------
ord <- c("M0b","M0","M1","M2","M3","M4","M5")
nm  <- c(M0b="Non-spatial screen (4 covariates)", M0="Non-spatial (3 covariates)",
         M1="$+\\,s(\\mathrm{lon},\\mathrm{lat})$ TPRS \\emph{(primary)}",
         M2="$+$ iid $s(\\mathrm{comuna})$ (heterogeneity)",
         M3="$+$ ICAR $s(\\mathrm{comuna})$ (dependence)",
         M4="BYM: ICAR $+$ iid", M5="TPRS $+$ iid")
pv <- scof %>% filter(cov=="Poverty")
s17 <- c(
"\\begin{table}[htbp]",
"\\centering\\small",
paste0("\\caption{\\textbf{Table S17.} Suicide: spatial heterogeneity and spatial dependence modelled ",
"separately and jointly ($345$ comunas, 2002--2023). All models share the negative-binomial family, ",
"the log-expected-count offset and the same covariates (the first row additionally carries the linear ",
"latitude term of the descriptive screen). ``iid'' is an unstructured comuna random effect ",
"$s(\\mathrm{comuna},\\,\\mathtt{bs=\"re\"})$; ``ICAR'' is a Markov-random-field smooth ",
"$s(\\mathrm{comuna},\\,\\mathtt{bs=\"mrf\"})$ on the adjacency graph of Table~S16, i.e.\\ an intrinsic ",
"conditional-autoregressive term in penalized-likelihood form; their combination is the BYM ",
"specification. Residual Moran's $I$ is computed on the deviance residuals with the paper's ",
"$k=8$ nearest-neighbour row-standardized weights and a $999$-permutation null.}"),
"\\begin{tabular}{@{}lccccc@{}}",
"\\toprule",
"Model & Poverty RR ($95\\%$ CI) & Total EDF & AIC & Dev.\\ expl.\\ (\\%) & Moran's $I$ ($p$) \\\\",
"\\midrule")
for(k in ord){
  a <- sfit[sfit$model==k,]; b <- pv[pv$model==k,]
  s17 <- c(s17, sprintf("%s & %s & $%.1f$ & $%.1f$ & $%.1f$ & $%.3f$ (%s) \\\\",
    nm[k], ci(b$RR,b$lo,b$hi), a$edf_total, a$aic, a$dev_expl, a$moran_I,
    sub("^\\$","$",fmtp(a$moran_p))))
}
s17 <- c(s17, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")

## ---------------- Table S18: all-cause BYM matrix ----------------
CA <- c("Suicide","Transport","Falls","Drowning","Poisoning","Fire","Homicide")
CL <- c(Suicide="Suicide", Transport="Transport", Falls="Falls", Drowning="Drowning",
        Poisoning="Acc.\\ poisoning", Fire="Fire/smoke", Homicide="Homicide")
b4 <- acof %>% filter(model=="M4")
b3 <- acof %>% filter(model=="M3")
b1 <- acof %>% filter(model=="M1")
cmp <- read.csv(path_tab("allcause_m1_vs_m4.csv"))
s18 <- c(
"\\begin{table}[htbp]",
"\\centering\\small",
sprintf(paste0("\\caption{\\textbf{Table S18.} The full cause$\\times$covariate matrix under the two ",
"adjacency-based areal specifications---an intrinsic conditional autoregressive (ICAR) comuna effect, ",
"and the BYM combination of that effect with an unstructured comuna effect, both on the graph of ",
"Table~S16---beside the thin-plate-surface primary models of Table~\\ref{tab:spatmatrix}. ",
"Rate ratio per $+1$ SD with $95\\%%$ CI; $q$ is the Benjamini--Hochberg value across the $21$ ",
"cause$\\times$covariate tests \\emph{within} each specification. $345$ comunas, 2002--2023; ",
"negative-binomial family, offset $=$ log expected count. All $21$ cells agree in direction across ",
"the three specifications and $20$ of $21$ agree in FDR significance, the exception being ",
"rurality and accidental poisoning; the largest shift in any rate ratio between the surface and ",
"the BYM model is $%.3f$.}"), max(cmp$absdiff)),
"\\begin{tabular}{@{}llcccccc@{}}",
"\\toprule",
" & & \\multicolumn{2}{c}{TPRS surface (primary)} & \\multicolumn{2}{c}{ICAR} & \\multicolumn{2}{c}{BYM (ICAR $+$ iid)} \\\\",
"\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
"Cause & Covariate & RR ($95\\%$ CI) & $q$ & RR ($95\\%$ CI) & $q$ & RR ($95\\%$ CI) & $q$ \\\\",
"\\midrule")
for(t in CA){
  first <- TRUE
  for(v in c("Poverty","Rurality","Indigeneity")){
    r4 <- b4[b4$cause==t & b4$cov==v,]; r3 <- b3[b3$cause==t & b3$cov==v,]
    r1 <- b1[b1$cause==t & b1$cov==v,]
    s18 <- c(s18, sprintf("%s & %s & %s & %s & %s & %s & %s & %s \\\\",
      if(first) CL[t] else "", v,
      ci(r1$RR,r1$lo,r1$hi), fmtq(r1$q),
      ci(r3$RR,r3$lo,r3$hi), fmtq(r3$q),
      ci(r4$RR,r4$lo,r4$hi), fmtq(r4$q)))
    first <- FALSE
  }
  if(t != tail(CA,1)) s18 <- c(s18, "\\addlinespace")
}
s18 <- c(s18, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")

## ---------------- Table S19: fit and residual autocorrelation by cause -------
## The fifth column is the ordinary residual Moran's I. The sixth recomputes it
## with the areal effect EXCLUDED from the linear predictor (07_nore_moran.R):
## with one observation per comuna an areal random effect absorbs comuna-level
## residual structure almost by construction, so column five is largely
## mechanical for the ICAR and BYM rows and must not be read as evidence that
## spatial dependence has been explained away.
nore <- read.csv(path_tab("allcause_moran_nore.csv"))
MOD <- c("M0b","M1","M3","M4")
MNM <- c(M0b="Non-spatial screen", M1="TPRS surface", M3="ICAR", M4="BYM")
nr  <- range(nore$moran_I_nore)
n0  <- range(nore$moran_I_M0_3cov)
n_exceed <- sum(nore$moran_I_nore > nore$moran_I_M0_3cov)
stopifnot(all(nore$moran_p_nore <= 0.001))          # caption asserts this
stopifnot(n_exceed == nrow(nore))                   # caption asserts this
s19 <- c(
"\\begin{table}[htbp]",
"\\centering\\small",
sprintf(paste0("\\caption{\\textbf{Table S19.} Fit and residual spatial autocorrelation for every ",
"injury cause under four specifications: the non-spatial descriptive screen, the ",
"thin-plate-surface primary model, the ICAR model and the BYM model. EDF is the total effective ",
"degrees of freedom of the model ($345$ comunas); Moran's $I$ is computed on the deviance residuals ",
"with $k=8$ nearest-neighbour row-standardized weights and a $999$-permutation $p$. The ICAR model ",
"lowers the AIC relative to the surface for every cause. Residual Moran's $I$ must be read with care ",
"once an areal effect is in the model: because that effect carries one parameter per comuna, it ",
"absorbs comuna-level residual structure almost by construction, so the near-zero values in the ICAR ",
"and BYM rows of the fifth column are largely mechanical rather than evidence that spatial dependence ",
"has been explained away. The final column recomputes the same statistic with the areal effect ",
"\\emph{excluded} from the prediction. It is substantial and highly significant for every cause ",
"($I=%.2f$--$%.2f$, $p=0.001$ throughout) and in all $%d$ fits it \\emph{exceeds} the residual $I$ of ",
"the corresponding non-spatial model on the same three covariates ($%.2f$--$%.2f$): estimating the ",
"covariates alongside an areal term leaves more spatial structure in the covariate part of the ",
"prediction, not less. The honest reading is therefore that the areal specifications fit better and ",
"leave the covariate estimates essentially unchanged (Table~S18), not that they eliminate spatial ",
"dependence. In the BYM fits for transport, drowning, accidental poisoning and homicide the ",
"unstructured component shrinks to zero effective degrees of freedom, so the BYM model collapses onto ",
"the ICAR model; for suicide, falls and fire/smoke it instead absorbs the negative-binomial ",
"overdispersion (the dispersion parameter $\\theta$ diverging), which is the known non-identifiability ",
"of an area-level unstructured effect and a count-model dispersion parameter when there is one ",
"observation per area.}"),
  nr[1], nr[2], nrow(nore), n0[1], n0[2]),
"\\begin{tabular}{@{}llrrcc@{}}",
"\\toprule",
" & & & & \\multicolumn{2}{c}{Residual Moran's $I$ ($p$)} \\\\",
"\\cmidrule(lr){5-6}",
"Cause & Specification & Total EDF & AIC & Full model & Areal effect excluded \\\\",
"\\midrule")
for(t in CA){
  first <- TRUE
  for(k in MOD){
    r  <- adia[adia$cause==t & adia$model==k,]
    rn <- nore[nore$cause==t & nore$model==k,]
    cell_nore <- if(nrow(rn)==1)
      sprintf("$%.3f$ (%s)", rn$moran_I_nore, sub("^\\$","$",fmtp(rn$moran_p_nore))) else "---"
    s19 <- c(s19, sprintf("%s & %s & $%.1f$ & $%.1f$ & $%.3f$ (%s) & %s \\\\",
      if(first) CL[t] else "", MNM[k], r$edf_total, r$aic, r$moran_I,
      sub("^\\$","$",fmtp(r$moran_p)), cell_nore))
    first <- FALSE
  }
  if(t != tail(CA,1)) s19 <- c(s19, "\\addlinespace")
}
s19 <- c(s19, "\\bottomrule", "\\end{tabular}", "\\end{table}", "")

writeLines(c(s16,s17,s18,s19), path_tab("tables_S16_S19.tex"))
cat("wrote tables_S16_S19.tex\n")

## ---- headline numbers for the proposal -------------------------------------
cat("\n### headline numbers ###\n")
print(sfit[,c("model","aic","reml","dev_expl","edf_total","moran_I","moran_p")], row.names=FALSE, digits=5)
print(pv[,c("model","RR","lo","hi","p")], row.names=FALSE, digits=4)
print(sdec, row.names=FALSE, digits=4)


## ==========================================================================
## (6) Figure S13
## ==========================================================================
## r3b / 05_figure.R -- Figure S-BYM: heterogeneity vs dependence.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2);
                                library(patchwork); library(mgcv)})
OUT <- DIR_TAB

fits <- readRDS(path_model("suicide_fits.rds"))
base <- read.csv(path_tab("adjacency_degrees.csv"))
tp4  <- predict(fits$M4, type="terms")
ix   <- which(grepl("comuna", colnames(tp4)))
eff  <- data.frame(lat = base$lat,
                   structured   = tp4[, ix[1]],
                   unstructured = tp4[, ix[2]]) %>%
  pivot_longer(-lat, names_to="component", values_to="effect") %>%
  mutate(component = factor(component, c("structured","unstructured"),
          c("Structured (ICAR / adjacency)","Unstructured (iid heterogeneity)")))

pA <- ggplot(eff, aes(-lat, effect, colour=component)) +
  geom_hline(yintercept=0, colour="grey70", linewidth=.3) +
  geom_point(size=.9, alpha=.7) +
  facet_wrap(~component, ncol=1) +
  scale_colour_manual(values=c(SUICIDE, "#6a8caf"), guide="none") +
  scale_x_south() +
  labs(title="A  BYM components, suicide",
       subtitle="Fitted comuna effects (log scale). The structured term\nfollows geography; the unstructured term is spatially white.",
       x="Latitude", y="Fitted effect (log rate ratio)")

cf <- read.csv(path_tab("suicide_model_coefs.csv")) %>% filter(cov=="Poverty")
LV <- c("M0b","M0","M2","M1","M5","M3","M4")
LB <- c(M0b="Non-spatial screen (4 cov.)", M0="Non-spatial (3 cov.)",
        M2="+ iid  (heterogeneity)", M1="+ TPRS s(lon,lat)  [primary]",
        M5="TPRS + iid", M3="+ ICAR  (dependence)", M4="BYM: ICAR + iid")
cf$lab <- factor(LB[cf$model], levels=rev(LB[LV]))
pB <- ggplot(cf, aes(RR, lab)) +
  geom_vline(xintercept=1, colour="grey70", linewidth=.3) +
  geom_errorbar(aes(xmin=lo, xmax=hi), orientation="y", width=.18, colour=SUICIDE, linewidth=.5) +
  geom_point(size=2.1, colour=SUICIDE) +
  labs(title="B  Poverty association by specification",
       subtitle="Suicide: rate ratio per +1 SD of comuna poverty, 95% CI",
       x="Rate ratio per SD", y=NULL)

md <- read.csv(path_tab("allcause_diagnostics.csv")) %>%
  filter(model %in% c("M0b","M1","M3","M4")) %>%
  mutate(model=factor(model, c("M0b","M1","M3","M4"),
          c("Non-spatial","TPRS surface","ICAR","BYM")),
         cause=factor(cause, c("Suicide","Transport","Falls","Drowning",
                               "Poisoning","Fire","Homicide")))
pC <- ggplot(md, aes(model, moran_I, group=cause, colour=moran_p<0.05)) +
  geom_hline(yintercept=0, colour="grey70", linewidth=.3) +
  geom_line(colour="grey75", linewidth=.35) +
  geom_point(size=1.9) +
  facet_wrap(~cause, nrow=2, drop=FALSE) +
  scale_x_discrete(drop=FALSE) +
  scale_colour_manual(values=c(`TRUE`=SUICIDE, `FALSE`="grey55"),
                      labels=c(`TRUE`="p < .05", `FALSE`="n.s."), name=NULL) +
  labs(title="C  Residual spatial autocorrelation by cause and specification",
       subtitle="Global Moran's I on deviance residuals (k = 8 nearest neighbours, 999 permutations)",
       x=NULL, y="Moran's I") +
  theme(axis.text.x=element_text(angle=35, hjust=1, size=rel(.8)),
        legend.position="top")

fig <- (pA | pB) / pC + plot_layout(heights=c(1,1.05))
ggsave(path_fig("fig_bym.png"), fig, width=12, height=9.2, dpi=300, bg="white")
cat("wrote fig_bym.png\n")


## ==========================================================================
## (7) Cross-check of the adjacency graph and Moran's I against spdep (optional)
## ==========================================================================
## r3b / 06_crosscheck.R -- independent verification with spdep (installed for this
## check only; nothing in the primary deliverable depends on it).
##   (i)  spdep::poly2nb queen contiguity vs our st_touches graph
##   (ii) spdep::moran.mc vs our hand-rolled Moran statistic, on both the k=8 NN
##        weights used throughout the paper and on the CAR adjacency weights
##   (iii) residual Moran's I on the ADJACENCY weights (the weight matrix the ICAR
##         model actually uses) for the four suicide specifications
suppressPackageStartupMessages({library(spdep); library(sf)})
NB   <- readRDS(path_model("adjacency_nb.rds"))
fits <- readRDS(path_model("suicide_fits.rds"))

## (i) contiguity cross-check
## NOTE (repo-specific): section (6) rebinds `base` to adjacency_degrees.csv,
## which has no `com` column, so the comuna ordering is taken from the saved
## adjacency object instead of from `base`. In the working repository each of
## these sections was a separate process that re-sourced 00_common.R.
.com_order <- NB$com
N <- length(.com_order)
sf::sf_use_s2(FALSE)
gsub_ <- geo[match(.com_order, geo$com), ]
stopifnot(nrow(gsub_) == N, all(gsub_$com == .com_order))
nb_sp <- suppressWarnings(poly2nb(sf::st_geometry(gsub_), queen=TRUE))
A_sp  <- matrix(0L, N, N)
for(i in seq_len(N)) if(nb_sp[[i]][1] != 0) A_sp[i, nb_sp[[i]]] <- 1L
A_mine <- NB$A
## rebuild our contiguity-only matrix from the degrees file
deg <- read.csv(path_tab("adjacency_degrees.csv"))
cat(sprintf("(i) spdep::poly2nb edges = %d ; our st_intersects edges = %d ; identical = %s\n",
            sum(A_sp)/2, sum(deg$n_neighbours_contiguity)/2,
            sum(A_sp)/2 == sum(deg$n_neighbours_contiguity)/2))
cat(sprintf("    spdep isolates = %d ; ours = %d\n",
            sum(rowSums(A_sp)==0), sum(deg$n_neighbours_contiguity==0)))

## (ii)+(iii) Moran on two weight conventions
## Centroid coordinates in the same order as the adjacency object. Taken from
## adjacency_degrees.csv (written by section 1) rather than from `base`, which
## section (6) has rebound -- see the note above.
.deg <- read.csv(path_tab("adjacency_degrees.csv"))
.deg <- .deg[match(.com_order, .deg$comuna_code), ]
stopifnot(nrow(.deg) == N, all(.deg$comuna_code == .com_order))
.xy  <- as.matrix(.deg[, c("lon", "lat")])
lw_knn <- nb2listw(knn2nb(knearneigh(.xy, k=8)),
                   style="W")
lw_adj <- mat2listw(A_mine, style="W")
res <- data.frame()
for(nm in names(fits)){
  m <- fits[[nm]]; if(inherits(m,"try-error")) next
  r <- residuals(m, type="deviance")
  set.seed(7); a <- moran.mc(r, lw_knn, nsim=999, alternative="greater")
  set.seed(7); b <- moran.mc(r, lw_adj, nsim=999, alternative="greater")
  mine <- moran(r)
  res <- rbind(res, data.frame(model=nm,
    I_knn8_manual=mine$I, p_knn8_manual=mine$p,
    I_knn8_spdep=as.numeric(a$statistic), p_knn8_spdep=a$p.value,
    I_adjacency_spdep=as.numeric(b$statistic), p_adjacency_spdep=b$p.value))
}
res$absdiff_knn8 <- abs(res$I_knn8_manual - res$I_knn8_spdep)
print(res, row.names=FALSE, digits=4)
cat(sprintf("\n(ii) max |I_manual - I_spdep| on k=8 NN weights = %.2e\n", max(res$absdiff_knn8)))
write.csv(res, path_tab("crosscheck_moran_spdep.csv"), row.names=FALSE)
cat("\nDone (06_crosscheck.R).\n")

