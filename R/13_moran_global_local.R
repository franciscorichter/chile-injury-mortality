#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 13_moran_global_local.R   (LISA v3 — recomputed against the BYM surface)
##
## PAPER RESULTS PRODUCED  (final manuscript)
##   * Figure 5 (fig:lisa) — data layer; the map is drawn by R/50_figures.R.
##   * Table S23 — LISA cluster counts per surface. Against the FINAL Figure 1
##       surface (BYM, data/derived/comuna_stab_rate_bym.csv) the global Moran's
##       I is 0.572 and the significant clusters are 22 High-High / 61 Low-Low,
##       replacing the 0.928 and 92/82 of the superseded thin-plate surface.
##   * Table S24 — the comunas forming each significant local cluster.
##   * The global Moran's I cross-check of the suicide model residuals
##       (non-spatial screen 0.172; primary spatial model 0.095), computed with
##       the identical k=8 row-standardized weights, 999 permutations, seed 7.
##
## Four surfaces are analysed: crude comuna SMR, the stabilized BYM rate mapped
## in Figure 1, and the deviance residuals of the suicide models before and
## after spatial adjustment.
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates,
##                        comuna_stab_rate_bym}.csv ; chilemapas geometry
##          comuna_stab_rate_bym.csv is written by R/16_figure1_surface.R
## OUTPUTS  outputs/tables/lisa_comuna_v3.csv, lisa_summary_v3.csv,
##          lisa_global_check_v3.csv, lisa_clusters_named_v3.csv,
##          lisa_clusters_by_region_v3.csv
##
## MUST RUN AFTER R/16. About 1-2 minutes (9,999 conditional permutations).
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## Local Moran (LISA) v3, computed against the BYM Figure-1 surface
## ==========================================================================
# r3c / R3C3 --- LOCAL Moran's I (LISA) for the Chile injury-mortality paper.
#
# Reviewer 3, comment 3 asks for local spatial contrasts, not only the global
# statistic. spdep is not installed in this environment, so the local statistic
# is implemented directly, using EXACTLY the weight convention already used for
# the global statistic in multiyear/moran_manual.R and revision1/rc2/spatial_models.R:
#
#     k = 8 nearest neighbours on comuna centroids (degrees), row-standardized,
#     999 permutations, seed 7.
#
# Local Moran (Anselin 1995):  I_i = z_i * sum_j w_ij z_j
#   with z_i = (x_i - xbar) / sqrt( sum_i (x_i - xbar)^2 / n )   [denominator n],
#   so that mean_i(I_i) equals the global Moran's I of the same variable/weights.
#
# Inference: CONDITIONAL permutation. Value i is held fixed and the remaining
# n-1 values are permuted; because the weights are row-standardized kNN with
# k = 8 equal weights, the permuted spatial lag of i is the mean of 8 values
# drawn without replacement from the other n-1. 9,999 permutations per comuna
# (the GLOBAL statistic keeps the paper's 999 for exact comparability with
# rc2/spatial_models.R; the local test needs the finer p-value resolution so
# that Benjamini-Hochberg across 345 tests is not floored by 1/(1+999)).
# Two-sided pseudo p-value by the folded rule
#     p = 2 * (1 + #{ I_perm at least as extreme on the observed side }) / (1 + m),
# capped at 1. Multiplicity across the 345 comunas is controlled by
# Benjamini-Hochberg FDR (q < 0.05).
#
# Cluster classification (only for comunas with q < 0.05):
#   HH  z_i > 0 and lag_i > 0    LL  z_i < 0 and lag_i < 0
#   HL  z_i > 0 and lag_i < 0    LH  z_i < 0 and lag_i > 0
#
# Four surfaces are analysed:
#   raw_smr    crude comuna SMR = observed / age-expected suicide deaths (unsmoothed)
#   stab_rate  empirical-Bayes stabilized comuna age-standardized rate --- the exact
#              quantity mapped in Figure 1 (comuna_stab_rate.csv, stabilized_rates.R)
#   resid_ns   deviance residuals, NON-spatial 4-covariate suicide screen  [BEFORE]
#   resid_sp   deviance residuals, PRIMARY spatially adjusted suicide model [AFTER]
#
# Outputs (revision1/r3c/):
#   lisa_comuna.csv          per-comuna LISA for all four surfaces (named comunas/regions)
#   lisa_summary.csv         counts per cluster category per surface + global I
#   lisa_clusters_named.csv  the significant clusters, named, grouped by region
#   lisa_global_check.csv    mean(I_i) vs the global permutation Moran's I (consistency)
suppressPackageStartupMessages({
  library(dplyr); library(mgcv); library(sf); library(chilemapas)
})
OUT <- DIR_TAB; SUF <- "_v3"   # outputs are the v3 (BYM-surface) LISA run
y0 <- 2002; y1 <- 2023

## ---------------------------------------------------------------- 1. data
## identical pipeline to revision1/rc2/spatial_models.R (suicide only)
D   <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
cs  <- read.csv(path_derived("comuna_suicide.csv"))[, c("com","lat","lon")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"
Dw  <- D %>% filter(year>=y0, year<=y1, cause=="Suicide"); Pw <- P %>% filter(year>=y0, year<=y1)
py  <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop), .groups="drop")
Pg  <- py %>% group_by(g) %>% summarise(Pg=sum(py), .groups="drop")
dcg <- Dw %>% group_by(com,g) %>% summarise(dn=sum(deaths), .groups="drop")
natr<- dcg %>% group_by(g) %>% summarise(Dn=sum(dn), .groups="drop") %>%
       left_join(Pg, by="g") %>% mutate(rate=Dn/Pg)
expc<- py %>% left_join(natr, by="g") %>% mutate(e=py*rate) %>%
       group_by(com) %>% summarise(expected=sum(e,na.rm=TRUE), .groups="drop")
dcc <- Dw %>% group_by(com) %>% summarise(deaths=sum(deaths), .groups="drop")

## centroids from chilemapas, projected then back-transformed (rc2 convention)
geo <- sf::st_as_sf(chilemapas::mapa_comunas); geo$com <- as.integer(geo$codigo_comuna)
gp  <- sf::st_transform(geo, 32719)
ctp <- sf::st_centroid(sf::st_geometry(gp))
ctg <- sf::st_coordinates(sf::st_transform(ctp, 4674))
cen <- data.frame(com=geo$com, LON=ctg[,1], LAT=ctg[,2])

nm  <- chilemapas::codigos_territoriales %>%
       transmute(com=as.integer(codigo_comuna), comuna=nombre_comuna,
                 provincia=nombre_provincia, region=nombre_region)

base <- cs %>%
  left_join(cov[, c("com","poverty_rate","pct_rural","pct_indigenous")], by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate) & !is.na(pct_rural) & !is.na(pct_indigenous)) %>%
  mutate(zPov=scale(poverty_rate)[,1], zLat=scale(abslat)[,1],
         zRur=scale(pct_rural)[,1],   zInd=scale(pct_indigenous)[,1]) %>%
  left_join(cen, by="com") %>% left_join(nm, by="com") %>%
  left_join(dcc, by="com") %>% left_join(expc, by="com") %>%
  mutate(deaths=ifelse(is.na(deaths), 0, deaths),
         expected=ifelse(is.na(expected)|expected<=0, 1e-4, expected))
stopifnot(!any(is.na(base$LON)))
n <- nrow(base); cat(sprintf("N comunas = %d\n", n))

## Figure 1 quantity: empirical-Bayes stabilized comuna ASR
stab <- read.csv(path_derived("comuna_stab_rate_bym.csv"))
base <- base %>% left_join(stab, by="com")
cat(sprintf("stabilized rate available for %d of %d comunas\n", sum(!is.na(base$rate)), n))

## ---------------------------------------------------- 2. spatial weights (k=8)
xy <- as.matrix(base[, c("LON","LAT")])
Dm <- as.matrix(dist(xy))
K  <- 8
NB <- t(apply(Dm, 1, function(d) order(d)[2:(K+1)]))     # n x 8 neighbour indices
W  <- matrix(0, n, n); for (i in 1:n) W[i, NB[i,]] <- 1/K

## ---------------------------------------------- 3. global Moran (999 perms)
moran_global <- function(x, nsim=999){
  xc <- x - mean(x)
  I  <- (n/sum(W)) * sum(W * outer(xc, xc)) / sum(xc^2)
  set.seed(7)
  perm <- replicate(nsim, { p <- sample(xc); (n/sum(W))*sum(W*outer(p,p))/sum(p^2) })
  c(I=I, p=(1+sum(perm >= I))/(1+nsim))
}

## ------------------------------------------------------ 4. local Moran (LISA)
## Conditional permutation, exact and vectorized. A uniform random permutation of
## 1..n, restricted to the entries != i, is a uniform random ordering of the other
## n-1 units; so the first K entries of a random permutation, with i deleted if it
## occurs among the first K+1, are an exact draw of K neighbours without
## replacement from z[-i]. One permutation matrix is drawn once and reused for
## every comuna (each column block is still exchangeable given i).
NSIM <- 9999
set.seed(7)
PM <- t(replicate(NSIM, sample.int(n, K+1)))          # NSIM x (K+1)

lisa <- function(x, nsim=NSIM){
  xc <- x - mean(x)
  z  <- xc / sqrt(sum(xc^2)/n)                       # denominator n -> mean(I_i)=I
  lag <- rowMeans(matrix(z[NB], nrow=n))             # row-standardized k=8 lag
  Ii  <- z * lag
  zp  <- matrix(z[PM], nrow=nsim)                    # nsim x (K+1) permuted values
  tK  <- rowSums(zp[, 1:K, drop=FALSE])
  tK1 <- tK + zp[, K+1]
  pv <- numeric(n)
  for (i in 1:n){
    inK  <- rowSums(PM[, 1:K, drop=FALSE] == i) > 0  # is i among the first K?
    s    <- ifelse(inK, tK1 - z[i], tK)              # sum of K neighbours != i
    Ip   <- z[i] * (s / K)                           # permuted local Moran
    ge   <- (1 + sum(Ip >= Ii[i]))/(1 + nsim)
    le   <- (1 + sum(Ip <= Ii[i]))/(1 + nsim)
    pv[i]<- min(1, 2*min(ge, le))                    # folded two-sided
  }
  q   <- p.adjust(pv, "BH")
  cls <- ifelse(q >= 0.05, "Not significant",
         ifelse(z > 0 & lag > 0, "High-High",
         ifelse(z < 0 & lag < 0, "Low-Low",
         ifelse(z > 0 & lag < 0, "High-Low", "Low-High"))))
  data.frame(z=z, lag=lag, Ii=Ii, p=pv, q=q, cluster=cls)
}

## ------------------------------------------------------------- 5. the surfaces
## crude SMR (unsmoothed outcome)
base$raw_smr <- base$deaths / base$expected
## models (rc2 specification, suicide)
m_ns <- gam(deaths ~ zPov + zLat + zRur + zInd + offset(log(expected)),
            family=nb(), data=base)
m_sp <- gam(deaths ~ zPov + zRur + zInd + s(LON, LAT, bs="tp", k=100) + offset(log(expected)),
            family=nb(), data=base, method="REML")
base$resid_ns <- residuals(m_ns, type="deviance")
base$resid_sp <- residuals(m_sp, type="deviance")
cat(sprintf("non-spatial screen: dev.expl %.1f%%   primary spatial: dev.expl %.1f%%, s() edf %.1f\n",
            summary(m_ns)$dev.expl*100, summary(m_sp)$dev.expl*100,
            summary(m_sp)$s.table["s(LON,LAT)","edf"]))

SURF <- list(raw_smr   = base$raw_smr,
             stab_rate = base$rate,
             resid_ns  = base$resid_ns,
             resid_sp  = base$resid_sp)
LABEL <- c(raw_smr   = "Crude comuna SMR (observed/expected)",
           stab_rate = "Stabilized age-standardized rate (Figure 1 surface)",
           resid_ns  = "Deviance residuals, non-spatial screen (BEFORE)",
           resid_sp  = "Deviance residuals, primary spatial model (AFTER)")

res <- base %>% select(com, comuna, provincia, region, LON, LAT, deaths, expected)
summ <- list(); gcheck <- list()
for (s in names(SURF)){
  x <- SURF[[s]]
  stopifnot(!any(is.na(x)))
  L <- lisa(x)
  res[[paste0("z_",s)]]   <- L$z
  res[[paste0("lag_",s)]] <- L$lag
  res[[paste0("Ii_",s)]]  <- L$Ii
  res[[paste0("p_",s)]]   <- L$p
  res[[paste0("q_",s)]]   <- L$q
  res[[paste0("cl_",s)]]  <- L$cluster
  g <- moran_global(x)
  cnt <- table(factor(L$cluster,
          levels=c("High-High","Low-Low","High-Low","Low-High","Not significant")))
  summ[[s]] <- data.frame(surface=s, label=unname(LABEL[s]),
      global_I=unname(g["I"]), global_p=unname(g["p"]),
      HH=cnt[["High-High"]], LL=cnt[["Low-Low"]], HL=cnt[["High-Low"]],
      LH=cnt[["Low-High"]], NS=cnt[["Not significant"]],
      n_sig=n-cnt[["Not significant"]],
      n_sig_uncorrected=sum(L$p<0.05), expected_by_chance=0.05*n,
      min_p=min(L$p), min_q=min(L$q))
  gcheck[[s]] <- data.frame(surface=s, mean_Ii=mean(L$Ii), global_I=unname(g["I"]))
  cat(sprintf("%-10s global I=%+.3f (p=%.3f)  HH=%d LL=%d HL=%d LH=%d ns=%d\n",
      s, g["I"], g["p"], cnt[["High-High"]], cnt[["Low-Low"]],
      cnt[["High-Low"]], cnt[["Low-High"]], cnt[["Not significant"]]))
}
SUM <- bind_rows(summ); GC <- bind_rows(gcheck)
write.csv(res,  path_tab(paste0("lisa_comuna",SUF,".csv")), row.names=FALSE)
write.csv(SUM,  path_tab(paste0("lisa_summary",SUF,".csv")), row.names=FALSE)
write.csv(GC,   path_tab(paste0("lisa_global_check",SUF,".csv")), row.names=FALSE)

## ---------------------------------------------- 6. named clusters, by region
named <- bind_rows(lapply(names(SURF), function(s){
  cl <- res[[paste0("cl_",s)]]
  data.frame(surface=s, com=res$com, comuna=res$comuna, provincia=res$provincia,
             region=res$region, cluster=cl,
             Ii=res[[paste0("Ii_",s)]], q=res[[paste0("q_",s)]],
             deaths=res$deaths, expected=round(res$expected,1),
             smr=round(res$deaths/res$expected,2)) %>%
    filter(cluster != "Not significant") %>% arrange(cluster, region, comuna)
}))
write.csv(named, path_tab(paste0("lisa_clusters_named",SUF,".csv")), row.names=FALSE)

## region-level tallies of the significant clusters
reg <- named %>% count(surface, cluster, region, name="n_comunas") %>%
  arrange(surface, cluster, desc(n_comunas))
write.csv(reg, path_tab(paste0("lisa_clusters_by_region",SUF,".csv")), row.names=FALSE)

cat("\n=== significant clusters by region ===\n")
for (s in names(SURF)){
  cat(sprintf("\n-- %s (%s)\n", s, LABEL[s]))
  sub <- reg[reg$surface==s,]
  if (!nrow(sub)) { cat("   (none)\n"); next }
  for (cl in unique(sub$cluster)){
    r <- sub[sub$cluster==cl,]
    cat(sprintf("   %-10s : %s\n", cl,
        paste(sprintf("%s (%d)", r$region, r$n_comunas), collapse=", ")))
  }
}
cat("\n=== consistency check mean(I_i) vs global I ===\n"); print(GC, row.names=FALSE)
cat("\nDone.\n")

