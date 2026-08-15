#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 50_figures.R  — the manuscript figures not produced by their analysis script
##
## PAPER FIGURES PRODUCED HERE
##   * Figure 1   fig_horizontal_chile_v2.png  (Chile laid along its latitude)
##   * Figure 4   fig_matrix_spatial.png       (spatially adjusted matrix)
##   * Figure S11 fig_covariate_matrix.png     (non-spatial descriptive matrix)
##   * Figure S12 fig_undetermined.png         (undetermined-intent deaths)
##   * Figure S9  fig_sex_effects.png          (exploratory sex-stratified model)
##   * fig_poverty_waves.png                   (covariate timing, supports S9)
##   * fig_lisa_clusters.png                   (LISA map, r3 round — see RESULTS_MAP)
##   * Figures S1-S3 fig_eda_*.png             (RAW-DATA GATED, last section)
##
## FIGURES PRODUCED ELSEWHERE
##   Figure 2 (fig_covariates.png)    : see the note in the last section below
##   Figure 3 (fig_concept)           : TikZ, drawn inline in paper_bmc.tex
##   Figure 5 / Figure S10            : R/14_focal_suicide_model.R
##   Figure 6 (fig_seasonality_model) : R/22_seasonality_harmonic.R
##
## INPUTS   the derived data plus the outputs/tables/ CSVs written by R/09,
##          R/10, R/13 and R/21. Run those first (run_all.R does).
## OUTPUTS  outputs/figures/*.png
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## Figure 1 — Chile laid along its latitude
## ==========================================================================
# AC2 accessibility redesign of Figure 1 (fig_horizontal_chile.png -> fig_horizontal_chile_v2.png).
# Derived from fig_horizontal_chile.R; analysis pipeline unchanged. Changes are presentational only:
#   - cause curves distinguished by LINETYPE + DIRECT END-OF-LINE LABELS (ggrepel), not colour alone
#   - colourblind-safe Okabe-Ito palette for the curves and background points
#   - background comuna points at substantially higher contrast (alpha 0.08 -> 0.30, larger)
#   - legend removed (labels are direct); map colourbar unchanged (sequential, luminance-monotone)
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(sf); library(mgcv)
  library(chilemapas); library(patchwork); library(ggrepel)
})
sf_use_s2(FALSE)

YRS <- 2002:2023
nyr <- length(YRS)

## ---------- comuna-level deaths by external cause (panel) — unchanged ----------
deaths <- read.csv(path_derived("deaths_long.csv"))
pop    <- read.csv(path_derived("pop_long.csv"))

relab <- c(Suicide="Suicide", Transport="Transport", Falls="Falls",
           Drowning="Drowning", Poisoning="Accidental poisoning",
           Fire="Fire/smoke", Homicide="Homicide")
dc <- deaths %>% filter(year %in% YRS, cause %in% names(relab)) %>%
  mutate(cause=unname(relab[cause])) %>%
  group_by(cause, com) %>% summarise(deaths=sum(deaths), .groups="drop")

ppy <- pop %>% filter(year %in% YRS) %>% group_by(com) %>%
  summarise(py=sum(pop), .groups="drop")

cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat")]
causes <- c("Suicide","Falls","Drowning","Fire/smoke","Accidental poisoning","Transport","Homicide")
cc <- expand.grid(cause=causes, com=cs$com) %>%
  left_join(dc, by=c("cause","com")) %>%
  left_join(cs, by="com") %>%
  left_join(ppy, by="com") %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths), south=-lat,
         rate=deaths/py*1e5, cause=factor(cause, levels=causes)) %>%
  filter(!is.na(py) & py>0)

## smooth each cause vs latitude (quasi-Poisson GAM, person-year offset) — unchanged
grid <- data.frame(south=seq(min(cc$south),max(cc$south),length=250), py=1e5*nyr)
pred <- bind_rows(lapply(causes, function(k){
  m <- gam(deaths ~ s(south,k=6) + offset(log(py)), family=quasipoisson, data=subset(cc,cause==k))
  g <- grid; p <- predict(m,g)
  data.frame(south=g$south, cause=k, rate=exp(p)/nyr)
}))
pred$cause <- factor(pred$cause, levels=causes)

## ---------- NEW: Okabe-Ito colourblind-safe palette + linetypes ----------
PAL_OI <- c("Suicide"="#000000",              # black: the signature cause
            "Drowning"="#0072B2",             # blue
            "Fire/smoke"="#D55E00",           # vermillion
            "Accidental poisoning"="#E69F00", # orange
            "Transport"="#56B4E9",            # sky blue
            "Homicide"="#CC79A7",             # reddish purple
            "Falls"="#009E73")                # bluish green
LTY <- c("Suicide"="solid", "Falls"="dotted", "Drowning"="longdash",
         "Fire/smoke"="dashed", "Accidental poisoning"="dotdash",
         "Transport"="twodash", "Homicide"="31")   # "31": long dash-short gap
LWD <- c("Suicide"=1.6, "Falls"=0.9, "Drowning"=1.0, "Fire/smoke"=1.0,
         "Accidental poisoning"=1.0, "Transport"=1.0, "Homicide"=1.0)

## ---------- rotated (horizontal) Chile map — unchanged apart from theme ----------
geo <- sf::st_as_sf(chilemapas::mapa_comunas); geo$com <- as.integer(geo$codigo_comuna)
crate <- read.csv(path_derived("comuna_stab_rate.csv"))   # empirical-Bayes stabilized comuna ASR (stabilized_rates.R)
geo <- left_join(geo, crate, by="com")
geo <- st_transform(geo, 4326)
geo <- suppressWarnings(st_crop(geo, xmin=-76, xmax=-66, ymin=-56, ymax=-17))  # mainland
geo <- suppressWarnings(st_cast(st_collection_extract(geo, "POLYGON"), "MULTIPOLYGON"))
geo <- geo %>% group_by(com, rate) %>% summarise(.groups="drop")
rot <- st_geometry(geo) * matrix(c(0,-1,1,0), 2, 2)
co <- st_coordinates(rot); nc <- ncol(co)
mp <- data.frame(X=co[,1], Y=co[,2],
                 grp=do.call(paste, c(as.data.frame(co[,3:nc,drop=FALSE]), sep="_")),
                 rate=pmin(geo$rate[co[,nc]], 25))
XR <- c(min(cc$south)-0.5, max(cc$south)+0.5)

p_map <- ggplot(mp, aes(X, Y, group=grp, fill=rate)) +
  geom_polygon(colour="grey85", linewidth=0.05) +
  scale_fill_gradientn(colours=SEQ_RED, name="Age-standardized\nsuicide rate / 100k", na.value="grey88",
                       guide=guide_colourbar(title.position="top", title.hjust=0)) +
  coord_cartesian(xlim=XR, expand=FALSE) +
  labs(title="The geography of injury death along Chile") +
  theme_void(base_size=11) +
  theme(plot.title=element_text(face="bold", hjust=0, colour=INK, margin=margin(b=2)),
        legend.position="top", legend.justification="left", legend.direction="horizontal",
        legend.key.width=unit(0.9,"cm"), legend.key.height=unit(0.2,"cm"),
        legend.title=element_text(size=7.5), legend.text=element_text(size=7),
        legend.margin=margin(2,0,0,2),
        plot.margin=margin(4,6,0,6))

## ---------- NEW: direct end-of-line labels ----------
lab <- pred %>% group_by(cause) %>% slice_max(south, n=1) %>% ungroup() %>%
  mutate(label=as.character(cause))

p_cur <- ggplot(pred, aes(south, rate, colour=cause)) +
  geom_point(data=cc, aes(south, rate, colour=cause), alpha=0.30, size=0.5,
             shape=16, show.legend=FALSE) +
  geom_line(aes(linetype=cause, linewidth=cause)) +
  geom_text_repel(data=lab, aes(label=label),
                  size=2.9, fontface="bold", direction="y", hjust=1,
                  bg.color="white", bg.r=0.15,
                  nudge_x=-0.15, xlim=c(XR[2]-9, XR[2]-0.1), ylim=c(0.3, 29.7),
                  box.padding=0.18, point.padding=0.25, force=2,
                  segment.size=0.25, segment.colour="grey55",
                  min.segment.length=0.15, seed=7, show.legend=FALSE) +
  scale_colour_manual(values=PAL_OI, guide="none") +
  scale_linetype_manual(values=LTY, guide="none") +
  scale_linewidth_manual(values=LWD, guide="none") +
  scale_x_continuous(limits=XR, expand=c(0,0), labels=function(x) paste0(x,"°S")) +
  coord_cartesian(ylim=c(0,30)) +
  labs(x="Latitude  →  toward the pole", y="Rate / 100,000 / yr") +
  theme_suicide(base_size=11) +
  theme(legend.position="none", plot.margin=margin(0,6,4,6))

fig <- p_map / p_cur + plot_layout(heights=c(1.0, 1.7))
ggsave(path_fig("fig_horizontal_chile_v2.png"), fig, width=10, height=6.6, dpi=200, bg="white")
cat("wrote outputs/figures/fig_horizontal_chile_v2.png\n")

## ---------- caption numbers: which causes rise toward the pole (unchanged) ----------
slope <- sapply(causes, function(k){
  pk <- pred[pred$cause==k,]
  north <- mean(pk$rate[pk$south <= quantile(pk$south,0.15)])
  south <- mean(pk$rate[pk$south >= quantile(pk$south,0.85)])
  c(north=north, south=south, ratio=south/north)
})
cat("\n=== per-cause N (low lat) vs S (high lat) smoothed rate /100k/yr ===\n")
print(round(t(slope),2))


## ==========================================================================
## Figure 2 — the three social covariates along latitude
## ==========================================================================
## Depends only on the comuna covariate map and latitude, so it is independent
## of the mortality window. Block lifted verbatim from relatitude.R in the
## working repository, which is where the published PNG was rendered.
local({
  suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
  cs  <- read.csv(path_derived("comuna_suicide.csv"))[, c("com", "lat")]
  cov <- read.csv(path_derived("comuna_covariates.csv"))
  names(cov)[names(cov) == "comuna_code"] <- "com"
  base <- cs %>%
    left_join(cov[, c("com", "poverty_rate", "pct_rural", "pct_indigenous")], by = "com") %>%
    filter(!is.na(poverty_rate) & !is.na(pct_rural) & !is.na(pct_indigenous))
  SC  <- c(poverty_rate = "Poverty rate (%)", pct_rural = "Rural (%)",
           pct_indigenous = "Indigenous (%)")
  cvd <- do.call(rbind, lapply(names(SC), function(v)
           data.frame(var = SC[v], south = -base$lat, val = base[[v]])))
  cvd$var <- factor(cvd$var, levels = SC)
  cat(sprintf("Figure 2: %d comunas; poverty-latitude r = %.2f\n",
              nrow(base), cor(base$poverty_rate, abs(base$lat))))
  ggsave(path_fig("fig_covariates.png"),
    ggplot(cvd, aes(south, val)) +
      geom_point(colour = INK, size = 0.8, alpha = .35) +
      geom_smooth(method = "loess", se = FALSE, colour = SUICIDE, linewidth = 1) +
      facet_wrap(~var, scales = "free_y", nrow = 1) +
      labs(x = "Latitude (°S) — toward the pole", y = NULL,
           title = "The social covariates vary only weakly with latitude",
           subtitle = "Poverty, rurality and indigenous share against latitude (one point per comuna); none is strongly latitudinal") +
      SRC("MDS / Censo 2017"), width = 10, height = 3, dpi = 200, bg = "white")
  cat("wrote fig_covariates.png\n")
})


## ==========================================================================
## Figure 4 — spatially adjusted covariate x cause matrix
## ==========================================================================
# rc2 — Spatially adjusted covariate x cause matrix figure (PRIMARY models).
# Visual style follows multiyear/fig_matrix_improved.R (diverging fill on log2 RR,
# outlined significant cells) but cells carry RR + 95% CI, not significance stars.
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
M <- read.csv(path_tab("spatial_matrix_primary.csv"))
clab <- c(Suicide="Suicide",Falls="Falls",Drowning="Drowning",Fire="Fire/smoke",
          Poisoning="Accidental poisoning",Transport="Transport",Homicide="Homicide")
roworder <- c("Suicide","Falls","Drowning","Fire/smoke","Accidental poisoning","Transport","Homicide")
M <- M %>% mutate(causeL=factor(clab[cause], levels=rev(roworder)),
                  covL=factor(cov, levels=c("Poverty","Rurality","Indigeneity")),
                  sig = q < 0.05,
                  l2 = pmax(pmin(log2(RR), 0.6), -0.6),
                  lab = sprintf("%.2f\n[%.2f, %.2f]", RR, lo, hi))
g <- ggplot(M, aes(covL, causeL)) +
  geom_tile(aes(fill=l2, alpha=ifelse(sig,1,0.30)), colour="white", linewidth=0.6) +
  geom_tile(data=subset(M,sig), fill=NA, colour="grey12", linewidth=1.15) +
  geom_text(aes(label=lab, fontface=ifelse(sig,"bold","plain"),
                colour=ifelse(sig,"grey10","grey45")), size=2.75, lineheight=0.95) +
  scale_alpha_identity() + scale_colour_identity() +
  scale_fill_gradient2(low="#2c6b8f", mid="#f5f5f3", high="#9e1b32", midpoint=0,
      limits=c(-0.6,0.6), breaks=log2(c(0.7,1,1.4)), labels=c("0.7","1","1.4"),
      name="rate ratio\nper +1 SD", oob=scales::squish) +
  labs(title="Spatially adjusted association of each social covariate with each injury-cause death rate",
       subtitle=paste0("Age-adjusted negative-binomial models with a thin-plate spatial smooth s(lon, lat) per cause; cell = rate ratio per +1 SD with 95% CI.\n",
                       "Outlined, bold cells are significant after BH-FDR across all 21 tests (q<0.05); faded cells are not. Latitude is absorbed by the spatial\n",
                       "surface by construction and is therefore not a column of this matrix (unadjusted descriptive matrix: Additional file 1)."),
       x=NULL, y=NULL, caption="DEIS / INE / MDS / Censo 2017, 345 comunas, 2002–2023") +
  theme_minimal(base_size=12) +
  theme(panel.grid=element_blank(),
        plot.title=element_text(face="bold", size=rel(0.98)),
        plot.subtitle=element_text(colour="grey30", lineheight=1.08, size=rel(0.72)),
        plot.caption=element_text(colour="grey55", size=rel(0.7)),
        axis.text.y=element_text(size=rel(1.0)), axis.text.x=element_text(size=rel(1.0)),
        legend.title=element_text(size=rel(0.8)))
ggsave(path_fig("fig_matrix_spatial.png"), g, width=8.6, height=5.4, dpi=200, bg="white")
cat("wrote outputs/figures/fig_matrix_spatial.png\n")


## ==========================================================================
## Figure S11 — non-spatial descriptive covariate matrix
## ==========================================================================
# Regenerate fig_covariate_matrix.png on the FULL 2002-2023 window.
# Reads the precomputed 28-cell grid (multiyear/results/matrix_full_2002_2023.csv)
# and reproduces the exact look of the old revise_models.R matrix figure.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })


res <- read.csv(path_tab("matrix_full_2002_2023.csv"), stringsAsFactors=FALSE)

# Row / column ordering to match the old figure (causes top->bottom, covs left->right)
types <- c("Suicide","Falls","Drowning","Fire","Poisoning","Transport","Homicide")
covs  <- c("Poverty","Latitude","Rurality","Indigeneity")
res$cause <- factor(res$cause, levels=rev(types))
res$cov   <- factor(res$cov,   levels=covs)
res$lab   <- sprintf("%.2f%s", res$RR, res$star)

g <- ggplot(res, aes(cov, cause, fill=log2(pmin(pmax(RR,0.5),2)))) +
  geom_tile(colour="white", linewidth=1) + geom_text(aes(label=lab), size=3) +
  scale_fill_gradient2(low="#2c6b8f", mid="#f5f5f3", high="#9e1b32", midpoint=0,
    breaks=log2(c(0.5,0.71,1,1.41,2)), labels=c("0.5","0.7","1","1.4","2"), name="rate ratio\nper +1 SD") +
  labs(x=NULL, y=NULL, title="Effect of each covariate on each injury-cause death rate (age-adjusted)",
       subtitle="Comuna negative-binomial models, indirect age standardization; rate ratio per +1 SD.\nBH-FDR significance:  * q<.05   ** q<.01   *** q<.001") +
  SRC("DEIS / INE / MDS / Censo 2017, 2002-2023") +
  theme(panel.grid=element_blank(), axis.text=element_text(size=rel(0.95)), plot.subtitle=element_text(lineheight=1.05))
ggsave(path_fig("fig_covariate_matrix.png"), g, width=8.4, height=4.8, dpi=200, bg="white")
cat("wrote fig_covariate_matrix.png (2002-2023, 28 cells)\n\n")

# Report the rendered grid
res2 <- res
res2$cause <- factor(as.character(res2$cause), levels=types)
out <- res2 %>% arrange(cause, cov) %>% transmute(cause, cov, RR=sprintf("%.2f",RR), star)
print(as.data.frame(out), row.names=FALSE)


## ==========================================================================
## Figure S12 — deaths of undetermined intent
## ==========================================================================
# MC6 supplement figure: undetermined-intent deaths (Y10-Y34, Y87.2) by year and
# by region, 2002-2023. Styled with the paper's shared theme (theme_suicide.R).
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
out <- DIR_TAB

yy <- read.csv(path_derived("undetermined_by_year.csv"))
rr <- read.csv(path_derived("undetermined_by_region.csv"))
short <- c("15"="Arica","1"="Tarapacá","2"="Antofagasta","3"="Atacama","4"="Coquimbo",
 "5"="Valparaíso","13"="Metropolitana","6"="O'Higgins","7"="Maule","16"="Ñuble","8"="Biobío",
 "9"="Araucanía","14"="Los Ríos","10"="Los Lagos","11"="Aysén","12"="Magallanes")

gA <- ggplot(yy, aes(year, undet)) +
  geom_col(fill=SUICIDE, width=.75) +
  geom_text(data=subset(yy,undet>0), aes(label=undet), vjust=-0.5, size=2.7, colour=INK) +
  scale_x_continuous(breaks=seq(2002,2023,3)) +
  scale_y_continuous(expand=expansion(mult=c(0,.12))) +
  labs(x=NULL, y="deaths of undetermined intent",
       title="A  Undetermined intent by year")

rr <- rr %>% mutate(lab=short[as.character(reg)], south=-lat)
gB <- ggplot(rr, aes(south, undet_per_100_suic)) +
  geom_point(aes(size=suicide), colour=SUICIDE, alpha=.85) +
  scale_size_area(max_size=6, guide="none") +
  ggrepel::geom_text_repel(aes(label=lab), size=2.5, colour="grey35", seed=1, max.overlaps=Inf) +
  scale_x_south() +
  scale_y_continuous(limits=c(0,NA)) +
  labs(x="Latitude", y="undetermined per 100 suicides",
       title="B  Undetermined relative to suicide, by region")

tw <- theme(plot.title=element_text(face="bold", size=11, hjust=0))
g <- (gA + tw) + (gB + tw) + plot_layout(widths=c(1.15,1)) +
  plot_annotation(caption="DEIS microdata, 2002–2023. Undetermined intent = ICD-10 Y10–Y34 and Y87.2 (n = 115).")
ggsave(path_fig("fig_undetermined.png"), g, width=9, height=3.8, dpi=200, bg="white")
cat("wrote outputs/figures/fig_undetermined.png\n")


## ==========================================================================
## Covariate timing — wave-matched poverty rate ratios
## ==========================================================================
# rc1 / MC1: figure — wave-matched vs static poverty RR per period + cross-wave stability
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
R <- read.csv(path_tab("wave_matched_povRR.csv"))
R <- R %>% mutate(kind=ifelse(grepl("static",poverty_source),"Static CASEN 2022",
                       ifelse(grepl("mean",poverty_source),"Six-wave mean","Wave-matched SAE")))
pd <- position_dodge(width=0.5)
g <- ggplot(R, aes(period, povRR, colour=kind, group=poverty_source)) +
  geom_hline(yintercept=1, linetype=2, colour="grey60") +
  geom_pointrange(aes(ymin=povRR_lo, ymax=povRR_hi), position=pd, size=0.5) +
  scale_colour_manual(values=c(`Static CASEN 2022`="#4477AA",
                               `Wave-matched SAE`="#CC6677",
                               `Six-wave mean`="#117733")) +
  labs(x=NULL, y="Suicide rate ratio per +1 SD poverty (95% CI)",
       colour=NULL,
       title="Poverty association is robust to the timing of the poverty measure",
       subtitle="Age-adjusted comuna NB models per period; wave-matched MDS SAE poverty vs static CASEN 2022") +
  theme_minimal(base_size=11) + theme(legend.position="bottom")
ggsave(path_fig("fig_poverty_waves.png"), g, width=8, height=4.5, dpi=200)
cat("wrote fig_poverty_waves.png\n")
# exact p-values
print(R %>% transmute(period, poverty_source, povP=signif(povP,3), povP_spatial=signif(povP_spatial,3)))


## ==========================================================================
## LISA cluster map (r3 round; not yet in the manuscript)
## ==========================================================================
# r3c --- LISA cluster maps of Chile (four surfaces, rotated-horizontal layout
# matching Figure 1 / revision1/ac2/fig1_redesign.R).
#
# Panels (top to bottom):
#   (a) crude comuna SMR (observed / age-expected suicide deaths, 2002-2023)
#   (b) empirical-Bayes stabilized age-standardized rate --- the Figure 1 surface
#   (c) deviance residuals, NON-spatial four-covariate screen        [BEFORE]
#   (d) deviance residuals, PRIMARY spatially adjusted model         [AFTER]
#
# Accessibility: Okabe-Ito colourblind-safe hues that also differ in lightness;
# the cluster counts are printed inside every panel so the classification is
# never carried by colour alone; the two panels that matter for the diagnostic
# are additionally labelled in words. Non-significant comunas are neutral grey.
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(sf); library(chilemapas)
  library(patchwork); library(ggrepel)
})
sf_use_s2(FALSE)
OUT <- DIR_TAB

L <- read.csv(path_tab("lisa_comuna.csv"))
S <- read.csv(path_tab("lisa_summary.csv"))

LEV <- c("High-High","Low-Low","High-Low","Low-High","Not significant")
PAL <- c("High-High"      = "#D55E00",   # vermillion  (dark-mid)
         "Low-Low"        = "#0072B2",   # blue        (dark)
         "High-Low"       = "#E69F00",   # orange      (light-mid)
         "Low-High"       = "#56B4E9",   # sky blue    (light)
         "Not significant"= "grey88")

## ---- geometry, rotated 90 deg as in Figure 1 ----
geo <- sf::st_as_sf(chilemapas::mapa_comunas); geo$com <- as.integer(geo$codigo_comuna)
geo <- st_transform(geo, 4326)
geo <- suppressWarnings(st_crop(geo, xmin=-76, xmax=-66, ymin=-56, ymax=-17))
geo <- suppressWarnings(st_cast(st_collection_extract(geo, "POLYGON"), "MULTIPOLYGON"))
geo <- geo %>% group_by(com) %>% summarise(.groups="drop")
rot <- st_geometry(geo) * matrix(c(0,-1,1,0), 2, 2)
co  <- st_coordinates(rot); nc <- ncol(co)
poly_base <- data.frame(X=co[,1], Y=co[,2],
                        grp=do.call(paste, c(as.data.frame(co[,3:nc, drop=FALSE]), sep="_")),
                        com=geo$com[co[,nc]])

## rotated centroids for cluster labels
cen <- st_coordinates(st_centroid(rot))
cend <- data.frame(com=geo$com, cX=cen[,1], cY=cen[,2])

PANEL <- c(cl_raw_smr   = "(a) Crude comuna SMR (observed / age-expected deaths)",
           cl_stab_rate = "(b) Stabilized age-standardized rate (the surface mapped in Figure 1)",
           cl_resid_ns  = "(c) Deviance residuals, non-spatial covariate screen  --  BEFORE spatial adjustment",
           cl_resid_sp  = "(d) Deviance residuals, primary spatially adjusted model  --  AFTER spatial adjustment")
SURFKEY <- c(cl_raw_smr="raw_smr", cl_stab_rate="stab_rate",
             cl_resid_ns="resid_ns", cl_resid_sp="resid_sp")

mkpanel <- function(key, labels=NULL, ylim=NULL){
  d  <- L[, c("com", key)]; names(d) <- c("com","cluster")
  d$cluster <- factor(d$cluster, levels=LEV)
  pd <- left_join(poly_base, d, by="com")
  pd$cluster[is.na(pd$cluster)] <- "Not significant"
  s  <- S[S$surface == SURFKEY[[key]], ]
  cnt <- sprintf("Moran's I = %.3f  (p = %.3f)      High-High %d   Low-Low %d   High-Low %d   Low-High %d   not significant %d",
                 s$global_I, s$global_p, s$HH, s$LL, s$HL, s$LH, s$NS)
  g <- ggplot(pd, aes(X, Y, group=grp, fill=cluster)) +
    geom_polygon(colour="grey60", linewidth=0.04) +
    scale_fill_manual(values=PAL, drop=FALSE, name=NULL) +
    coord_cartesian(xlim=c(17.5, 56.2), ylim=ylim, expand=FALSE) +
    labs(subtitle=PANEL[[key]], caption=cnt) +
    theme_void(base_size=10) +
    theme(plot.subtitle=element_text(face="bold", size=8.4, colour=INK, hjust=0,
                                     margin=margin(b=1)),
          plot.caption=element_text(size=6.6, colour="grey35", hjust=0,
                                    margin=margin(t=1)),
          legend.position="none",
          plot.margin=margin(3,6,1,6))
  if (!is.null(labels) && nrow(labels))
    g <- g + geom_text_repel(data=labels, inherit.aes=FALSE,
             aes(cX, cY, label=lab), size=2.45, fontface="bold", colour="grey15",
             lineheight=0.95, bg.color="white", bg.r=0.12,
             nudge_y = labels$ty - labels$cY, direction="x",
             box.padding=0.18, point.padding=0.05,
             segment.size=0.25, segment.colour="grey45", min.segment.length=0,
             force=2, seed=7)
  g
}

## ---- labels for panel (a): name the two cluster cores in words ----
lab_a <- data.frame(
  com = c(L$com[L$comuna=="Canete"], L$com[L$comuna=="Carahue"],
          L$com[L$comuna=="Las Condes"], L$com[L$comuna=="Iquique"],
          L$com[L$comuna=="Punta Arenas"]),
  lab = c("Arauco–Biobío\nHigh-High", "Malleco–Cautín\nHigh-High",
          "East Santiago\nLow-Low", "Far north\nLow-Low", "Magallanes\nLow-Low"),
  ty  = c(-79.4, -79.4, -63.6, -63.6, -63.6)) %>%
  left_join(cend, by="com")

YL <- c(-82.0, -62.0); YS <- c(-77.0, -65.5)
pa <- mkpanel("cl_raw_smr", labels=lab_a, ylim=YL)
pb <- mkpanel("cl_stab_rate", ylim=YS)
pc <- mkpanel("cl_resid_ns",  ylim=YS)
pd <- mkpanel("cl_resid_sp",  ylim=YS)

## shared legend (drawn once, from a dummy panel)
leg <- ggplot(data.frame(x=1:5, cluster=factor(LEV, levels=LEV)),
              aes(x, 1, fill=cluster)) + geom_tile() +
  scale_fill_manual(values=PAL, drop=FALSE, name=NULL,
                    guide=guide_legend(nrow=1, keywidth=unit(0.42,"cm"),
                                       keyheight=unit(0.28,"cm"))) +
  theme_void(base_size=10) +
  theme(legend.position="bottom", legend.text=element_text(size=7.5, colour="grey25"),
        legend.margin=margin(0,0,0,0))
legend_only <- cowplot_like <- ggplotGrob(leg)$grobs[[which(sapply(ggplotGrob(leg)$grobs,
                                function(x) x$name) == "guide-box")]]

fig <- (pa / pb / pc / pd) +
  plot_annotation(
    title = "Local Moran's I (LISA) cluster maps: the outcome clusters strongly; the spatially adjusted residuals do not",
    subtitle = paste0("345 comunas, suicide 2002--2023. k = 8 nearest-neighbour row-standardized weights; ",
                      "conditional permutation (9,999 draws); Benjamini--Hochberg FDR q < 0.05 across the 345 comunas."),
    theme = theme(plot.title=element_text(face="bold", size=11, colour=INK, hjust=0),
                  plot.subtitle=element_text(size=7.6, colour="grey40", hjust=0,
                                             margin=margin(b=4))))
fig <- fig / patchwork::wrap_elements(legend_only) + plot_layout(heights=c(1.55,1,1,1,0.22))

ggsave(path_fig("fig_lisa_clusters.png"), fig, width=10, height=6.8, dpi=300, bg="white")
cat("wrote outputs/figures/fig_lisa_clusters.png\n")


## ==========================================================================
## Figure S9 — exploratory sex-stratified model
## ==========================================================================
# Sex-stratified suicide model on the FULL 2002-2023 panel.
# Refit comuna x sex NB GAM with sex+age-standardized indirect offset and
# sex x covariate interactions; regenerate fig_sex_effects.png (forest plot).
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(mgcv); library(ggplot2) })
YEARS <- 2002:2023

## --- panel: deaths and population, comuna x sex x age (g) ---
dl <- read.csv(path_derived("deaths_long.csv")) %>% filter(cause=="Suicide", year %in% YEARS)
pl <- read.csv(path_derived("pop_long.csv"))    %>% filter(year %in% YEARS)

## national suicide rate by sex x age group (for indirect standardization)
dnat <- dl %>% group_by(female,g) %>% summarise(dn=sum(deaths),.groups="drop")
pnat <- pl %>% group_by(female,g) %>% summarise(P =sum(pop),  .groups="drop")
rates <- dnat %>% right_join(pnat,by=c("female","g")) %>%
  mutate(dn=ifelse(is.na(dn),0,dn), rate=dn/P)

## person-years per comuna x sex x age, and expected (sex+age standardized)
pcs <- pl %>% group_by(com,female,g) %>% summarise(py=sum(pop),.groups="drop")
expc <- pcs %>% left_join(rates %>% select(female,g,rate),by=c("female","g")) %>%
  mutate(e=py*rate) %>% group_by(com,female) %>%
  summarise(expected=sum(e,na.rm=TRUE),.groups="drop")

## observed suicide deaths per comuna x sex
dcs <- dl %>% group_by(com,female) %>% summarise(deaths=sum(deaths),.groups="drop")

## --- covariate base (one row per comuna) ---
cs  <- read.csv(path_derived("comuna_suicide.csv"))
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"]<-"com"
base <- cs %>% left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous)&pop>0) %>%
  mutate(zPov=scale(poverty_rate)[,1],zLat=scale(abslat)[,1],
         zRur=scale(pct_rural)[,1],zInd=scale(pct_indigenous)[,1],
         region_f=factor(substr(sprintf("%05d",com),1,2)))

n_com <- nrow(base)

## comuna x sex design
df <- merge(base %>% select(-any_of("deaths")),
            expand.grid(com=base$com,female=0:1)) %>%
  left_join(dcs,by=c("com","female")) %>%
  left_join(expc,by=c("com","female")) %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths),
         expected=ifelse(is.na(expected)|expected<=0,1e-3,expected),
         female=factor(female,labels=c("Male","Female")))

n_suic <- sum(df$deaths)

## --- models ---
m1 <- gam(deaths~female+zPov+zLat+zRur+zInd+s(region_f,bs="re")+offset(log(expected)),
          family=nb(),data=df,method="REML")
m2 <- gam(deaths~female+zPov+zLat+zRur+zInd+female:zLat+female:zPov+s(region_f,bs="re")+offset(log(expected)),
          family=nb(),data=df,method="REML")
ct1<-summary(m1)$p.table; ct2<-summary(m2)$p.table

## extract sex-specific RR + 95% CI from interaction model m2
V  <- vcov(m2); b <- coef(m2)
get <- function(main, inter){
  # male = main; female = main + inter
  bm <- b[main]; bf <- b[main]+b[inter]
  vm <- V[main,main]; vf <- V[main,main]+V[inter,inter]+2*V[main,inter]
  data.frame(rr_m=exp(bm), lo_m=exp(bm-1.96*sqrt(vm)), hi_m=exp(bm+1.96*sqrt(vm)),
             rr_f=exp(bf), lo_f=exp(bf-1.96*sqrt(vf)), hi_f=exp(bf+1.96*sqrt(vf)),
             p_inter=ct2[inter,4])
}
pov <- get("zPov","femaleFemale:zPov")
lat <- get("zLat","femaleFemale:zLat")

dAIC <- AIC(m2)-AIC(m1)
female_rr <- exp(ct1["femaleFemale",1]); female_p <- ct1["femaleFemale",4]

## --- assemble forest data ---
fd <- bind_rows(
  data.frame(term="Poverty",     Sex="Male",  rr=pov$rr_m,lo=pov$lo_m,hi=pov$hi_m),
  data.frame(term="Poverty",     Sex="Female",rr=pov$rr_f,lo=pov$lo_f,hi=pov$hi_f),
  data.frame(term="Latitude", Sex="Male",  rr=lat$rr_m,lo=lat$lo_m,hi=lat$hi_m),
  data.frame(term="Latitude", Sex="Female",rr=lat$rr_f,lo=lat$lo_f,hi=lat$hi_f)
) %>% mutate(term=factor(term,levels=c("Latitude","Poverty")),
             Sex=factor(Sex,levels=c("Female","Male")))

g <- ggplot(fd, aes(rr, term, colour=Sex)) +
  geom_vline(xintercept=1, linetype="dashed", colour="grey55") +
  geom_pointrange(aes(xmin=lo, xmax=hi), position=position_dodge(width=0.5),
                  size=0.9, linewidth=1.0, fatten=3) +
  scale_colour_manual(values=PAL_SEX, name=NULL) +
  scale_x_continuous() +
  labs(title="Sex modifies the decomposition",
       subtitle="Poverty and the latitude gradient are both steeper for men",
       x="suicide rate ratio per +1 SD (95% CI)", y=NULL,
       caption=sprintf("Sex-augmented NB mixed model, comuna x sex, %d comunas", n_com)) +
  theme(legend.position="top", panel.grid.major.y=element_blank())

ggsave(path_fig("fig_sex_effects.png"), g, width=8.2, height=4.2, dpi=150)

saveRDS(list(m1=m1,m2=m2,df=df), path_model("sex_model.rds"))

## --- report numbers ---
cat(sprintf("N_comunas=%d  N_suicides=%d\n", n_com, n_suic))
cat(sprintf("female main RR=%.3f p=%.3g\n", female_rr, female_p))
cat(sprintf("POVERTY  male RR=%.3f [%.3f,%.3f]  female RR=%.3f [%.3f,%.3f]  inter p=%.3g\n",
            pov$rr_m,pov$lo_m,pov$hi_m, pov$rr_f,pov$lo_f,pov$hi_f, pov$p_inter))
cat(sprintf("LATITUDE male RR=%.3f [%.3f,%.3f]  female RR=%.3f [%.3f,%.3f]  inter p=%.3g\n",
            lat$rr_m,lat$lo_m,lat$hi_m, lat$rr_f,lat$lo_f,lat$hi_f, lat$p_inter))
cat(sprintf("dAIC (m2-m1)=%.2f\n", dAIC))


## ==========================================================================
## Figures S1-S3 — RAW-DATA GATED exploratory distributions
## ==========================================================================
# Supplementary EDA figures: age-at-death distributions by sex, cause composition by sex,
# age-by-cause exploration. All descriptive (the "explore the full picture" material).
# Window: 2002-2023 (22 years), from RAW DEIS microdata (exact age in years + sex).
if (!have_raw_deis()) {
  message("[50] SKIPPED Figures S1-S3: the raw DEIS microdata CSV is not in data/raw/. Run R/01_download_raw.R first.")
} else {
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(tidyr) })

csv <- DEIS_CSV
d <- read.csv2(csv,fileEncoding="latin1",stringsAsFactors=FALSE,colClasses="character"); names(d)[1]<-"ANIO"
d <- d %>% mutate(year=as.integer(ANIO),etipo=as.integer(EDAD_TIPO),
                  age=suppressWarnings(as.integer(EDAD_CANT)),
                  sex=ifelse(SEXO_NOMBRE=="Mujer","Female",ifelse(SEXO_NOMBRE=="Hombre","Male",NA)),
                  L=substr(DIAG2,1,1),N=suppressWarnings(as.integer(substr(DIAG2,2,3)))) %>%
  filter(etipo==1L,year%in%2002:2023,L%in%c("V","W","X","Y"),!is.na(N),!is.na(age),!is.na(sex),age<=100)
d$cause <- dplyr::case_when(
  d$L=="X"&d$N>=60&d$N<=84~"Suicide", d$L=="V"~"Transport",
  d$L=="W"&d$N>=0&d$N<=19~"Falls", d$L=="W"&d$N>=65&d$N<=74~"Drowning",
  d$L=="X"&d$N>=40&d$N<=49~"Accidental poisoning", d$L=="X"&d$N>=0&d$N<=9~"Fire/smoke",
  (d$L=="X"&d$N>=85)|(d$L=="Y"&d$N<=9)~"Homicide", TRUE~NA_character_)
d <- d %>% filter(!is.na(cause))
PSEX <- PAL_SEX; if(is.null(names(PSEX))||!all(c("Male","Female")%in%names(PSEX))) PSEX<-c(Male="#3a6b8f",Female="#9e1b32")

## S1 — age-at-death histogram by sex, suicide (the requested plot)
s <- d %>% filter(cause=="Suicide")
n_m <- sum(s$sex=="Male"); n_f <- sum(s$sex=="Female")
md_m <- median(s$age[s$sex=="Male"]); md_f <- median(s$age[s$sex=="Female"])
ratio <- n_m/n_f
g1 <- ggplot(s,aes(age,fill=sex))+
  geom_histogram(binwidth=5,position="identity",alpha=0.55,colour="white",linewidth=0.2)+
  scale_fill_manual(values=PSEX,name=NULL)+
  labs(x="Age at death (years)",y="Suicide deaths, 2002-2023",
       title="Age-at-death distribution of suicide, by sex",
       subtitle=sprintf("Counts in 5-year bins; men outnumber women ~%.1f:1 and skew older",ratio))+
  SRC("DEIS, 2002-2023")+theme(legend.position=c(0.85,0.85))
ggsave(path_fig("fig_eda_agehist_sex.png"),g1,width=7,height=4.2,dpi=200,bg="white")

## S2 — age density by sex, faceted across all injury causes
g2 <- ggplot(d,aes(age,fill=sex,colour=sex))+
  geom_density(alpha=0.4,linewidth=0.5)+
  facet_wrap(~factor(cause,levels=c("Suicide","Homicide","Transport","Falls","Drowning","Fire/smoke","Accidental poisoning")),scales="free_y",nrow=2)+
  scale_fill_manual(values=PSEX,name=NULL)+scale_colour_manual(values=PSEX,name=NULL)+
  labs(x="Age at death (years)",y="density",
       title="Age-at-death distribution by sex, across injury causes",
       subtitle="Suicide and homicide skew young-to-mid adult and male; falls skew old")+
  SRC("DEIS, 2002-2023")
ggsave(path_fig("fig_eda_age_by_cause.png"),g2,width=10,height=5,dpi=200,bg="white")

## S3 — cause composition by sex (share of injury deaths)
comp <- d %>% count(sex,cause) %>% group_by(sex) %>% mutate(share=n/sum(n)) %>% ungroup()
comp$cause <- factor(comp$cause,levels=names(sort(tapply(comp$n,comp$cause,sum))))
g3 <- ggplot(comp,aes(share,cause,fill=sex))+
  geom_col(position="dodge",width=0.7)+
  scale_fill_manual(values=PSEX,name=NULL)+scale_x_continuous(labels=scales::percent)+
  labs(x="Share of that sex's injury deaths",y=NULL,
       title="Injury-cause composition by sex",
       subtitle="Suicide and transport dominate male injury death; falls weigh more for women")+
  SRC("DEIS, 2002-2023")+theme(legend.position="top")
ggsave(path_fig("fig_eda_cause_by_sex.png"),g3,width=7,height=4.5,dpi=200,bg="white")

cat("wrote fig_eda_agehist_sex.png, fig_eda_age_by_cause.png, fig_eda_cause_by_sex.png\n")
cat(sprintf("suicide n: male %d female %d ; ratio %.3f ; median age male %d female %d\n",
            n_m,n_f,ratio,md_m,md_f))
## composition shares for caption sanity
comp2 <- d %>% count(sex,cause) %>% group_by(sex) %>% mutate(share=n/sum(n)) %>% ungroup()
print(comp2 %>% arrange(sex,desc(share)))
} # end raw-data gate
