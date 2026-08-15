#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 14_focal_suicide_model.R
##
## PAPER RESULTS PRODUCED
##   * Figure 5  (fig:partial)  — outputs/figures/fig_glmm_effects.png
##   * Figure S10               — outputs/figures/fig_glmm_structure.png
##   * Table S2                 — the focal mixed-model summary rows
##       (poverty smooth edf 3.2 p<0.001; latitude smooth edf 2.4 p<0.001;
##        rurality p=0.65; indigeneity p=0.055; region RE SD 0.06;
##        deviance explained 50.7%; theta 24.3; residual RR within +/-6%)
##   * Results, "The suicide model: poverty and latitude".
##
## Model (manuscript Eq. 5):
##   deaths ~ s(poverty_rate,k=5) + s(abslat,k=5) + pct_rural + pct_indigenous
##            + s(region_f, bs="re") + offset(log(expected)),  family = nb()
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates}.csv
##          region geometries from chilemapas
## OUTPUTS  outputs/figures/fig_glmm_effects.png
##          outputs/figures/fig_glmm_structure.png
##          outputs/logs/14_focal_suicide_model.txt (caption numbers, via run_all)
##
## Runs standalone from the derived data.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

# Refit the pooled SUICIDE focal GAM on the FULL 2002-2023 window (panel data),
# regenerating:
#   (a) fig_glmm_effects.png   - partial effect of every covariate (poverty/latitude/rurality/indigeneity), RR +/-2SE
#   (b) fig_glmm_structure.png - region random effects (residual RR map) + small-area shrinkage scatter
# Focal model (per method note):
#   deaths ~ s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs='re')+offset(log(expected))
# Offset = indirect age-standardization: expected_c = sum_g pop_{c,g} * national_rate_{Suicide,g}
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(sf); library(chilemapas); library(mgcv); library(patchwork)
})
sf_use_s2(FALSE)

YEARS <- 2002:2023

## ---- panel: suicide deaths by comuna x age group, and population ----
dl  <- read.csv(path_derived("deaths_long.csv"))
pl  <- read.csv(path_derived("pop_long.csv"))
su  <- dl %>% filter(cause=="Suicide", year %in% YEARS)
pop <- pl %>% filter(year %in% YEARS)

# suicide deaths by comuna x age group (pooled over years & sex)
d_cg <- su %>% group_by(com, g) %>% summarise(deaths=sum(deaths), .groups="drop")
# person-years by comuna x age group (pooled over years & sex)
p_cg <- pop %>% group_by(com, g) %>% summarise(py=sum(pop), .groups="drop")

# national age-specific suicide rate (indirect standard)
natd <- d_cg %>% group_by(g) %>% summarise(D=sum(deaths), .groups="drop")
natp <- p_cg %>% group_by(g) %>% summarise(P=sum(py),     .groups="drop")
# national age-specific rate; groups with zero suicides (e.g. g=0) get rate 0
natrate <- natp %>% left_join(natd, by="g") %>% mutate(D=ifelse(is.na(D),0,D), rate=D/P)

# expected suicides per comuna under national age schedule
expc <- p_cg %>% left_join(natrate[,c("g","rate")], by="g") %>%
  mutate(e=py*rate) %>% group_by(com) %>% summarise(expected=sum(e), .groups="drop")
# observed suicides per comuna
obsc <- d_cg %>% group_by(com) %>% summarise(deaths=sum(deaths), .groups="drop")

## ---- covariates / geography ----
cs  <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","name","lat","lon","pop")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"
base <- cs %>%
  left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")], by="com") %>%
  left_join(obsc, by="com") %>%
  left_join(expc, by="com") %>%
  mutate(abslat=abs(lat),
         deaths=ifelse(is.na(deaths),0L,deaths),
         region_f=factor(substr(sprintf("%05d",com),1,2))) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous)&pop>0&!is.na(expected)&expected>0)

cat("N comunas in model:", nrow(base), " total suicides:", sum(base$deaths), "\n")

## ---- focal model (latitude form) ----
M  <- gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+offset(log(expected)),
          family=nb(), method="REML", data=base)
sm <- summary(M)

## ---- (a) all-covariate partial effects: poverty / latitude / rurality / indigeneity ----
COVN <- c(poverty_rate="Poverty rate (%)", abslat="Latitude (°S, absolute)",
          pct_rural="Rural (%)", pct_indigenous="Indigenous (%)")
pe <- do.call(rbind, lapply(names(COVN), function(v){
  rng <- range(base[[v]]); gg <- base[rep(1,100),]; gg$expected <- 1e3; gg[[v]] <- seq(rng[1],rng[2],length=100)
  tm  <- if(v %in% c("poverty_rate","abslat")) paste0("s(",v,")") else v
  pr  <- predict(M, gg, type="terms", se.fit=TRUE)
  data.frame(var=COVN[v], x=gg[[v]], rr=exp(pr$fit[,tm]),
             lo=exp(pr$fit[,tm]-2*pr$se.fit[,tm]), hi=exp(pr$fit[,tm]+2*pr$se.fit[,tm]))}))
pe$var <- factor(pe$var, levels=COVN)
ggsave(path_fig("fig_glmm_effects.png"),
  ggplot(pe,aes(x,rr))+geom_ribbon(aes(ymin=lo,ymax=hi),fill=ribbon_fill,alpha=.6)+
    geom_hline(yintercept=1,linetype=2,colour="grey60")+geom_line(colour=SUICIDE,linewidth=1)+
    facet_wrap(~var,scales="free_x",nrow=1)+scale_y_log10()+
    labs(x=NULL,y="suicide rate ratio",title="Partial effect of every covariate on suicide (age-adjusted)",
      subtitle=sprintf("Age-adjusted negative-binomial mixed model, %d comunas, 2002–2023 (region random effects; ±2 SE)", nrow(base)))+
    SRC("DEIS / INE / MDS / Censo 2017"),width=11,height=3,dpi=200,bg="white")

## ---- (b) mixed-effects structure: region RE map + shrinkage ----
reff <- base %>% distinct(region_f) %>% mutate(expected=1e3, poverty_rate=median(base$poverty_rate),
  abslat=median(base$abslat), pct_rural=median(base$pct_rural), pct_indigenous=median(base$pct_indigenous))
reff$RR <- exp(predict(M, reff, type="terms")[,"s(region_f)"])
resid_rr_range <- range(reff$RR)

reg <- generar_regiones() %>% mutate(region_f=factor(sprintf("%02d",as.integer(codigo_region)))) %>%
  left_join(reff[,c("region_f","RR")], by="region_f")
reg <- suppressWarnings(st_crop(st_transform(reg,4326), xmin=-76,xmax=-66,ymin=-56,ymax=-17))
pmap <- ggplot(reg)+geom_sf(aes(fill=RR),colour="white",linewidth=.2)+fill_div("region\nRR",1)+
  labs(title="Region random effects",subtitle="Residual rate ratio after covariates")+
  theme_void(base_size=10)+theme(plot.title=element_text(face="bold",colour=INK),
    plot.subtitle=element_text(colour=SUBTLE,size=rel(.8)),legend.position="right",
    legend.key.width=unit(.3,"cm"),plot.background=element_rect(fill="white",colour=NA))

# rates per 100k per year: expected encodes national age schedule over the pooled window;
# divide response (pooled count) by person-years -> annual rate; crude uses observed.
py_tot_tbl <- p_cg %>% group_by(com) %>% summarise(py_tot=sum(py), .groups="drop")
base <- base %>% left_join(py_tot_tbl, by="com")
base$fit_rate <- as.numeric(predict(M,type="response"))/base$py_tot*1e5
base$crude    <- base$deaths/base$py_tot*1e5
psh <- ggplot(base,aes(crude,fit_rate,size=py_tot))+geom_abline(slope=1,linetype=2,colour="grey60")+
  geom_point(alpha=.45,colour=INK)+scale_size_area(max_size=5,guide="none")+
  coord_cartesian(xlim=c(0,40),ylim=c(0,25))+
  labs(x="crude comuna rate /100k/yr",y="mixed-model (shrunk) rate",title="Small-area shrinkage",
    subtitle="Noisy small comunas pulled toward the model")
fig <- pmap + psh + plot_layout(widths=c(0.62,1))
ggsave(path_fig("fig_glmm_structure.png"),fig,width=9,height=4.6,dpi=200,bg="white")

## ---- caption numbers ----
region_sd <- as.numeric(unclass(gam.vcomp(M, conf.lev=0.95))$vc["s(region_f)","std.dev"])
cat("\n===== CAPTION NUMBERS 2002-2023 =====\n")
cat(sprintf("DEVIANCE_EXPLAINED %.1f%%\n", sm$dev.expl*100))
cat(sprintf("THETA %.1f\n", M$family$getTheta(TRUE)))
cat(sprintf("POVERTY edf %.1f p %.3g\n", sm$s.table["s(poverty_rate)","edf"], sm$s.table["s(poverty_rate)","p-value"]))
cat(sprintf("LATITUDE edf %.1f p %.3g\n", sm$s.table["s(abslat)","edf"], sm$s.table["s(abslat)","p-value"]))
cat(sprintf("RURALITY p %.3g (RR per +10pp %.2f)\n", sm$p.table["pct_rural",4], exp(sm$p.table["pct_rural",1]*10)))
cat(sprintf("INDIGENEITY p %.3g (RR per +10pp %.2f)\n", sm$p.table["pct_indigenous",4], exp(sm$p.table["pct_indigenous",1]*10)))
cat(sprintf("REGION_RE_SD %.3f  (p %.3g)\n", region_sd, sm$s.table["s(region_f)","p-value"]))
cat(sprintf("RESIDUAL_RR_RANGE %.2f to %.2f\n", resid_rr_range[1], resid_rr_range[2]))
cat("wrote outputs/figures/fig_glmm_effects.png and fig_glmm_structure.png\n")
