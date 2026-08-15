#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 24_period_interaction_and_trends.R
##
## PAPER RESULTS PRODUCED
##   * Latitude x period likelihood-ratio test, p = 0.58 (Abstract; Results;
##     Limitations), with AIC favouring the pooled model.
##   * Poverty x period likelihood-ratio test, p = 0.010; AIC favours the
##     period-varying model by 5.2 points (Limitations).
##   * Table S7 — period-specific poverty rate ratios per SD, 1.22-1.35, with
##     1.31 [1.25,1.38] in 2018-2021 and 1.35 [1.28,1.43] in 2022-2023.
##   * COVID sensitivity: excluding 2020-2021 moves the suicide latitude rate
##     ratio by 0.004 (Limitations).
##   * Year-by-year regional gradient: 22 positive slopes, 21 significant,
##     0.100-0.372 per degree, no trend over time (p = 0.96).
##   * Time-varying poverty check for the 2018-2021 window.
##   * Consolidated cluster-context numbers used with the LISA analysis.
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,comuna_covariates,
##                        comuna_stab_rate}.csv
##          outputs/tables/{spatial_diagnostics,lisa_summary,lisa_comuna}.csv
##          (run R/10 and R/13 first for the final consolidation block)
## OUTPUTS  outputs/tables/period_interaction_LRT.csv,
##          period_implied_latRR.csv, period_implied_povRR.csv,
##          covid_sensitivity.csv, gradient_over_time.csv,
##          timevarying_poverty_2018_2021.csv, yearly_gradient_trend.csv,
##          cluster_context_numbers.csv
##          outputs/figures/fig_gradient_over_time.png
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## (1) Period-interaction LRTs and period-specific rate ratios (Table S7)
## ==========================================================================
# TASK [period-interaction]: formally test whether the latitude and poverty effects
# on suicide are STABLE across time. Build a comuna x period panel of suicide counts
# with the canonical standardized offset (expected, computed PER period), then fit a
# negative-binomial model with zLat, zPov, period factor, zLat:period + zPov:period,
# plus a comuna-region random effect. LRT/AIC for each interaction.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
# canonical period blocks (same windows used for the per-block replication)
blocks <- list(c(2002,2005),c(2006,2009),c(2010,2013),c(2014,2017),c(2018,2021),c(2022,2023))

D   <- read.csv(path_derived("deaths_long.csv"))
P   <- read.csv(path_derived("pop_long.csv"))
cs  <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"

# comuna covariate base (snapshot reused across periods -> anachronism flagged)
base0 <- cs %>% left_join(cov[,c("com","poverty_rate","pct_rural","pct_indigenous")],by="com") %>%
  mutate(abslat=abs(lat)) %>%
  filter(!is.na(poverty_rate)&!is.na(pct_rural)&!is.na(pct_indigenous))

# build one panel row per (comuna, period): suicide deaths + canonical expected offset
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
pan <- bind_rows(lapply(blocks,mkpanel))

# z-scores computed on the comuna covariate snapshot (period-invariant covariates),
# so zLat/zPov are identical across periods -> the period factor & interactions carry all time variation.
pan <- pan %>% mutate(
  zPov=scale(poverty_rate)[,1], zLat=scale(abslat)[,1],
  zRur=scale(pct_rural)[,1],    zInd=scale(pct_indigenous)[,1],
  period=factor(period, levels=sapply(blocks,function(b)sprintf("%d-%d",b[1],b[2]))),
  region_f=factor(substr(sprintf("%05d",com),1,2)))

cat(sprintf("panel rows=%d  comunas=%d  periods=%d  total suicides=%d\n",
            nrow(pan), n_distinct(pan$com), n_distinct(pan$period), sum(pan$deaths)))
print(pan %>% group_by(period) %>% summarise(n=n(),suic=sum(deaths)))

off <- function(d) log(d$expected)

# ---- Models (gam with nb(); region random effect via s(region_f,bs="re")) ----
# Null/main-effects: zLat + zPov + period (no interaction)
m_main <- gam(deaths ~ zLat + zPov + period + zRur + zInd +
                s(region_f,bs="re") + offset(log(expected)),
              family=nb(), data=pan, method="ML")
# + latitude:period
m_latX <- gam(deaths ~ zLat*period + zPov + zRur + zInd +
                s(region_f,bs="re") + offset(log(expected)),
              family=nb(), data=pan, method="ML")
# + poverty:period
m_povX <- gam(deaths ~ zLat + zPov*period + zRur + zInd +
                s(region_f,bs="re") + offset(log(expected)),
              family=nb(), data=pan, method="ML")
# + both interactions (full)
m_full <- gam(deaths ~ zLat*period + zPov*period + zRur + zInd +
                s(region_f,bs="re") + offset(log(expected)),
              family=nb(), data=pan, method="ML")

conv <- c(m_main$converged,m_latX$converged,m_povX$converged,m_full$converged)
cat("\nconverged (main,latX,povX,full): ", paste(conv,collapse=" "), "\n")

# LRT: proper nested likelihood-ratio test using logLik (df = difference in model df).
lrt <- function(small,big,label){
  ll_s<-logLik(small); ll_b<-logLik(big)
  dd <- as.numeric(2*(ll_b - ll_s))
  ddf<- attr(ll_b,"df")-attr(ll_s,"df")
  p  <- pchisq(dd, ddf, lower.tail=FALSE)
  cat(sprintf("LRT %-30s  chi2=%.3f  df=%.1f  p=%.4g  | dAIC=%.2f\n",
              label, dd, ddf, p, AIC(small)-AIC(big)))
  data.frame(test=label, chi2=dd, df=ddf, p=p, dAIC=AIC(small)-AIC(big))
}
cat("\n=== Likelihood-ratio tests for period modification ===\n")
r1 <- lrt(m_main, m_latX, "latitude:period (zLat x period)")
r2 <- lrt(m_main, m_povX, "poverty:period (zPov x period)")
r3 <- lrt(m_latX, m_full, "poverty:period | latitude:period in")
r4 <- lrt(m_povX, m_full, "latitude:period | poverty:period in")
r5 <- lrt(m_main, m_full, "joint (both interactions)")
LRT <- bind_rows(r1,r2,r3,r4,r5)

cat(sprintf("AIC  main=%.1f  latX=%.1f  povX=%.1f  full=%.1f\n",
            AIC(m_main),AIC(m_latX),AIC(m_povX),AIC(m_full)))

# ---- Per-period implied RRs from the FULL interaction model ----
# RR_lat in period p = exp(beta_zLat + beta_{zLat:period_p}); reference period = first level.
cf <- coef(m_full); V <- vcov(m_full)
levs <- levels(pan$period)
implied <- function(mainterm){
  out <- data.frame()
  for(p in levs){
    if(p==levs[1]){ terms <- mainterm } else {
      # interaction term name order is not fixed by the formula; match by both parts.
      ix <- names(cf)[grepl(mainterm,names(cf),fixed=TRUE) &
                      grepl(p,names(cf),fixed=TRUE) &
                      grepl(":",names(cf),fixed=TRUE)]
      terms <- c(mainterm, ix)
    }
    terms <- terms[terms %in% names(cf)]
    est <- sum(cf[terms])
    se  <- sqrt(sum(V[terms,terms,drop=FALSE]))
    out <- rbind(out, data.frame(period=p, RR=exp(est),
                  lo=exp(est-1.96*se), hi=exp(est+1.96*se),
                  terms=paste(terms,collapse="+")))
  }
  out
}
cat("\n=== Per-period implied LATITUDE RR (per +1 SD abslat), full model ===\n")
latRR <- implied("zLat"); print(latRR, digits=4)
cat("\n=== Per-period implied POVERTY RR (per +1 SD poverty), full model ===\n")
povRR <- implied("zPov"); print(povRR, digits=4)

# also report main-effects-model (pooled, period as level shift only) slopes for reference
cat(sprintf("\nMain-effects model pooled RRs: latitude=%.3f  poverty=%.3f\n",
            exp(coef(m_main)["zLat"]), exp(coef(m_main)["zPov"])))

# save
write.csv(LRT,   path_tab("period_interaction_LRT.csv"), row.names=FALSE)
write.csv(latRR, path_tab("period_implied_latRR.csv"),   row.names=FALSE)
write.csv(povRR, path_tab("period_implied_povRR.csv"),   row.names=FALSE)
cat("\nwrote period_interaction_LRT.csv, period_implied_latRR.csv, period_implied_povRR.csv\n")


## ==========================================================================
## (2) COVID sensitivity: excluding 2020-2021
## ==========================================================================
# COVID sensitivity: pooled identification check + suicide latitude RR for three year-sets:
#  (a) all years 2002-2023
#  (b) excluding 2020-2021
#  (c) excluding 2020-2023
# Matches the CANONICAL recipe in analyze_window.R exactly (same standardization, same models).
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
causes <- c("Suicide","Falls","Drowning","Fire","Poisoning","Transport","Homicide")

D  <- read.csv(path_derived("deaths_long.csv"))
P  <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov<- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"

run_set <- function(label, yrs){
  Dw <- D %>% filter(year %in% yrs)
  Pw <- P %>% filter(year %in% yrs)
  py  <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")
  Pg  <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")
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

  # per-cause NB model -> latitude/poverty RR per +1 SD
  rows<-list()
  for(t in causes){
    dd <- base %>% left_join(subset(dcc,cause==t)%>%transmute(com,td=deaths),by="com") %>%
          left_join(subset(expc,cause==t)%>%transmute(com,expected),by="com") %>%
          mutate(deaths=ifelse(is.na(td),0,td),
                 expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
    m <- try(gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),family=nb(),data=dd),silent=TRUE)
    if(inherits(m,"try-error")){cat(sprintf("  [%s] cause %s FAILED to converge\n",label,t));next}
    ct<-summary(m)$p.table
    rows[[t]]<-data.frame(cause=t,latRR=exp(ct["zLat",1]),latP=ct["zLat",4],
                          povRR=exp(ct["zPov",1]),povP=ct["zPov",4],deaths=sum(dd$deaths))
  }
  M<-bind_rows(rows)

  # suicide focal model + spatial identification check
  sd <- base %>% left_join(subset(dcc,cause=="Suicide")%>%transmute(com,td=deaths),by="com") %>%
    left_join(subset(expc,cause=="Suicide")%>%transmute(com,expected),by="com") %>%
    mutate(deaths=ifelse(is.na(td),0,td),expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
  m0<-try(gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+offset(log(expected)),family=nb(),data=sd),silent=TRUE)
  mS<-try(gam(deaths~s(poverty_rate,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+s(lon,lat,k=30)+offset(log(expected)),family=nb(),data=sd),silent=TRUE)
  if(inherits(m0,"try-error")||inherits(mS,"try-error")){cat(sprintf("  [%s] SUICIDE GAM FAILED\n",label))}
  ef<-function(m,t)summary(m)$s.table[t,"p-value"]

  data.frame(
    set=label, n_years=length(yrs),
    n_suicide=sum(sd$deaths),
    suic_latRR=M$latRR[M$cause=="Suicide"], suic_latP=M$latP[M$cause=="Suicide"],
    suic_povRR=M$povRR[M$cause=="Suicide"], suic_povP=M$povP[M$cause=="Suicide"],
    dev=summary(m0)$dev.expl*100,
    lat_p_base=ef(m0,"s(abslat)"), lat_p_spatial=ef(mS,"s(abslat)"),
    pov_p_base=ef(m0,"s(poverty_rate)"), pov_p_spatial=ef(mS,"s(poverty_rate)")
  )
}

sets <- list(
  list("a_all_2002_2023",       2002:2023),
  list("b_excl_2020_2021",      setdiff(2002:2023, 2020:2021)),
  list("c_excl_2020_2023",      2002:2019)
)

res <- bind_rows(lapply(sets, function(s) run_set(s[[1]], s[[2]])))
write.csv(res, path_tab("covid_sensitivity.csv"), row.names=FALSE)

cat("\n================ COVID SENSITIVITY (side by side) ================\n")
print(res, row.names=FALSE)
cat("\n--- interpretation rows ---\n")
for(i in 1:nrow(res)){
  r<-res[i,]
  cat(sprintf("[%s] N_suic=%d | suicide latRR=%.3f (p=%.2g) | povRR=%.3f (p=%.2g)\n   identification: lat p_base=%.3g -> p_spatial=%.3f (absorbed) ; pov p_spatial=%.3g (survives) ; dev=%.1f%%\n",
    r$set, r$n_suicide, r$suic_latRR, r$suic_latP, r$suic_povRR, r$suic_povP,
    r$lat_p_base, r$lat_p_spatial, r$pov_p_spatial, r$dev))
}


## ==========================================================================
## (3) Year-by-year regional latitude gradient
## ==========================================================================
# gradient-over-time: north-south gradient of age-standardized suicide rate per year 2002-2023
# For each year: fit ASR ~ abslat across comunas, record slope (per degree) + r.
# Then test whether slope TRENDS over time (slope ~ year).
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
D  <- read.csv(path_derived("deaths_long.csv"))
P  <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")] %>% mutate(abslat=abs(lat))

years <- 2002:2023

# WHO World Standard Population weights by 5-yr age group (0-4 ... 80-84, 85+) = 18 groups.
# Our age groups g=0..16 (17 groups). g maps to 5-yr bands 0-4,5-9,...,75-79,80+.
# WHO weights (per 100000), collapsing the WHO 80-84 & 85+ into one 80+ band for g=16.
who <- c(8860,8690,8600,8470,8220,7930,7610,7150,6590,6040,5370,4550,3720,2960,2210,1520,
         (910+630+440))  # 80+ collapse  -> length 17, g=0..16
who <- who/sum(who)
names(who) <- 0:16

# Age-specific suicide rate per comuna-year: deaths(com,g,year)/pop(com,g,year) over both sexes
suic <- D %>% filter(cause=="Suicide", year %in% years) %>%
  group_by(com,g,year) %>% summarise(d=sum(deaths),.groups="drop")
pop  <- P %>% filter(year %in% years) %>%
  group_by(com,g,year) %>% summarise(pop=sum(pop),.groups="drop")

cy <- pop %>% left_join(suic,by=c("com","g","year")) %>%
  mutate(d=ifelse(is.na(d),0,d),
         rate = ifelse(pop>0, d/pop, NA_real_),
         w = who[as.character(g)])

# WHO-standardized rate per comuna-year (per 100,000), only over age groups with pop>0
asr <- cy %>% filter(!is.na(rate)) %>%
  group_by(com,year) %>%
  summarise(asr = sum(w*rate, na.rm=TRUE)/sum(w[!is.na(rate)]) * 1e5,
            totpop = sum(pop),
            .groups="drop")

asr <- asr %>% left_join(cs, by="com") %>% filter(!is.na(abslat))

# Per-year regression ASR ~ abslat across comunas, weighted by total population
res <- lapply(years, function(yy){
  dd <- asr %>% filter(year==yy, totpop>0)
  if(nrow(dd) < 10) return(NULL)
  m  <- lm(asr ~ abslat, data=dd, weights=totpop)
  cm <- summary(m)$coefficients
  # unweighted pearson r between asr and abslat
  rr <- suppressWarnings(cor(dd$asr, dd$abslat))
  data.frame(year=yy,
             slope=cm["abslat","Estimate"],
             se=cm["abslat","Std. Error"],
             p=cm["abslat","Pr(>|t|)"],
             r=rr,
             n_comuna=nrow(dd))
})
res <- bind_rows(res)
write.csv(res, path_tab("gradient_over_time.csv"), row.names=FALSE)

# Trend test: yearly slope ~ year
tm <- lm(slope ~ year, data=res)
ts <- summary(tm)$coefficients
trend_slope <- ts["year","Estimate"]
trend_p     <- ts["year","Pr(>|t|)"]
# also weighted by inverse-variance (1/se^2)
tmw <- lm(slope ~ year, data=res, weights=1/se^2)
tsw <- summary(tmw)$coefficients

cat("=== Yearly north-south gradient of WHO-standardized suicide ASR ===\n")
print(res, row.names=FALSE, digits=4)
cat(sprintf("\nTrend (slope ~ year), unweighted: %+0.5f per yr, p=%.4g\n", trend_slope, trend_p))
cat(sprintf("Trend (slope ~ year), inv-var wt:  %+0.5f per yr, p=%.4g\n",
            tsw["year","Estimate"], tsw["year","Pr(>|t|)"]))
cat(sprintf("Mean yearly slope = %.4f ASR-units per degree (range %.3f to %.3f)\n",
            mean(res$slope), min(res$slope), max(res$slope)))
cat(sprintf("Mean yearly r = %.3f\n", mean(res$r)))

# Figure
p1 <- ggplot(res, aes(year, slope)) +
  geom_hline(yintercept=0, linetype="dashed", color="grey60") +
  geom_ribbon(aes(ymin=slope-1.96*se, ymax=slope+1.96*se), fill="#9ecae1", alpha=0.35) +
  geom_line(color="#2c7fb8", linewidth=0.7) +
  geom_point(color="#08519c", size=2) +
  geom_smooth(method="lm", se=TRUE, color="#d95f0e", fill="#fec44f", alpha=0.25, linewidth=0.9) +
  labs(title="North-south gradient of suicide ASR over time (Chile, 2002-2023)",
       subtitle=sprintf("Slope of WHO-standardized ASR on |latitude| per year; trend p=%.3g", trend_p),
       x="Year", y="Gradient: ASR per +1° latitude (per 100,000)") +
  theme_minimal(base_size=12)
ggsave(path_fig("fig_gradient_over_time.png"), p1, width=9, height=5.2, dpi=140)
cat("\nWrote outputs/tables/gradient_over_time.csv and outputs/figures/fig_gradient_over_time.png\n")


## ==========================================================================
## (4) Time-varying poverty check, 2018-2021
## ==========================================================================
# TASK timevarying-poverty: probe the anachronism caveat.
# Refit the 2018-2021 suicide focal model with CASEN-2020 poverty vs CASEN-2022 poverty.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(mgcv)})
y0 <- 2018; y1 <- 2021

D <- read.csv(path_derived("deaths_long.csv"))
P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat","lon")]
cov <- read.csv(path_derived("comuna_covariates.csv")); names(cov)[names(cov)=="comuna_code"] <- "com"

# --- (1) rank stability 2020 vs 2022 ---
both <- cov[!is.na(cov$poverty_rate)&!is.na(cov$poverty_rate_2020),]
cat(sprintf("[1] 2020 vs 2022 poverty: Pearson=%.3f  Spearman=%.3f  N=%d  mean|diff|=%.2fpp\n",
  cor(both$poverty_rate,both$poverty_rate_2020),
  cor(both$poverty_rate,both$poverty_rate_2020,method="spearman"),
  nrow(both), mean(abs(both$poverty_rate-both$poverty_rate_2020))))

# --- expected counts (canonical indirect standardization on the window) ---
Dw <- D %>% filter(year>=y0, year<=y1)
Pw <- P %>% filter(year>=y0, year<=y1)
py  <- Pw %>% group_by(com,g) %>% summarise(py=sum(pop),.groups="drop")
Pg  <- py %>% group_by(g) %>% summarise(Pg=sum(py),.groups="drop")
dcg <- Dw %>% group_by(com,g,cause) %>% summarise(dn=sum(deaths),.groups="drop")
natr<- dcg %>% group_by(cause,g) %>% summarise(Dn=sum(dn),.groups="drop") %>%
       left_join(Pg,by="g") %>% mutate(rate=Dn/Pg)
expc<- py %>% left_join(natr,by="g",relationship="many-to-many") %>%
       mutate(e=py*rate) %>% group_by(cause,com) %>% summarise(expected=sum(e,na.rm=TRUE),.groups="drop")
dcc <- Dw %>% group_by(cause,com) %>% summarise(deaths=sum(deaths),.groups="drop")

fitfun <- function(povcol){
  base <- cs %>% left_join(cov[,c("com",povcol,"pct_rural","pct_indigenous")],by="com") %>%
    mutate(abslat=abs(lat), poverty=.data[[povcol]]) %>%
    filter(!is.na(poverty)&!is.na(pct_rural)&!is.na(pct_indigenous)) %>%
    mutate(region_f=factor(substr(sprintf("%05d",com),1,2)),
           zPov=scale(poverty)[,1],zLat=scale(abslat)[,1],
           zRur=scale(pct_rural)[,1],zInd=scale(pct_indigenous)[,1])
  sd <- base %>% left_join(subset(dcc,cause=="Suicide")%>%transmute(com,td=deaths),by="com") %>%
    left_join(subset(expc,cause=="Suicide")%>%transmute(com,expected),by="com") %>%
    mutate(deaths=ifelse(is.na(td),0,td),
           expected=ifelse(is.na(expected)|expected<=0,1e-4,expected))
  # focal smooth model (poverty smooth)
  m0 <- gam(deaths~s(poverty,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+offset(log(expected)),
            family=nb(),data=sd)
  mS <- gam(deaths~s(poverty,k=5)+s(abslat,k=5)+pct_rural+pct_indigenous+s(region_f,bs="re")+s(lon,lat,k=30)+offset(log(expected)),
            family=nb(),data=sd)
  # linear per-SD RR model (matrix-style) for a single poverty RR number
  ml <- gam(deaths~zPov+zLat+zRur+zInd+offset(log(expected)),family=nb(),data=sd)
  ct <- summary(ml)$p.table
  ef <- function(m,t) summary(m)$s.table[t,"p-value"]
  list(n=sum(sd$deaths),
       povRR=exp(ct["zPov",1]), povRR_lo=exp(ct["zPov",1]-1.96*ct["zPov",2]),
       povRR_hi=exp(ct["zPov",1]+1.96*ct["zPov",2]), povP_lin=ct["zPov",4],
       latRR=exp(ct["zLat",1]), latP_lin=ct["zLat",4],
       pov_p_base=ef(m0,"s(poverty)"), pov_p_spatial=ef(mS,"s(poverty)"),
       lat_p_base=ef(m0,"s(abslat)"), lat_p_spatial=ef(mS,"s(abslat)"),
       dev=summary(m0)$dev.expl*100)
}

r22 <- fitfun("poverty_rate")        # CASEN 2022 (canonical)
r20 <- fitfun("poverty_rate_2020")   # CASEN 2020

fmt <- function(r,lab) sprintf(
  "[%s] N=%d  povRR/SD=%.3f [%.3f,%.3f] (lin p=%.2g) | pov smooth: base p=%.2g -> spatial p=%.2g (survives?) | latRR/SD=%.3f (p=%.2g) lat smooth base p=%.2g->spatial p=%.3f | dev=%.1f%%\n",
  lab,r$n,r$povRR,r$povRR_lo,r$povRR_hi,r$povP_lin,r$pov_p_base,r$pov_p_spatial,
  r$latRR,r$latP_lin,r$lat_p_base,r$lat_p_spatial,r$dev)
cat("\n[2] 2018-2021 suicide focal model, poverty source swap:\n")
cat(fmt(r22,"CASEN2022"))
cat(fmt(r20,"CASEN2020"))

out <- data.frame(
  poverty_source=c("CASEN2022","CASEN2020"),
  n_suicide=c(r22$n,r20$n),
  povRR_perSD=c(r22$povRR,r20$povRR),
  povRR_lo=c(r22$povRR_lo,r20$povRR_lo), povRR_hi=c(r22$povRR_hi,r20$povRR_hi),
  povP_linear=c(r22$povP_lin,r20$povP_lin),
  pov_smooth_p_base=c(r22$pov_p_base,r20$pov_p_base),
  pov_smooth_p_spatial=c(r22$pov_p_spatial,r20$pov_p_spatial),
  latRR_perSD=c(r22$latRR,r20$latRR),
  lat_smooth_p_spatial=c(r22$lat_p_spatial,r20$lat_p_spatial),
  dev_expl=c(r22$dev,r20$dev))
write.csv(out,path_tab("timevarying_poverty_2018_2021.csv"),row.names=FALSE)
cat("\nwrote outputs/tables/timevarying_poverty_2018_2021.csv\n")


## ==========================================================================
## (5) Consolidated temporal and spatial-cluster numbers
## ==========================================================================
# r3c --- collate every number the new "Spatial and temporal diagnostics" Results
# subsection quotes, so that each one has a single producing file, and recompute
# the one temporal statistic that exists only as prose in multiyear/MULTIYEAR_REPORT.md
# (the trend of the yearly latitude slope over the 22 years).
suppressPackageStartupMessages(library(dplyr))
OUT <- DIR_TAB

## ---- 1. yearly latitude slope: level and trend --------------------------------
g <- read.csv(path_tab("gradient_over_time.csv"))
fit_w  <- lm(slope ~ year, data=g, weights=1/se^2)      # inverse-variance weighted
fit_u  <- lm(slope ~ year, data=g)                      # unweighted
sw <- summary(fit_w)$coefficients["year",]
su <- summary(fit_u)$coefficients["year",]
yr <- data.frame(
  quantity = c("n_years","n_positive_slopes","n_significant_slopes","min_slope","max_slope",
               "mean_slope","mean_slope_2002_2012","mean_slope_2013_2023",
               "trend_per_year_ivw","trend_p_ivw","trend_per_year_unw","trend_p_unw"),
  value = c(nrow(g), sum(g$slope>0), sum(g$p<0.05), min(g$slope), max(g$slope),
            mean(g$slope), mean(g$slope[g$year<=2012]), mean(g$slope[g$year>=2013]),
            sw["Estimate"], sw["Pr(>|t|)"], su["Estimate"], su["Pr(>|t|)"]))
write.csv(yr, path_tab("yearly_gradient_trend.csv"), row.names=FALSE)
print(yr, row.names=FALSE)

## ---- 2. consolidated quote sheet ----------------------------------------------
sd_ <- read.csv(path_tab("spatial_diagnostics.csv"))
li  <- read.csv(path_tab("lisa_summary.csv"))
cat("\n=== per-cause global Moran's I, k=8 NN, before -> after ===\n")
print(sd_ %>% transmute(cause,
        before=round(moran_before_k8,3), p_before=moran_before_k8_p,
        after =round(moran_after_k8,3),  p_after =moran_after_k8_p,
        edf=round(edf,1)), row.names=FALSE)
cat(sprintf("\nrange BEFORE: %.3f to %.3f ; range AFTER: %.3f to %.3f\n",
            min(sd_$moran_before_k8), max(sd_$moran_before_k8),
            min(sd_$moran_after_k8),  max(sd_$moran_after_k8)))
cat("causes with non-significant residual I (p>=0.05, k=8): ",
    paste(sd_$cause[sd_$moran_after_k8_p>=0.05], collapse=", "), "\n")

cat("\n=== LISA summary ===\n")
print(li %>% transmute(surface, I=round(global_I,3), p=global_p,
                       HH,LL,HL,LH,NS,n_sig,n_nominal=n_sig_uncorrected,
                       expected_by_chance, min_q=signif(min_q,3)), row.names=FALSE)

## ---- 3. small-count / smoothing checks quoted in the text ---------------------
L <- read.csv(path_tab("lisa_comuna.csv"))
S <- read.csv(path_derived("comuna_stab_rate.csv")); L <- merge(L, S, by="com")
D <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
Rref <- sum(D$deaths[D$cause=="Suicide" & D$year>=2002 & D$year<=2023]) /
        sum(P$pop[P$year>=2002 & P$year<=2023]) * 1e5
L$smr_crude <- L$deaths/L$expected; L$smr_smooth <- L$rate/Rref
hh <- subset(L, cl_raw_smr=="High-High"); ll <- subset(L, cl_raw_smr=="Low-Low")
mag<- subset(L, region=="Magallanes y de la Antartica Chilena")
chk <- data.frame(
  quantity=c("Rref_per100k_yr","HH_n","HH_smr_min","HH_smr_max",
             "LL_n","LL_smr_min","LL_smr_max","LL_n_zero_deaths",
             "SantiagoEast_smr_min","SantiagoEast_smr_max",
             "Magallanes_crude_SMR","Magallanes_mean_smoothed_SMR",
             "PuntaArenas_crude_SMR","PuntaArenas_smoothed_SMR"),
  value=c(Rref, nrow(hh), min(hh$smr_crude), max(hh$smr_crude),
          nrow(ll), min(ll$smr_crude), max(ll$smr_crude), sum(ll$deaths==0),
          min(subset(ll, comuna %in% c("Las Condes","Vitacura","Providencia","Nunoa",
                                       "La Reina","Lo Barnechea"))$smr_crude),
          max(subset(ll, comuna %in% c("Las Condes","Vitacura","Providencia","Nunoa",
                                       "La Reina","Lo Barnechea"))$smr_crude),
          sum(mag$deaths)/sum(mag$expected), mean(mag$smr_smooth),
          L$smr_crude[L$comuna=="Punta Arenas"], L$smr_smooth[L$comuna=="Punta Arenas"]))
write.csv(chk, path_tab("cluster_context_numbers.csv"), row.names=FALSE)
cat("\n=== cluster context numbers ===\n"); print(chk, row.names=FALSE)
cat("\nDone.\n")

