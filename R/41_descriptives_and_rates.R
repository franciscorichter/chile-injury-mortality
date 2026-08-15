#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 41_descriptives_and_rates.R
##
## PAPER RESULTS PRODUCED
##   * Table S1 — regional age-standardized (WHO) and crude suicide rates,
##     Aysen 15.1 ... Metropolitana 8.1 per 100,000.
##   * Results, "Data sources and descriptive overview" — the regional gradient
##     0.18 per 100,000 per degree south, r = 0.77, R2 = 0.59, p = 5.4e-4.
##   * data/derived/comuna_stab_rate.csv — the empirical-Bayes stabilized comuna
##     age-standardized rate mapped in Figure 1 (Methods, "Small-area rate
##     stabilization").
##   * Figure S4 (fig_sex_gradient.png)    — male slope 0.35, female 0.03.
##   * Figure S5 (fig_age_profile.png)     — male peak 33.4 at 80+; female ~5.4.
##   * Figure S6 (fig_gradient_by_age.png) — slopes 0.18-0.40, interaction p=0.16.
##   * Figure S7 (fig_age_heatmap.png).
##   * Figure S8 (fig_trend.png)           — peak 12.5 in 2008, 9.4 by 2023.
##
## INPUTS   data/derived/{deaths_long,pop_long,comuna_suicide,chile_lat}.csv
## OUTPUTS  outputs/tables/regional_asr_2002_2023.csv
##          data/derived/{comuna_stab_rate,trend_national,age_profile,
##                        age_region_rates,gradient_by_age,sex_region_asr}.csv
##          outputs/figures/fig_{trend,age_profile,age_heatmap,
##                              gradient_by_age,sex_gradient}.png
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## (1) Regional age-standardized suicide rates (Table S1)
## ==========================================================================
suppressPackageStartupMessages({library(dplyr)})
who <- c(8.86,8.69,8.60,8.47,8.22,7.93,7.61,7.15,6.59,6.04,5.37,4.55,3.72,2.96,2.21,1.52, 0.91+0.44+0.15+0.04+0.005)
who <- who/sum(who)
short <- c("15"="Arica y Parinacota","1"="Tarapaca","2"="Antofagasta","3"="Atacama","4"="Coquimbo",
 "5"="Valparaiso","13"="Metropolitana","6"="O'Higgins","7"="Maule","16"="Nuble","8"="Biobio",
 "9"="La Araucania","14"="Los Rios","10"="Los Lagos","11"="Aysen","12"="Magallanes")
D <- read.csv(path_derived("deaths_long.csv")); P <- read.csv(path_derived("pop_long.csv"))
cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","lat")]
reg <- function(com) com %/% 1000L
dd <- D %>% filter(cause=="Suicide", year>=2002, year<=2023) %>% mutate(reg=reg(com)) %>%
      group_by(reg,g) %>% summarise(deaths=sum(deaths),.groups="drop")
pp <- P %>% filter(year>=2002, year<=2023) %>% mutate(reg=reg(com)) %>%
      group_by(reg,g) %>% summarise(py=sum(pop),.groups="drop")
asr <- expand.grid(reg=c(1:16), g=0:16) %>% left_join(dd,by=c("reg","g")) %>% left_join(pp,by=c("reg","g")) %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths), r=deaths/py, w=who[g+1]) %>%
  group_by(reg) %>% summarise(asr=sum(w*r)*1e5, crude=sum(deaths)/sum(py)*1e5, n=sum(deaths),.groups="drop")
rlat <- cs %>% mutate(reg=reg(com)) %>% group_by(reg) %>% summarise(lat=mean(lat),.groups="drop")
asr <- asr %>% left_join(rlat,by="reg") %>% mutate(region=short[as.character(reg)], south=-lat) %>% arrange(desc(asr))
cat("=== Regional WHO-standardized suicide ASR, 2002-2023 ===\n")
print(asr %>% transmute(region, asr=round(asr,1), crude=round(crude,1), n) , n=16)
m <- lm(asr~south, data=asr); r <- cor(asr$asr, asr$south)
cat(sprintf("\nGRADIENT: slope = %.3f ASR/degree south | r = %.2f | R2 = %.2f | p = %.2g\n",
    coef(m)[2], r, summary(m)$r.squared, summary(m)$coefficients[2,4]))
cat(sprintf("range: min %.1f (%s) ... max %.1f (%s) ; Metropolitana %.1f\n",
    min(asr$asr), asr$region[which.min(asr$asr)], max(asr$asr), asr$region[which.max(asr$asr)],
    asr$asr[asr$region=="Metropolitana"]))
natpy <- sum(pp$py); natd <- sum(dd$deaths)
cat(sprintf("national: total suicides %d ; crude %.1f/100k/yr ; person-years %.0f\n", natd, natd/natpy*1e5, natpy))
write.csv(asr %>% transmute(reg,region,asr=round(asr,2),crude=round(crude,2),n,lat=round(lat,2)),
          path_tab("regional_asr_2002_2023.csv"), row.names=FALSE)


## ==========================================================================
## (2) Empirical-Bayes stabilized comuna rates (Figure 1 map layer)
## ==========================================================================
# Small-area (empirical-Bayes) age-standardized suicide rate per comuna, 2002-2023.
# Indirect age standardization (expected counts) + negative-binomial spatial smoother
# s(lon,lat), so small comunas borrow strength from neighbours (no small-count noise),
# while the N-S gradient is preserved. Runs off the aggregated 2002-2023 panel.
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(mgcv) })
YRS <- 2002:2023
nyr <- length(YRS)

deaths <- read.csv(path_derived("deaths_long.csv"))
pop    <- read.csv(path_derived("pop_long.csv"))

# suicide deaths by comuna x age group over the window
sd <- deaths %>% filter(cause=="Suicide", year %in% YRS)
dc  <- sd %>% group_by(com) %>% summarise(deaths=sum(deaths), .groups="drop")
dag <- sd %>% group_by(g)   %>% summarise(dn=sum(deaths),   .groups="drop")

# person-years by comuna x age group (sum population over window)
pca <- pop %>% filter(year %in% YRS) %>% group_by(com,g) %>%
  summarise(py=sum(pop), .groups="drop")
natpop  <- pca %>% group_by(g) %>% summarise(P=sum(py), .groups="drop")
natrate <- dag %>% left_join(natpop, by="g") %>% mutate(r=dn/P)      # national age-specific rate
expc <- pca %>% left_join(natrate, by="g") %>% mutate(e=py*r) %>%
  group_by(com) %>% summarise(expected=sum(e,na.rm=TRUE), py=sum(py), .groups="drop")

cs <- read.csv(path_derived("comuna_suicide.csv"))[,c("com","pop","lat","lon")]
df <- cs %>% left_join(dc,by="com") %>% left_join(expc,by="com") %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths),
         expected=ifelse(is.na(expected)|expected<=0,1e-3,expected),
         py=ifelse(is.na(py),NA,py)) %>%
  filter(!is.na(py) & py>0)
Rref <- sum(df$deaths)/sum(df$py)*1e5                                # national rate /100k/yr (py = window person-years)
# spatial small-area smoother
m <- gam(deaths ~ s(lon,lat,k=40) + offset(log(expected)), family=nb(), data=df)
df$smr  <- predict(m,type="response")/df$expected                   # spatially-smoothed SMR
df$rate <- df$smr * Rref                                             # stabilized age-standardized rate /100k/yr
write.csv(df[,c("com","rate")], path_derived("comuna_stab_rate.csv"), row.names=FALSE)
cat(sprintf("national ref rate %.1f /100k/yr ; stabilized comuna rate: min %.1f median %.1f max %.1f (n=%d)\n",
            Rref, min(df$rate), median(df$rate), max(df$rate), nrow(df)))


## ==========================================================================
## (3) Sex, age, trend and gradient descriptives (Figures S4-S8)
## ==========================================================================
# Re-based 2002-2023 (N=40,725) regeneration of five supplement descriptive figures
# from the aggregated panel (multiyear/deaths_long.csv + multiyear/pop_long.csv).
#   fig_sex_gradient.png   fig_age_profile.png   fig_gradient_by_age.png
#   fig_age_heatmap.png    fig_trend.png
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
})
YEARS <- 2002:2023
who <- c(8.86,8.69,8.60,8.47,8.22,7.93,7.61,7.15,6.59,6.04,5.37,4.55,3.72,
         2.96,2.21,1.52, 0.91+0.44+0.15+0.04+0.005); who <- who/sum(who)  # g=0..16
mid5 <- c(seq(2,77,by=5), 82)                         # midpoints (g=0..16)
asr_fun <- function(deaths_by_g, py_by_g) sum(who * (deaths_by_g / py_by_g)) * 1e5

## ---- panel ------------------------------------------------------------------
d0 <- read.csv(path_derived("deaths_long.csv")) %>%
  filter(cause=="Suicide", year %in% YEARS) %>%
  mutate(sex=ifelse(female==1,"Female","Male"), reg=as.integer(substr(sprintf("%05d",com),1,2)))
p0 <- read.csv(path_derived("pop_long.csv")) %>%
  filter(year %in% YEARS) %>%
  mutate(sex=ifelse(female==1,"Female","Male"), reg=as.integer(substr(sprintf("%05d",com),1,2)))

lat <- read.csv(path_derived("chile_lat.csv"))[,c("reg","lat","lab")]

## display age band from group g  (g 2..5 ->10-29, 6..9 ->30-49, 10..13 ->50-69, 14..16 ->70+)
band_g <- function(g) cut(g, breaks=c(-1,1,5,9,13,16),
                          labels=c("0-9","10-29","30-49","50-69","70+"))

## ============================================================================
## (1) national age-standardized trend by sex, 2002-2023
## ============================================================================
natpop <- p0 %>% group_by(year,sex,g) %>% summarise(pop=sum(pop),.groups="drop")
natdea <- d0 %>% group_by(year,sex,g) %>% summarise(deaths=sum(deaths),.groups="drop")
trend <- expand.grid(year=YEARS, sex=c("Male","Female"), g=0:16) %>%
  left_join(natdea,by=c("year","sex","g")) %>% left_join(natpop,by=c("year","sex","g")) %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths)) %>%
  group_by(year,sex) %>% summarise(asr=asr_fun(deaths,pop),.groups="drop")
both <- natpop %>% group_by(year,g) %>% summarise(pop=sum(pop),.groups="drop") %>%
  left_join(natdea %>% group_by(year,g) %>% summarise(deaths=sum(deaths),.groups="drop"),by=c("year","g")) %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths)) %>% group_by(year) %>%
  summarise(asr=asr_fun(deaths,pop),.groups="drop") %>% mutate(sex="Both")
trend2 <- bind_rows(trend, both)
write.csv(trend2, path_derived("trend_national.csv"), row.names=FALSE)

bt <- trend2 %>% filter(sex=="Both")
peak_i <- which.max(bt$asr)
cat(sprintf("[TREND] both-sexes peak: %.2f /100k in %d ; 2023 value=%.2f ; 2002 value=%.2f\n",
            bt$asr[peak_i], bt$year[peak_i], bt$asr[bt$year==2023], bt$asr[bt$year==2002]))

trend2$sex <- factor(trend2$sex, levels=c("Male","Both","Female"),
                     labels=c("Male","Both sexes","Female"))
gt <- ggplot(trend2, aes(year, asr, colour=sex)) +
  geom_line(linewidth=0.9) + geom_point(size=1.4) +
  scale_colour_manual(values=c("Male"="#9e1b32","Both sexes"="#404040","Female"="#e3936b"), name=NULL) +
  scale_x_continuous(breaks=seq(2002,2023,3)) +
  labs(x=NULL, y="Age-standardized rate / 100,000",
       title="Chile: national suicide rate, 2002–2023",
       subtitle="WHO World-Standard age-standardized rate, by sex") +
  theme(legend.position=c(0.99,0.99), legend.justification=c(1,1))
ggsave(path_fig("fig_trend.png"), gt, width=6.4, height=4.0, dpi=200, bg="white")
cat("wrote fig_trend.png\n")

## ============================================================================
## (2) national lifecourse profile by sex (5-yr groups)
## ============================================================================
dn <- d0 %>% group_by(sex,g) %>% summarise(deaths=sum(deaths),.groups="drop")
pn <- p0 %>% group_by(sex,g) %>% summarise(py=sum(pop),.groups="drop")
prof <- expand.grid(sex=c("Male","Female"), g=0:16) %>%
  left_join(dn,by=c("sex","g")) %>% left_join(pn,by=c("sex","g")) %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths), rate=deaths/py*1e5, age_mid=mid5[g+1])
write.csv(prof, path_derived("age_profile.csv"), row.names=FALSE)

mpk <- prof %>% filter(sex=="Male"); mi <- which.max(mpk$rate)
fpk <- prof %>% filter(sex=="Female"); fi <- which.max(fpk$rate)
cat(sprintf("[AGE] male peak %.1f /100k at age %d ; female peak %.1f /100k at age %d\n",
            mpk$rate[mi], mpk$age_mid[mi], fpk$rate[fi], fpk$age_mid[fi]))

gp <- ggplot(prof %>% filter(age_mid>=12), aes(age_mid, rate, colour=sex)) +
  geom_line(linewidth=1) + geom_point(size=1.6) +
  scale_colour_manual(values=PAL_SEX, name=NULL) +
  scale_x_continuous(breaks=seq(15,80,10)) +
  labs(x="Age (years)", y="Suicide rate / 100,000 (2002–2023)",
       title="Age profile of suicide in Chile, by sex",
       subtitle="Age-specific suicide rate, pooled 2002–2023") +
  theme(legend.position=c(0.02,0.98), legend.justification=c(0,1))
ggsave(path_fig("fig_age_profile.png"), gp, width=6.4, height=4.2, dpi=200, bg="white")
cat("wrote fig_age_profile.png\n")

## ============================================================================
## (3) age-band x region heatmap (both sexes) + region rates table
## ============================================================================
BANDS <- c("10-29","30-49","50-69","70+")
db <- d0 %>% mutate(b=band_g(g)) %>% filter(b %in% BANDS) %>%
  group_by(reg,b) %>% summarise(deaths=sum(deaths),.groups="drop")
pb <- p0 %>% mutate(b=band_g(g)) %>% filter(b %in% BANDS) %>%
  group_by(reg,b) %>% summarise(py=sum(pop),.groups="drop")
hb <- expand.grid(reg=1:16, b=BANDS) %>%
  left_join(db,by=c("reg","b")) %>% left_join(pb,by=c("reg","b")) %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths), rate=deaths/py*1e5) %>%
  left_join(lat,by="reg")
hb$b <- factor(hb$b, levels=BANDS)
write.csv(hb, path_derived("age_region_rates.csv"), row.names=FALSE)

hbh <- hb
hbh$lab <- factor(hbh$lab, levels=lat$lab[order(-lat$lat)])   # N (top) -> S (bottom)
gh <- ggplot(hbh, aes(b, lab, fill=rate)) +
  geom_tile(colour="white") +
  geom_text(aes(label=round(rate)), size=2.7, colour=INK) +
  fill_seq("Rate") +
  labs(x="Age band", y=NULL, title="Age-specific suicide rate by region (N→S)",
       subtitle="Suicide rate / 100,000, pooled 2002–2023") +
  theme(panel.grid=element_blank(), legend.position="right")
ggsave(path_fig("fig_age_heatmap.png"), gh, width=6.0, height=6.6, dpi=200, bg="white")
cat("wrote fig_age_heatmap.png\n")

## ============================================================================
## (4) latitude gradient within each age band (OLS + 95%) + interaction p
## ============================================================================
hb$south <- -hb$lat
gb <- hb %>% group_by(b) %>%
  summarise(slope=coef(lm(rate~south))[2],
            r=cor(rate,south),
            p=summary(lm(rate~south))$coefficients[2,4],
            r2=summary(lm(rate~south))$r.squared, .groups="drop")
write.csv(gb, path_derived("gradient_by_age.csv"), row.names=FALSE)
cat("[GRADBYAGE] per-band slope/r/p:\n"); print(as.data.frame(gb))
cat(sprintf("[GRADBYAGE] slope range across bands: %.3f to %.3f\n",
            min(gb$slope), max(gb$slope)))

## interaction test (does slope differ across bands?)
full <- lm(rate ~ south * b, data=hb)
red  <- lm(rate ~ south + b, data=hb)
an   <- anova(red, full)
cat(sprintf("[GRADBYAGE] interaction (south x band) F=%.2f df=(%d,%d) p=%.4f\n",
            an$F[2], an$Df[2], an$Res.Df[2], an$`Pr(>F)`[2]))

gg <- ggplot(hb, aes(south, rate)) +
  geom_smooth(method="lm", se=TRUE, colour=SUICIDE, fill=ribbon_fill, linewidth=0.7) +
  geom_point(size=1.8, colour="#7a0a0a") +
  facet_wrap(~b, scales="free_y", nrow=1) +
  scale_x_continuous(breaks=c(20,35,50), labels=function(x) paste0(x,"°S")) +
  labs(x="Latitude (degrees south)", y="Rate / 100,000",
       title="North–south gradient within age bands",
       subtitle="Region-level OLS fit (95% CI), pooled 2002–2023") +
  theme(panel.grid.minor=element_blank())
ggsave(path_fig("fig_gradient_by_age.png"), gg, width=8.6, height=3.4, dpi=200, bg="white")
cat("wrote fig_gradient_by_age.png\n")

## ============================================================================
## (5) sex-stratified latitude gradient (regional WHO-ASR by sex)
## ============================================================================
sd <- d0 %>% group_by(reg,sex,g) %>% summarise(deaths=sum(deaths),.groups="drop")
sp <- p0 %>% group_by(reg,sex,g) %>% summarise(py=sum(pop),.groups="drop")
sasr <- expand.grid(reg=1:16, sex=c("Male","Female"), g=0:16) %>%
  left_join(sd,by=c("reg","sex","g")) %>% left_join(sp,by=c("reg","sex","g")) %>%
  mutate(deaths=ifelse(is.na(deaths),0,deaths), w=who[g+1]) %>%
  group_by(reg,sex) %>% summarise(asr=sum(w*deaths/py)*1e5,.groups="drop") %>%
  left_join(lat,by="reg") %>% mutate(south=-lat)
write.csv(sasr[,c("reg","lab","sex","asr","lat")], path_derived("sex_region_asr.csv"), row.names=FALSE)

cat("[SEXGRAD] sex-stratified ASR ~ degrees south:\n")
for(s in c("Male","Female")){
  m <- lm(asr ~ south, data=subset(sasr,sex==s)); ci <- confint(m)["south",]
  ct <- cor.test(subset(sasr,sex==s)$asr, subset(sasr,sex==s)$south)
  cat(sprintf("  %-7s slope=%.2f [%.2f,%.2f] r=%.2f R2=%.2f p=%.4f mean ASR=%.1f\n",
      s, coef(m)["south"], ci[1], ci[2], ct$estimate, summary(m)$r.squared, ct$p.value,
      mean(subset(sasr,sex==s)$asr)))
}
w <- sasr %>% select(reg,lab,sex,asr) %>% pivot_wider(names_from=sex,values_from=asr) %>%
  mutate(ratio=Male/Female)
cat(sprintf("[SEXGRAD] Male:Female ASR ratio across regions: %.1f-%.1f (median %.1f)\n",
    min(w$ratio),max(w$ratio),median(w$ratio)))

gs <- ggplot(sasr, aes(south, asr, colour=sex)) +
  geom_smooth(method="lm", se=TRUE, alpha=.15, linewidth=.8) +
  geom_point(size=2) +
  scale_colour_manual(values=PAL_SEX, name=NULL) +
  scale_x_continuous(labels=function(x) paste0(x,"°S")) +
  labs(x="Latitude (degrees south)", y="Age-standardized rate / 100,000",
       title="The north–south gradient holds within each sex",
       subtitle="Male and female age-standardized regional suicide rates, Chile, 2002–2023") +
  theme(legend.position=c(0.08,0.9))
ggsave(path_fig("fig_sex_gradient.png"), gs, width=6.6, height=4.4, dpi=200, bg="white")
cat("wrote fig_sex_gradient.png\n")

