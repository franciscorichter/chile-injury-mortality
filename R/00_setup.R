## ---------------------------------------------------------------------------
## 00_setup.R — shared paths, constants, plotting theme and helpers.
##
## Paper results produced: none directly. Every other script in R/ sources this
## file first; it defines the repository-root resolution, the canonical data
## paths, and the shared ggplot2 visual system used by all manuscript figures
## (formerly theme_suicide.R in the working repository).
##
## Inputs : none.
## Outputs: none (side effects: global constants, theme_set()).
##
## Usage  : source("R/00_setup.R")     # from the repository root
##          source("00_setup.R")       # from inside R/
## ---------------------------------------------------------------------------

## --- 1. repository root -----------------------------------------------------
## Resolved by walking up from the working directory until the marker file
## run_all.R is found. No absolute paths and no dependency on the `here`
## package: a plain root variable is enough.
.find_repo_root <- function(start = normalizePath(getwd(), winslash = "/", mustWork = FALSE)) {
  d <- start
  for (i in 1:8) {
    if (file.exists(file.path(d, "run_all.R")) &&
        dir.exists(file.path(d, "R")) &&
        dir.exists(file.path(d, "data"))) return(d)
    p <- dirname(d)
    if (identical(p, d)) break
    d <- p
  }
  stop("Could not locate the repository root (no run_all.R found walking up from '",
       start, "'). Run scripts from the repository root, e.g. Rscript R/10_primary_spatial_models.R")
}

ROOT <- .find_repo_root()

DIR_DATA    <- file.path(ROOT, "data")
DIR_RAW     <- file.path(DIR_DATA, "raw")
DIR_DERIVED <- file.path(DIR_DATA, "derived")
DIR_OUT     <- file.path(ROOT, "outputs")
DIR_FIG     <- file.path(DIR_OUT, "figures")
DIR_TAB     <- file.path(DIR_OUT, "tables")
DIR_LOG     <- file.path(DIR_OUT, "logs")
DIR_MODELS  <- file.path(DIR_OUT, "models")   # large fitted objects; git-ignored

for (d in c(DIR_RAW, DIR_DERIVED, DIR_FIG, DIR_TAB, DIR_LOG, DIR_MODELS))
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)

path_raw     <- function(...) file.path(DIR_RAW, ...)
path_derived <- function(...) file.path(DIR_DERIVED, ...)
path_fig     <- function(...) file.path(DIR_FIG, ...)
path_tab     <- function(...) file.path(DIR_TAB, ...)
path_log     <- function(...) file.path(DIR_LOG, ...)
path_model   <- function(...) file.path(DIR_MODELS, ...)

## --- 2. analysis constants --------------------------------------------------
Y0 <- 2002L                       # first year of the mortality window
Y1 <- 2023L                       # last  year of the mortality window
YEARS <- Y0:Y1

## The seven external-cause groups, in the internal labelling of the panel.
## ICD-10 ranges (manuscript Table 3):
##   Suicide   X60-X84      Transport V01-V99     Falls      W00-W19
##   Drowning  W65-W74      Poisoning X40-X49     Fire       X00-X09
##   Homicide  X85-Y09     (Undetermined intent Y10-Y34, Y87.2 — sensitivity only)
CAUSES7 <- c("Suicide", "Falls", "Drowning", "Fire", "Poisoning", "Transport", "Homicide")

ICD10_RANGES <- data.frame(
  cause = c("Suicide", "Transport", "Falls", "Drowning", "Poisoning", "Fire",
            "Homicide", "Undetermined"),
  icd10 = c("X60-X84", "V01-V99", "W00-W19", "W65-W74", "X40-X49", "X00-X09",
            "X85-Y09", "Y10-Y34, Y87.2"),
  stringsAsFactors = FALSE
)

## WHO World Standard Population weights over the seventeen five-year age
## groups g = 0..16 (0-4, 5-9, ..., 75-79, 80+); used for the DIRECT
## age-standardized descriptive rates (manuscript Eq. 1).
WHO_STD <- local({
  w <- c(8.86, 8.69, 8.60, 8.47, 8.22, 7.93, 7.61, 7.15, 6.59, 6.04, 5.37,
         4.55, 3.72, 2.96, 2.21, 1.52, 0.91 + 0.44 + 0.15 + 0.04 + 0.005)
  w / sum(w)
})
AGE_MID5 <- c(seq(2, 77, by = 5), 82)   # age-group midpoints, g = 0..16

## Direct age standardization to the WHO World Standard.
asr_who <- function(deaths_by_g, py_by_g) sum(WHO_STD * (deaths_by_g / py_by_g)) * 1e5

## --- 3. loaders for the derived panel ---------------------------------------
## deaths_long.csv : year, com, female, g, cause, deaths   (comuna x year x age x sex)
## pop_long.csv    : com, female, g, year, pop             (INE mid-year projections)
load_deaths <- function() utils::read.csv(path_derived("deaths_long.csv"))
load_pop    <- function() utils::read.csv(path_derived("pop_long.csv"))
## comuna_suicide.csv is the 345-comuna analysis SPINE (com, name, lat, lon, pop).
## NOTE: its `deaths`/`rate` columns are a legacy 2018-2021 artefact and are NOT
## used by any model; `pop` (2018-2021 person-years) is used only as the
## population weight when aggregating covariates in the MAUP analysis, exactly
## as in the published run.
load_spine  <- function() utils::read.csv(path_derived("comuna_suicide.csv"))
load_covariates <- function() {
  cv <- utils::read.csv(path_derived("comuna_covariates.csv"))
  names(cv)[names(cv) == "comuna_code"] <- "com"
  cv
}

## --- 4. shared visual system (was theme_suicide.R) --------------------------
suppressPackageStartupMessages(library(ggplot2))

SUICIDE   <- "#9e1b32"                                   # signature colour
SEQ_RED   <- c("#fff7ec", "#fee8c8", "#fdd49e", "#fdae61",
               "#f46d43", "#d7301f", "#a50026", "#67000d")
DIV_COLS  <- c(low = "#2c6b8f", mid = "#f5f5f3", high = "#9e1b32")
PAL_SEX   <- c(Male = "#9e1b32", Female = "#e3936b")
PAL_BAND  <- c("North (<30°S)" = "#f0b27a", "Centre (30–38°S)" = "#dd6e42",
               "South (>38°S)" = "#9e1b32")
PAL_CAUSE <- c("Suicide" = "#9e1b32", "Homicide" = "#586168", "Transport" = "#6a8caf",
               "Falls" = "#8a9a5b", "Drowning" = "#3a7d7b", "Fire/smoke" = "#e0a458",
               "Accidental poisoning" = "#c56b4d", "Other accidents" = "#bca0a0")
INK <- "#2a2a2a"; SUBTLE <- "grey45"

theme_suicide <- function(base_size = 12, base_family = "Helvetica") {
  theme_minimal(base_size = base_size, base_family = base_family) %+replace%
    theme(
      plot.title       = element_text(face = "bold", size = rel(1.15), hjust = 0,
                                      colour = INK, margin = margin(b = 2)),
      plot.subtitle    = element_text(size = rel(0.82), colour = SUBTLE, hjust = 0,
                                      margin = margin(b = 9), lineheight = 1.05),
      plot.caption     = element_text(size = rel(0.68), colour = "grey55", hjust = 1,
                                      margin = margin(t = 8)),
      axis.title       = element_text(size = rel(0.85), colour = "grey25"),
      axis.title.x     = element_text(margin = margin(t = 6)),
      axis.title.y     = element_text(margin = margin(r = 6), angle = 90),
      axis.text        = element_text(colour = "grey40"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
      strip.text       = element_text(face = "bold", size = rel(0.82), colour = "grey25"),
      legend.title     = element_text(size = rel(0.78), colour = "grey25"),
      legend.text      = element_text(size = rel(0.76), colour = "grey30"),
      legend.key.height = unit(0.4, "cm"), legend.key.width = unit(0.4, "cm"),
      plot.background  = element_rect(fill = "white", colour = NA),
      plot.margin      = margin(12, 14, 10, 12)
    )
}
theme_set(theme_suicide())

scale_x_south <- function(...) scale_x_continuous(labels = function(x) paste0(x, "°S"), ...)
SRC         <- function(txt) labs(caption = txt)
fill_seq    <- function(name = "Rate") scale_fill_gradientn(colours = SEQ_RED, name = name,
                                                            na.value = "grey88")
fill_div    <- function(name, mid = 1) scale_fill_gradient2(low = DIV_COLS["low"],
                                                            mid = DIV_COLS["mid"],
                                                            high = DIV_COLS["high"],
                                                            midpoint = mid, name = name)
ribbon_fill <- "#f3d3cb"

## --- 5. small shared helpers ------------------------------------------------
## Rate ratio + 95% CI + p from the parametric table of an mgcv fit.
rr_ci <- function(model, term) {
  ct <- summary(model)$p.table
  if (!term %in% rownames(ct)) return(c(RR = NA, lo = NA, hi = NA, p = NA))
  b <- ct[term, 1]; s <- ct[term, 2]
  c(RR = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s), p = ct[term, 4])
}

## E-value (VanderWeele & Ding 2017).
evalue <- function(rr) { if (rr < 1) rr <- 1 / rr; rr + sqrt(rr * (rr - 1)) }

## Row-standardized k-nearest-neighbour and distance-band weight matrices, and
## the permutation Moran's I used throughout the paper (seed 7, 999 draws).
## These are the exact definitions of multiyear/moran_manual.R in the working
## repository, reproduced here so every script uses one implementation.
make_knn_W <- function(Dm, k) {
  n <- nrow(Dm); W <- matrix(0, n, n)
  for (i in seq_len(n)) { o <- order(Dm[i, ]); W[i, o[2:(k + 1)]] <- 1 }
  W / rowSums(W)
}
make_dband_W <- function(Dm, thr) {
  W <- (Dm > 0 & Dm <= thr) * 1
  rs <- rowSums(W); rs[rs == 0] <- 1
  W / rs
}
moran_perm <- function(r, W, nsim = 999, seed = 7) {
  n <- length(r); rc <- r - mean(r)
  I <- (n / sum(W)) * sum(W * outer(rc, rc)) / sum(rc^2)
  set.seed(seed)
  perm <- replicate(nsim, { p <- sample(rc); (n / sum(W)) * sum(W * outer(p, p)) / sum(p^2) })
  list(I = I, p = (1 + sum(perm >= I)) / (1 + nsim))
}

## Convenience: does the raw DEIS microdata CSV exist locally?
DEIS_CSV <- path_raw("DEFUNCIONES_FUENTE_DEIS_1990_2023_CIFRAS_OFICIALES.csv")
have_raw_deis <- function() file.exists(DEIS_CSV)

message(sprintf("[00_setup] repository root: %s", ROOT))
invisible(TRUE)
