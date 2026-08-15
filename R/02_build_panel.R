#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 02_build_panel.R — rebuild the derived mortality panel from the raw DEIS
##                    microdata, and validate it against the shipped panel.
##
## PAPER RESULTS PRODUCED
##   * data/derived/deaths_long.csv — the comuna x year x age-group x sex x cause
##     death panel on which every model in the paper is fitted.
##   * data/derived/region_month_raw.csv — region x calendar-month suicide counts
##     (input to the harmonic seasonal model, R/22; Figure 6, Table S4).
##   * data/derived/undetermined_comuna_age.csv — the 115 undetermined-intent
##     deaths by comuna and age group (input to R/40; Table S11, Figure S12).
##   * Methods, "Outcome classification and coding completeness" —
##     173,347 external-cause deaths 2002-2023, of which 38 lack a comuna of
##     residence and 10 lack a usable age; 40,725 suicides; 115 deaths of
##     undetermined intent (Y10-Y34, Y87.2).
##
## RAW-DATA GATED. This is the ONLY script (with R/04 part 3 and the last
## section of R/50) that needs the 829 MB DEIS CSV. If it is absent the script
## reports what is missing and exits without touching the shipped panel; every
## downstream script continues to work from data/derived/.
##
## INPUTS   data/raw/DEFUNCIONES_FUENTE_DEIS_1990_2023_CIFRAS_OFICIALES.csv
##            (fetch with Rscript R/01_download_raw.R deis)
##          data/derived/deaths_long.csv  (for validation only)
## OUTPUTS  data/derived/deaths_long.csv        (rewritten only if identical or
##                                               if OVERWRITE=TRUE below)
##          data/derived/region_month_raw.csv
##          data/derived/undetermined_comuna_age.csv
##          outputs/logs/02_build_panel.txt
##
## NOT REBUILT HERE: data/derived/pop_long.csv, the comuna x year x age x sex
## person-years from the INE base-2017 projections. The published run read them
## from an INE workbook whose file name changes between releases; the resulting
## panel (388,700,395 person-years over the 345 analysed comunas) ships in
## data/derived/ and is treated as an input. See data/raw/README.md.
##
## CODING RULES (identical to the published run)
##   window            years 2002-2023 inclusive
##   cause             from DIAG2 (underlying external cause), first 3 chars:
##                       Suicide   X60-X84     Transport V01-V99
##                       Falls     W00-W19     Drowning  W65-W74
##                       Poisoning X40-X49     Fire      X00-X09
##                       Homicide  X85-Y09
##                       Undetermined  Y10-Y34 and the 4-char code Y872
##   age               EDAD_TIPO == 1 (completed years) and EDAD_CANT present;
##                     age group g = pmin(age %/% 5, 16) -> 17 groups, 80+ top
##   sex               female = 1 if SEXO_NOMBRE == "Mujer", else 0
##   comuna            COD_COMUNA as integer, kept verbatim (including the
##                     unknown-residence code 99999, which is dropped later at
##                     the covariate join because it is not one of the 345
##                     analysed comunas)
## ---------------------------------------------------------------------------

## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

OVERWRITE <- FALSE   # TRUE = replace data/derived/deaths_long.csv even if it differs

if (!have_raw_deis()) {
  message("[02_build_panel] SKIPPED: ", DEIS_CSV, " not found.\n",
          "  The derived panel data/derived/deaths_long.csv ships with the repository,\n",
          "  so every downstream script still runs. To rebuild from source, run\n",
          "    Rscript R/01_download_raw.R deis\n",
          "  and then this script again.")
} else {

suppressPackageStartupMessages({ library(data.table); library(dplyr) })
sink(path_log("02_build_panel.txt"), split = TRUE)

grp5 <- function(a) pmin(a %/% 5L, 16L)

cat("reading the raw DEIS microdata (this takes a couple of minutes) ...\n")
d <- fread(DEIS_CSV, sep = ";", encoding = "Latin-1",
           select = c(1, 2, 3, 4, 5, 6, 9, 18),
           col.names = c("ANIO", "FECHA_DEF", "SEXO_NOMBRE", "EDAD_TIPO",
                         "EDAD_CANT", "COD_COMUNA", "DIAG1", "DIAG2"),
           colClasses = "character", showProgress = FALSE)
d[, year := as.integer(ANIO)]
d <- d[year >= Y0 & year <= Y1]
cat(sprintf("all deaths %d-%d: %d\n", Y0, Y1, nrow(d)))

d[, `:=`(L = substr(DIAG2, 1, 1),
         N = suppressWarnings(as.integer(substr(DIAG2, 2, 3))),
         X4 = substr(DIAG2, 1, 4))]
d[, cause := fifelse(L == "X" & N >= 60 & N <= 84, "Suicide",
            fifelse(L == "V",                       "Transport",
            fifelse(L == "W" & N >= 0  & N <= 19,   "Falls",
            fifelse(L == "W" & N >= 65 & N <= 74,   "Drowning",
            fifelse(L == "X" & N >= 40 & N <= 49,   "Poisoning",
            fifelse(L == "X" & N >= 0  & N <= 9,    "Fire",
            fifelse((L == "X" & N >= 85) | (L == "Y" & N <= 9), "Homicide",
                    NA_character_)))))))]
d[, undet := (L == "Y" & !is.na(N) & N >= 10 & N <= 34) | X4 == "Y872"]

cat(sprintf("external-cause deaths (V,W,X,Y): %d\n", sum(grepl("^[VWXY]", d$DIAG2))))
cat(sprintf("deaths in the seven analysed cause groups: %d\n", sum(!is.na(d$cause))))
cat(sprintf("deaths of undetermined intent (Y10-Y34, Y87.2): %d\n", sum(d$undet, na.rm = TRUE)))

d[, `:=`(etipo = suppressWarnings(as.integer(EDAD_TIPO)),
         age   = suppressWarnings(as.integer(EDAD_CANT)),
         com   = suppressWarnings(as.integer(COD_COMUNA)),
         female = as.integer(SEXO_NOMBRE == "Mujer"))]

## ---- (1) the analysis panel -----------------------------------------------
e <- d[!is.na(cause) & etipo == 1L & !is.na(age) & !is.na(com) & !is.na(female)]
e[, g := grp5(age)]
panel <- e[, .(deaths = .N), by = .(year, com, female, g, cause)]
setorder(panel, year, com, female, g, cause)
cat(sprintf("panel rows: %d ; panel deaths: %d ; suicides: %d\n",
            nrow(panel), sum(panel$deaths), sum(panel$deaths[panel$cause == "Suicide"])))

## ---- validation against the shipped panel ---------------------------------
ship <- as.data.table(read.csv(path_derived("deaths_long.csv")))
setorder(ship, year, com, female, g, cause)
cmp <- merge(as.data.frame(panel), as.data.frame(ship),
             by = c("year", "com", "female", "g", "cause"),
             all = TRUE, suffixes = c("_new", "_ship"))
cmp$deaths_new  <- ifelse(is.na(cmp$deaths_new), 0L, cmp$deaths_new)
cmp$deaths_ship <- ifelse(is.na(cmp$deaths_ship), 0L, cmp$deaths_ship)
nbad <- sum(cmp$deaths_new != cmp$deaths_ship)
cat(sprintf("\nvalidation vs data/derived/deaths_long.csv: %d of %d cells differ\n",
            nbad, nrow(cmp)))
if (nbad) print(utils::head(cmp[cmp$deaths_new != cmp$deaths_ship, ], 20))

if (nbad == 0L || OVERWRITE) {
  write.csv(as.data.frame(panel), path_derived("deaths_long.csv"), row.names = FALSE)
  cat("wrote data/derived/deaths_long.csv\n")
} else {
  cat("NOT overwriting the shipped panel (set OVERWRITE <- TRUE to force).\n")
}

## ---- (2) region x month suicide counts, for the harmonic model ------------
## Region = first one or two digits of the 5-digit comuna code; the file the
## seasonal model reads carries the DEIS region NAME, so it is reproduced here
## through the same region labels used by the published extraction.
REGNAME <- c(`1`  = "De Tarapacá", `2` = "De Antofagasta", `3` = "De Atacama",
             `4`  = "De Coquimbo", `5` = "De Valparaíso",
             `6`  = "Del Libertador B. O'Higgins", `7` = "Del Maule",
             `8`  = "Del Bíobío", `9` = "De La Araucanía",
             `10` = "De Los Lagos",
             `11` = "De Aisén del Gral. C. Ibáñez del Campo",
             `12` = "De Magallanes y de La Antártica Chilena",
             `13` = "Metropolitana de Santiago", `14` = "De Los Ríos",
             `15` = "De Arica y Parinacota", `16` = "De Ñuble")
su <- e[cause == "Suicide"]
su[, month := as.integer(substr(FECHA_DEF, 6, 7))]
su[, reg := com %/% 1000L]
rm_counts <- su[!is.na(month) & reg %in% as.integer(names(REGNAME)),
                .(n = .N), by = .(reg, month)]
rm_counts[, region := REGNAME[as.character(reg)]]
setorder(rm_counts, reg, month)
utils::write.table(rm_counts[, .(region, month, n)],
                   path_derived("region_month_raw.csv"),
                   sep = ";", row.names = FALSE, col.names = FALSE,
                   quote = FALSE, fileEncoding = "UTF-8")
cat(sprintf("wrote data/derived/region_month_raw.csv (%d suicides with valid month+region)\n",
            sum(rm_counts$n)))

## ---- (3) undetermined-intent deaths by comuna x age group ------------------
## Age handling follows the published extraction: EDAD_TIPO 2-4 (months, days,
## hours) count as age 0; only records with no usable age at all are dropped.
u <- d[undet == TRUE]
u[, ageyrs := fifelse(etipo == 1L & !is.na(age), age,
             fifelse(etipo %in% 2:4, 0L, NA_integer_))]
u <- u[!is.na(ageyrs) & !is.na(com)]
ua <- u[, .(ud = .N), by = .(com, g = grp5(ageyrs))]
setorder(ua, com, g)
utils::write.csv(as.data.frame(ua), path_derived("undetermined_comuna_age.csv"),
                 row.names = FALSE)
cat(sprintf("wrote data/derived/undetermined_comuna_age.csv (%d rows, %d deaths)\n",
            nrow(ua), sum(ua$ud)))

sink()
message("[02_build_panel] done.")
} # end raw-data gate
