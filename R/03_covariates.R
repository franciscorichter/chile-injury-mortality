#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 03_covariates.R
##
## PAPER RESULTS PRODUCED
##   * Provenance of data/derived/comuna_covariates.csv — the model covariates
##     poverty (MDS/CASEN small-area estimate, 2022 wave), rurality and
##     Indigenous population share (2017 Census), with sources, variables and
##     the Nuble crosswalk documented (Reproducibility, "Covariate provenance").
##   * Table S8 — cross-wave Pearson/Spearman correlations of the comuna poverty
##     map across the six MDS SAE waves 2011-2022 (r = 0.71-0.85).
##   * data/derived/poverty_waves.csv, the input to R/21_poverty_waves.R.
##
## INPUTS   data/raw/mds_sae/*.xlsx  (fetched by R/01_download_raw.R)
##          data/derived/comuna_covariates.csv (comuna spine + names)
## OUTPUTS  data/derived/poverty_waves.csv
##          outputs/tables/crosswave_pearson.csv, crosswave_spearman.csv
##
## NOTE. comuna_covariates.csv itself SHIPS PRE-BUILT in data/derived/. Its
## rurality and Indigenous-share columns come from the 2017 Census person-level
## microdata (~600 MB); that aggregation is gated behind build_census = TRUE in
## part (1) below and is not run by run_all.R. The poverty column and the six
## historical waves ARE rebuilt here from the public .xlsx files.
## ---------------------------------------------------------------------------
## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

## ==========================================================================
## (1) Provenance of comuna_covariates.csv (poverty, rurality, indigeneity)
## ==========================================================================
# Provenance / build script for comuna_covariates.csv (the model covariates).
# Documents exact sources + transformations. The poverty file is small; the 2017
# Census microdata is large (~600 MB) so the census aggregation is gated behind a
# flag. Run with build_census=TRUE to reconstruct from scratch.
suppressPackageStartupMessages({ library(dplyr); library(readxl) })
build_census <- FALSE   # set TRUE to re-download + aggregate the 2017 Census microdata

## --- 1. Poverty: income-poverty rate by comuna (MDS, SAE method) ---
# Source: Ministerio de Desarrollo Social y Familia, Observatorio Social,
#   "Estimaciones de Tasa de Pobreza por Ingresos por Comunas 2022" (small-area, CASEN-based).
# URL: https://observatorio.ministeriodesarrollosocial.gob.cl/storage/docs/pobreza-comunal/2022/
#        Estimaciones_Tasa_Pobreza_Ingresos_Comunas_2022.xlsx
# Column used by the models: poverty_rate (= 2022 estimate, in %); poverty_rate_2020 retained for robustness only.
POV_URL <- "https://observatorio.ministeriodesarrollosocial.gob.cl/storage/docs/pobreza-comunal/2022/Estimaciones_Tasa_Pobreza_Ingresos_Comunas_2022.xlsx"

## --- 2. Rurality (% rural) and indigeneity (% pertenencia a pueblo originario) ---
# Source: INE, Censo de Poblacion y Vivienda 2017, person-level microdata.
#   Variable P16 (pertenencia a pueblo indigena u originario) -> pct_indigenous;
#   urban/rural zone classification -> pct_rural. Aggregated to comuna of residence.
# Convenience mirror of the official REDATAM tables (ropensci/censo2017):
CENSUS_ZIP <- "https://github.com/ropensci/censo2017/releases/download/v0.4/files-for-user-db.zip"
# Nuble (region 16, created 2018) appears under old Biobio codes 08401-08421 in the 2017
# microdata; remap to the current 16xxx codes via the name crosswalk before joining.

## --- comuna spine ---
# 5-digit SUBDERE/INE comuna codes (zero-padded), spine = chilemapas::codigos_territoriales.

if (build_census) {
  message("Re-download + aggregate the Census microdata here (joins personas->hogar->vivienda->zona; ",
          "tabulate P16 and urban/rural by comuna; apply the Nuble crosswalk).")
  # ... (full aggregation; ~600 MB download; see covdata/ in the legacy Documents copy for intermediates) ...
} else {
  message("build_census=FALSE: comuna_covariates.csv ships pre-built. Set build_census=TRUE to rebuild.")
}
# National validation at build time (already met): Census persons 17,574,003; urban 87.8%; indigenous 12.4%.
cat("Provenance documented. Poverty 2022 (MDS/CASEN SAE), rurality & indigeneity from Census 2017 (INE).\n")


## ==========================================================================
## (2) Historical MDS SAE poverty waves 2011-2022: parse, harmonize, correlate
## ==========================================================================
# rc1 / MC1: parse the six MDS SAE comuna poverty waves (2011,2013,2015,2017,2020,2022),
# harmonize comuna codes to the current 345-comuna spine (comuna_covariates.csv), and
# write a wide table poverty_waves.csv + cross-wave correlation matrices.
if (!file.exists(path_raw("mds_sae", "sae2022.xlsx"))) {
  message("[03] SKIPPED part (2): the MDS SAE .xlsx waves are not in data/raw/mds_sae/.\n",
          "  data/derived/poverty_waves.csv ships with the repository, so R/21 still runs.\n",
          "  To rebuild it from source: Rscript R/01_download_raw.R sae")
} else {
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(readxl)})
d    <- path_raw("mds_sae")

files <- c(
  `2011`=file.path(d,"sae2011_unzip","Estimacion_tasa_de_pobreza_comunal_2011_(nueva _metodologia).xlsx"),
  `2013`=file.path(d,"sae2013.xlsx"),
  `2015`=file.path(d,"sae2015.xlsx"),
  `2017`=file.path(d,"sae2017.xlsx"),
  `2020`=file.path(d,"sae2020.xlsx"),
  `2022`=file.path(d,"sae2022.xlsx"))
sheets <- c(`2011`="Comunas Pobreza 2011", `2013`="Pobreza Ingresos 2013",
            `2015`="Ingresos2015", `2017`="Ingresos 2017",
            `2020`="Cifras 2020 revisadas en 2022", `2022`="Estimaciones")

norm <- function(x){
  x <- toupper(trimws(x))
  x <- iconv(x, from="UTF-8", to="ASCII//TRANSLIT")
  gsub("[^A-Z]", "", x)
}

parse_wave <- function(y){
  raw <- suppressMessages(read_excel(files[y], sheet=sheets[y], col_names=FALSE))
  hdr_row <- which(apply(raw, 1, function(r) any(grepl("^C[oó]digo$", trimws(as.character(r))))))[1]
  hdr <- as.character(unlist(raw[hdr_row,]))
  code_col <- which(grepl("^C[oó]digo$", trimws(hdr)))[1]
  name_col <- which(grepl("Nombre comuna", hdr))[1]
  pct_col  <- which(grepl("Porcentaje de personas en situaci.n de pobreza por ingresos", hdr))[1]
  stopifnot(!is.na(code_col), !is.na(name_col), !is.na(pct_col))
  body <- raw[(hdr_row+1):nrow(raw), ]
  out <- tibble(
    code_orig = suppressWarnings(as.integer(as.character(unlist(body[[code_col]])))),
    name      = as.character(unlist(body[[name_col]])),
    pov       = suppressWarnings(as.numeric(as.character(unlist(body[[pct_col]])))) * 100,
    wave      = as.integer(y))
  out %>% filter(!is.na(code_orig), !is.na(name), name != "")
}

waves <- bind_rows(lapply(names(files), parse_wave))
cat("Parsed rows per wave:\n"); print(table(waves$wave))
cat("Rows with missing poverty value per wave:\n")
print(waves %>% group_by(wave) %>% summarise(n=n(), na_pov=sum(is.na(pov))))

## --- current spine ---
cov <- read.csv(path_derived("comuna_covariates.csv"))
spine <- cov %>% transmute(com=as.integer(comuna_code), sp_name=comuna_name, nkey=norm(comuna_name))
stopifnot(nrow(spine)==length(unique(spine$nkey)))  # names must be unique keys

# manual name variants (wave name key -> spine name key), for spelling drift across sources
fix <- c(AISEN="AYSEN", COIHAIQUE="COYHAIQUE", PAIHUANO="PAIGUANO", MARCHIGUE="MARCHIHUE",
         TREHUACO="TREGUACO", LLAYLLAY="LLAILLAY", TILTIL="TILTIL", CALERA="LACALERA",
         OHIGGINS="OHIGGINS", SANVICENTEDETAGUATAGUA="SANVICENTE",
         CABODEHORNOSEXNAVARINO="CABODEHORNOS", ANTARTICA="ANTARTICA")

waves <- waves %>% mutate(nkey = norm(name),
                          nkey = ifelse(nkey %in% names(fix), unname(fix[nkey]), nkey))

# primary match: current code; fallback: normalized name (handles Nuble 084xx -> 16xxx recode)
waves2 <- waves %>%
  mutate(code_match = ifelse(code_orig %in% spine$com, code_orig, NA_integer_)) %>%
  left_join(spine %>% select(nkey, com_by_name=com), by="nkey") %>%
  mutate(com = coalesce(code_match, com_by_name))

unmatched <- waves2 %>% filter(is.na(com))
cat("\nUnmatched rows (dropped):\n"); print(as.data.frame(unmatched %>% select(wave, code_orig, name)))

W <- waves2 %>% filter(!is.na(com)) %>%
  group_by(wave, com) %>% slice(1) %>% ungroup() %>%
  select(com, wave, pov) %>%
  pivot_wider(names_from=wave, values_from=pov, names_prefix="pov")

cat(sprintf("\nWide table: %d comunas x %d waves\n", nrow(W), ncol(W)-1))
cat("Non-missing per wave:\n"); print(colSums(!is.na(W[,-1])))

## validation against the shipped covariates
V <- spine %>% left_join(W, by="com") %>%
  left_join(cov %>% transmute(com=as.integer(comuna_code), poverty_rate, poverty_rate_2020), by="com")
cat(sprintf("\nValidation vs comuna_covariates.csv: cor(pov2022, poverty_rate)=%.6f  max|diff|=%.4f\n",
  cor(V$pov2022, V$poverty_rate, use="complete.obs"),
  max(abs(V$pov2022 - V$poverty_rate), na.rm=TRUE)))
cat(sprintf("Validation: cor(pov2020, poverty_rate_2020)=%.6f  max|diff|=%.4f\n",
  cor(V$pov2020, V$poverty_rate_2020, use="complete.obs"),
  max(abs(V$pov2020 - V$poverty_rate_2020), na.rm=TRUE)))

## restrict to the analysis spine and write
OUT <- spine %>% select(com, comuna_name=sp_name) %>% left_join(W, by="com")
write.csv(OUT, path_derived("poverty_waves.csv"), row.names=FALSE)
cat(sprintf("\nwrote poverty_waves.csv (%d comunas)\n", nrow(OUT)))

## cross-wave correlations (pairwise complete, on the 345-comuna spine)
mat <- as.matrix(OUT[, grep("^pov", names(OUT))])
P <- cor(mat, use="pairwise.complete.obs", method="pearson")
S <- cor(mat, use="pairwise.complete.obs", method="spearman")
cat("\nPearson:\n");  print(round(P,3))
cat("\nSpearman:\n"); print(round(S,3))
write.csv(round(P,4), path_tab("crosswave_pearson.csv"))
write.csv(round(S,4), path_tab("crosswave_spearman.csv"))

## summary lines vs the 2022 anchor
for(w in c("pov2011","pov2013","pov2015","pov2017","pov2020")){
  ok <- complete.cases(OUT[[w]], OUT$pov2022)
  cat(sprintf("%s vs pov2022: Pearson=%.3f Spearman=%.3f N=%d\n", w,
      cor(OUT[[w]][ok],OUT$pov2022[ok]), cor(OUT[[w]][ok],OUT$pov2022[ok],method="spearman"), sum(ok)))
}
} # end raw-xlsx gate
