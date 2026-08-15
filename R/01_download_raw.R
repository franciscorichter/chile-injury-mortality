#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## 01_download_raw.R — fetch the public raw inputs into data/raw/
##
## PAPER RESULTS PRODUCED: none directly. This script obtains the raw public
## inputs from their issuing agencies so that the derived panel in
## data/derived/ can be rebuilt from scratch (R/02_build_panel.R,
## R/03_covariates.R). Nothing downstream of data/derived/ needs it: the
## derived tables ship with the repository precisely so that every model,
## table and figure reproduces WITHOUT this download.
##
## The raw data are public but are NOT redistributed in this repository (see
## data/raw/README.md and the Data availability statement of the manuscript).
##
## WHAT IT FETCHES
##   1. DEIS/MINSAL death microdata, 1990-2023 "cifras oficiales" (~93 MB ZIP,
##      ~830 MB CSV). Needed by R/02_build_panel.R and by the raw-gated audit
##      sections of R/04 and R/50.
##   2. The six MDS / Observatorio Social comuna income-poverty SAE waves
##      (2011, 2013, 2015, 2017, 2020, 2022) as .xlsx (~350 KB total).
##      Needed by R/03_covariates.R.
##   3. Comuna-centroid elevations from the OpenTopoData SRTM 90 m API
##      (345 points, throttled to 1 request/1.2 s). Needed only to rebuild
##      data/derived/comuna_elevation.csv for R/32.
##
## WHAT IT DOES NOT FETCH
##   * INE population projections (base 2017). The published run read them from
##     an INE workbook; the resulting comuna x year x age x sex person-years are
##     shipped as data/derived/pop_long.csv. The current INE download page is
##     https://www.ine.gob.cl/estadisticas/sociales/demografia-y-vitales/
##     proyecciones-de-poblacion — the file name changes between releases, so it
##     is not scripted here.
##   * The 2017 Census person-level microdata (~600 MB), used once to build the
##     rurality and Indigenous-share columns of comuna_covariates.csv. See the
##     documented URL and procedure in R/03_covariates.R part (1).
##   * The DEIS health-facility registry snapshot: a moving daily export. The
##     exact snapshot used by the paper (2026-08-11) is frozen in
##     data/derived/deis_establecimientos_20260811.csv so R/32 is reproducible.
##
## Usage
##   Rscript R/01_download_raw.R            # everything
##   Rscript R/01_download_raw.R deis       # only the DEIS microdata
##   Rscript R/01_download_raw.R sae        # only the poverty waves
##   Rscript R/01_download_raw.R elevation  # only the elevation API pull
## ---------------------------------------------------------------------------

## --- locate and load the shared setup (paths, theme, helpers) --------------
.a <- commandArgs(trailingOnly = FALSE)
.f <- sub("^--file=", "", .a[grep("^--file=", .a)])
source(file.path(if (length(.f)) dirname(.f) else "R", "00_setup.R"))

what <- commandArgs(trailingOnly = TRUE)
if (!length(what)) what <- c("deis", "sae", "elevation")

fetch <- function(url, dest, timeout = 3600) {
  if (file.exists(dest)) { message("  already present: ", basename(dest)); return(invisible(TRUE)) }
  message("  downloading ", url)
  op <- options(timeout = timeout); on.exit(options(op))
  ok <- tryCatch({ utils::download.file(url, dest, mode = "wb", quiet = FALSE); TRUE },
                 error = function(e) { message("  FAILED: ", conditionMessage(e)); FALSE })
  invisible(ok)
}

## ===========================================================================
## 1. DEIS death microdata (~93 MB zip -> ~830 MB csv)
## ===========================================================================
if ("deis" %in% what) {
  message("[1/3] DEIS death microdata 1990-2023")
  zip <- path_raw("DEFUNCIONES_FUENTE_DEIS_1990_2023_CIFRAS_OFICIALES.zip")
  url <- paste0("https://repositoriodeis.minsal.cl/DatosAbiertos/VITALES/",
                "DEFUNCIONES_FUENTE_DEIS_1990_2023_CIFRAS_OFICIALES.zip")
  if (!file.exists(DEIS_CSV)) {
    fetch(url, zip)
    if (file.exists(zip)) {
      message("  unzipping into data/raw/ ...")
      utils::unzip(zip, exdir = DIR_RAW)
    }
  }
  message(if (have_raw_deis())
            sprintf("  OK: %s (%.0f MB)", basename(DEIS_CSV), file.size(DEIS_CSV) / 1e6)
          else "  NOT AVAILABLE — the raw-gated sections will be skipped downstream.")
  ## Format note: semicolon-separated, Latin-1 encoded, first column AÑO.
  ## Columns used: ANIO(1), SEXO_NOMBRE(3), EDAD_TIPO(4), EDAD_CANT(5),
  ## COD_COMUNA(6), NOMBRE_REGION(8), DIAG1(9), DIAG2(18), FECHA_DEF(2).
}

## ===========================================================================
## 2. MDS / Observatorio Social comuna poverty SAE waves 2011-2022
## ===========================================================================
if ("sae" %in% what) {
  message("[2/3] MDS Observatorio Social comuna income-poverty SAE waves")
  sae_dir <- path_raw("mds_sae")
  dir.create(sae_dir, showWarnings = FALSE, recursive = TRUE)
  B <- "https://observatorio.ministeriodesarrollosocial.gob.cl/storage/docs/pobreza-comunal"
  waves <- c(
    "sae2011.xlsx.zip" = paste0(B, "/2011/Estimacion_tasa_de_pobreza_comunal_2011_(nueva_metodologia).xlsx.zip"),
    "sae2013.xlsx"     = paste0(B, "/2013/PLANILLA_Estimaciones_comunales_tasa_pobreza_por_ingresos_2013.xlsx"),
    "sae2015.xlsx"     = paste0(B, "/2015/PLANILLA_Estimaciones_comunales_tasa_pobreza_por_ingresos_multidimensional_2015.xlsx"),
    "sae2017.xlsx"     = paste0(B, "/2017/PLANILLA_Estimaciones_comunales_tasa_pobreza_por_ingresos_multidimensional_2017.xlsx"),
    "sae2020.xlsx"     = paste0(B, "/2020/Estimaciones_de_Tasa_de_Pobreza_por_Ingresos_por_Comunas_2020_revisada2022_09.xlsx"),
    "sae2022.xlsx"     = paste0(B, "/2022/Estimaciones_Tasa_Pobreza_Ingresos_Comunas_2022.xlsx")
  )
  for (nm in names(waves)) fetch(waves[[nm]], file.path(sae_dir, nm), timeout = 300)
  z <- file.path(sae_dir, "sae2011.xlsx.zip")
  if (file.exists(z)) {
    ## The 2011 wave is distributed as a ZIP; R/03 reads it from sae2011_unzip/.
    utils::unzip(z, exdir = file.path(sae_dir, "sae2011_unzip"))
  }
  message("  files in data/raw/mds_sae: ",
          paste(list.files(sae_dir), collapse = ", "))
}

## ===========================================================================
## 3. Comuna-centroid elevation (SRTM 90 m via the OpenTopoData API)
## ===========================================================================
## Rebuilds data/derived/comuna_elevation.csv, which R/32 uses for the
## measured-mechanism sensitivity analysis (Table S10). The shipped file was
## produced by exactly this call; the API is rate-limited to 1 request/second
## and 100 locations per request, so the pull takes about a minute.
if ("elevation" %in% what) {
  message("[3/3] comuna-centroid elevation, SRTM 90 m (OpenTopoData)")
  cen_file <- path_derived("comuna_centroids.csv")
  if (!file.exists(cen_file)) {
    message("  data/derived/comuna_centroids.csv missing — skipping.")
  } else {
    cen <- utils::read.csv(cen_file)
    stopifnot(all(c("com", "lat", "lon") %in% names(cen)) ||
              ncol(cen) >= 3)
    if (!all(c("lat", "lon") %in% names(cen))) names(cen)[1:3] <- c("com", "lat", "lon")
    out <- vector("list", 0L)
    idx <- split(seq_len(nrow(cen)), ceiling(seq_len(nrow(cen)) / 100))
    for (k in seq_along(idx)) {
      ii <- idx[[k]]
      locs <- paste(sprintf("%.6f,%.6f", cen$lat[ii], cen$lon[ii]), collapse = "|")
      url <- paste0("https://api.opentopodata.org/v1/srtm90m?locations=", locs)
      txt <- tryCatch(paste(readLines(url, warn = FALSE), collapse = ""),
                      error = function(e) NA_character_)
      if (is.na(txt)) { message("  batch ", k, " failed"); next }
      ## minimal JSON scrape: the "elevation" fields come back in request order
      el <- as.numeric(regmatches(txt, gregexpr('(?<="elevation":)[-0-9.]+', txt, perl = TRUE))[[1]])
      if (length(el) == length(ii)) out[[length(out) + 1L]] <-
        data.frame(com = cen$com[ii], elev_m = el)
      Sys.sleep(1.2)
    }
    if (length(out)) {
      E <- do.call(rbind, out)
      utils::write.csv(E, path_derived("comuna_elevation.csv"), row.names = FALSE)
      message("  wrote data/derived/comuna_elevation.csv (", nrow(E), " comunas)")
    }
  }
}

message("[01_download_raw] done.")
