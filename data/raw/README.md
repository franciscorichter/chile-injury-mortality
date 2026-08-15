# `data/raw/` — public raw inputs (not redistributed)

This directory is **empty in the repository by design**. Every file below is
publicly available from its issuing agency, but none is redistributed here.
`R/01_download_raw.R` fetches what can be fetched automatically.

**You do not need any of it to reproduce the paper.** All models, tables and
figures run from the derived tables in `../derived/`. The raw inputs are needed
only if you want to verify that those derived tables really are what the raw
data yield (`R/02_build_panel.R` does exactly that check) or to regenerate the
three raw-only supplementary figures.

---

## 1. DEIS death microdata (the outcome)

| | |
|---|---|
| Agency | Departamento de Estadísticas e Información de Salud (DEIS), Ministerio de Salud de Chile |
| Series | *Defunciones por causa*, 1990–2023, "cifras oficiales" |
| URL | <https://repositoriodeis.minsal.cl/DatosAbiertos/VITALES/DEFUNCIONES_FUENTE_DEIS_1990_2023_CIFRAS_OFICIALES.zip> |
| Landing page | <https://deis.minsal.cl/> |
| Size | ≈93 MB zipped, ≈830 MB as CSV |
| Format | semicolon-separated, Latin-1, first column `AÑO` |
| Fetch | `Rscript R/01_download_raw.R deis` |
| Expected path | `data/raw/DEFUNCIONES_FUENTE_DEIS_1990_2023_CIFRAS_OFICIALES.csv` |

Columns used: `ANIO` (1), `FECHA_DEF` (2), `SEXO_NOMBRE` (3), `EDAD_TIPO` (4),
`EDAD_CANT` (5), `COD_COMUNA` (6), `NOMBRE_REGION` (8), `DIAG1` (9),
`DIAG2` (18). The underlying external cause is `DIAG2`; `DIAG1` is used only to
count ill-defined causes (R95–R99).

Used by: `R/02_build_panel.R`, `R/04_documentation_audit.R` part (3),
`R/50_figures.R` last section (Figures S1–S3).

## 2. INE population projections (the denominator)

| | |
|---|---|
| Agency | Instituto Nacional de Estadísticas (INE), Chile |
| Series | *Estimaciones y proyecciones de la población 2002–2035*, base 2017 |
| Landing page | <https://www.ine.gob.cl/estadisticas/sociales/demografia-y-vitales/proyecciones-de-poblacion> |
| Fetch | **not scripted** — the workbook file name changes between releases |

The comuna × year × age-group × sex person-years derived from this workbook
ship as `data/derived/pop_long.csv` (388,700,395 person-years over the 345
analysed comunas, 2002–2023) and are treated as an input by every script.

## 3. MDS / Observatorio Social comuna poverty (SAE waves)

| | |
|---|---|
| Agency | Ministerio de Desarrollo Social y Familia, Observatorio Social |
| Series | Comuna income-poverty small-area estimates, CASEN-based: 2011, 2013, 2015, 2017, 2020 (revised 2022), 2022 |
| Base URL | `https://observatorio.ministeriodesarrollosocial.gob.cl/storage/docs/pobreza-comunal/<year>/` |
| Size | ≈350 KB total |
| Fetch | `Rscript R/01_download_raw.R sae` |
| Expected path | `data/raw/mds_sae/sae{2011.xlsx.zip,2013,2015,2017,2020,2022}.xlsx` (+ `sae2011_unzip/`) |

The 2022 wave is the model covariate `poverty_rate`; all six are used for the
covariate-timing analysis. Used by `R/03_covariates.R`, whose output
`data/derived/poverty_waves.csv` also ships pre-built.

## 4. Census 2017 (rurality and Indigenous population share)

| | |
|---|---|
| Agency | Instituto Nacional de Estadísticas (INE), Chile — *Censo de Población y Vivienda 2017*, person-level microdata |
| Convenience mirror | <https://github.com/ropensci/censo2017/releases/download/v0.4/files-for-user-db.zip> |
| Size | ≈600 MB |
| Fetch | **not scripted** (gated behind `build_census <- TRUE` in `R/03_covariates.R`) |

Variable `P16` (belonging to an Indigenous people) → `pct_indigenous`; the
urban/rural zone classification → `pct_rural`; aggregated to comuna of
residence. Ñuble (region 16, created 2018) appears under old Biobío codes
08401–08421 in the 2017 microdata and is remapped to the current 16xxx codes
via the name crosswalk. National validation at build time: 17,574,003 persons,
87.8 % urban, 12.4 % Indigenous. The result ships as the `pct_rural` and
`pct_indigenous` columns of `data/derived/comuna_covariates.csv`.

## 5. Comuna geometries

Not a download: the comuna polygons and the official comuna/province/region
code table come from the **`chilemapas`** R package (`mapa_comunas`,
`codigos_territoriales`), EPSG:4674 (SIRGAS 2000). Install it with
`install.packages("chilemapas")`.

## 6. SRTM 90 m elevation

Retrieved point-by-point at the comuna centroids from the OpenTopoData API
(<https://api.opentopodata.org/v1/srtm90m>), 100 locations per request,
throttled. `Rscript R/01_download_raw.R elevation` reproduces
`data/derived/comuna_elevation.csv`.

## 7. DEIS health-facility registry

A **moving daily export**, so it cannot be re-fetched identically. The exact
snapshot used by the paper (2026-08-11; 5,093 operational establishments) is
frozen as `data/derived/deis_establecimientos_20260811.csv` so that
`R/32_measured_mechanisms.R` stays reproducible.
