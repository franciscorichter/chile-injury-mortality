# `data/derived/` — the tables the analysis actually runs on

These are aggregate statistics computed from the public sources listed in
`../raw/README.md`. They are small, they are tracked in git, and **they are all
you need**: every model, table and figure in the paper reproduces from this
directory without downloading the 829 MB death microdata.

Files marked **input** are treated as given by the pipeline. Files marked
**regenerated** are rewritten by a script in `R/` during a normal run; they are
committed so the repository is usable before anything is executed.

| File | Rows | Kind | Contents | Built by |
|---|---|---|---|---|
| `deaths_long.csv` | 124,237 | input | `year, com, female, g, cause, deaths` — the comuna × year × 5-year age group × sex × cause death panel, 1997–2023 (the analysis uses 2002–2023). `g = pmin(age %/% 5, 16)`, 17 groups, 80+ top. | `R/02_build_panel.R` (raw-gated; validates against this file) |
| `pop_long.csv` | 258,202 | input | `com, female, g, year, pop` — INE base-2017 mid-year population projections as person-years. 388,700,395 person-years over the 345 analysed comunas, 2002–2023. | not scripted (see `../raw/README.md` §2) |
| `comuna_suicide.csv` | 345 | input | The **analysis spine**: `com, name, lat, lon, pop`. Only these five columns are used. ⚠ The trailing `deaths` and `rate` columns are a legacy 2018–2021 artefact and enter no model; `pop` (2018–2021 person-years) is used only as the population weight when aggregating covariates in the MAUP analysis, exactly as in the published run. | — |
| `comuna_covariates.csv` | 346 | input | `poverty_rate` (MDS/CASEN SAE 2022, %), `pct_rural` and `pct_indigenous` (Census 2017, %), plus `poverty_rate_2020` and `census_pop_2017` for robustness. | `R/03_covariates.R` documents the provenance; the Census aggregation is gated behind `build_census <- TRUE` |
| `comuna_centroids.csv` | 345 | input | `com, lat, lon` interior (point-on-surface) centroids; used only by the elevation pull. | `chilemapas` geometry |
| `chile_lat.csv` | 16 | input | Region key, latitude and display label. ⚠ its `asr` column is a stale 2018–2021 value and is never read. | — |
| `comuna_stab_rate.csv` | 345 | regenerated, **SUPERSEDED** | Thin-plate `s(lon,lat,k=40)` stabilized comuna rate. This was the Figure 1 surface in an earlier version; it compresses variation in well-measured comunas (calibration slope 0.44 against 0.96) and is retained only as the comparator `R/16` needs to make that argument. | `R/41_descriptives_and_rates.R` |
| `comuna_stab_rate_bym.csv` | 345 | regenerated | **The Figure 1 surface of the final paper**: Besag–York–Mollié (ICAR on the comuna contiguity graph + unstructured comuna effect), rate range 5.1–29.0, median 12.4. Also the input to the local-Moran analysis. | `R/16_figure1_surface.R` §5 |
| `poverty_waves.csv` | 346 | regenerated | The six MDS SAE comuna poverty waves 2011–2022, harmonized to the current comuna spine. | `R/03_covariates.R` |
| `comuna_elevation.csv` | 345 | regenerated | SRTM 90 m elevation at the comuna centroid. | `R/01_download_raw.R elevation` |
| `comuna_altitude_facilities.csv` | 345 | regenerated | `elev_m`, establishment counts, mean 2002–2023 population, facility density per 10,000. | `R/32_measured_mechanisms.R` |
| `deis_establecimientos_20260811.csv` | 5,093 operational | input | Frozen snapshot of the DEIS national health-facility registry, 2026-08-11 (the registry is a moving daily export, so it cannot be re-fetched identically). | — |
| `region_month_raw.csv` | 192 | regenerated | Region × calendar-month suicide counts, `;`-separated, no header (`region;month;n`). Input to the harmonic seasonal model. | `R/02_build_panel.R` (raw-gated) |
| `undetermined_comuna_age.csv` | 113 | regenerated | The 115 undetermined-intent deaths (Y10–Y34, Y87.2) by comuna and age group. | `R/02_build_panel.R` (raw-gated) |
| `undetermined_by_year.csv` | 22 | input | Per-year counts of external-cause, suicide, undetermined-intent and ill-defined deaths, plus coding completeness. | `R/02_build_panel.R` would rebuild the counts; shipped as extracted |
| `undetermined_by_region.csv` | 16 | input | The same by region, with person-years and latitude. | as above |
| `undetermined_year_region.csv` | 12 | input | Year × region detail for the 115 undetermined deaths. | as above |
| `trend_national.csv` | 66 | regenerated | National WHO-age-standardized suicide rate by year and sex (Figure S8). | `R/41` |
| `age_profile.csv` | 34 | regenerated | Age-specific national suicide rates by sex (Figure S5). | `R/41` |
| `age_region_rates.csv` | 64 | regenerated | Region × age-band suicide rates (Figures S6, S7). | `R/41` |
| `gradient_by_age.csv` | 4 | regenerated | Per-age-band latitude slopes (Figure S6). | `R/41` |
| `sex_region_asr.csv` | 32 | regenerated | Regional age-standardized rates by sex (Figure S4). | `R/41` |

## Conventions used throughout

* **Comuna code** `com`: the 5-digit SUBDERE/INE code as an integer. The DEIS
  series is retrospectively harmonized to the current codification, so the 2007
  (Los Ríos, Arica y Parinacota) and 2018 (Ñuble) region recodes do not
  fragment the panel.
* **Age group** `g`: `pmin(age %/% 5, 16)` → 0–4, 5–9, …, 75–79, 80+.
* **Sex** `female`: 1 = female, 0 = male.
* **Cause** labels: `Suicide, Transport, Falls, Drowning, Poisoning, Fire,
  Homicide`. ICD-10 ranges are in `R/00_setup.R` (`ICD10_RANGES`) and in
  Table 3 of the manuscript.
* **Expected counts** (the model offset) are built on the fly by each analysis
  script from `deaths_long.csv` + `pop_long.csv` by indirect standardization
  against the national age-specific rate of that cause; they are not stored.
