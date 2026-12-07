# Injury-cause mortality across Chile's comunas, 2002–2023

Replication code and derived data for

> **The Latitude Gradient of Injury-Cause Mortality across Chile's Comunas,
> 2002–2023: an ecological study**
> Francisco Richter (Università della Svizzera italiana, Lugano)
> *International Journal of Health Geographics* (2026).
> <https://doi.org/10.1186/s12942-026-00517-y>

The code and derived tables are archived on Zenodo:
<https://doi.org/10.5281/zenodo.24930030> (all versions; v1.0.0 is
<https://doi.org/10.5281/zenodo.24930031>).

## What the paper does

Chile is 4,300 km long but rarely 200 km wide, so latitude is its dominant
spatial axis. Using the national death register (DEIS/MINSAL) and official
population projections (INE), the study maps suicide and six other external
(injury) causes of death — transport, falls, drowning, accidental poisoning,
fire/smoke and homicide — across 345 of Chile's 346 comunas over 2002–2023
(40,725 suicides; 388.7 million person-years). Each cause is fitted with the
same age-adjusted comuna-level negative-binomial model: three standardized
social covariates (income poverty, rurality, Indigenous population share), a
thin-plate spatial smooth `s(lon, lat)` of the comuna centroids, and an offset
equal to the log expected count from indirect age standardization, under
Benjamini–Hochberg control. The question is which covariate associations
survive an explicit spatial surface. Poverty does, for six of the seven causes
(suicide: rate ratio 1.24 per SD, 95 % CI 1.18–1.30), and also under a Dupont
et al. *Spatial+* re-estimate and across every temporally matched poverty wave
2011–2022. Latitude does not survive — and cannot, because it is a coordinate
of the surface that absorbs it by construction — so the southward gradient is
reported descriptively as a robust but mechanistically unidentified signal.

## Reproduce everything

```bash
git clone <this-repo> chile-injury-mortality
cd chile-injury-mortality
Rscript run_all.R
```

That is the whole quickstart. **No download is required**: the derived tables
in `data/derived/` are committed, and every number, table and figure in the
paper is computed from them. Expect roughly 1–2 hours end to end on a laptop;
`Rscript run_all.R fast` finishes the cheap steps in about a minute.

```bash
Rscript run_all.R list          # the step table
Rscript run_all.R fast          # seconds-scale steps only
Rscript run_all.R all           # every step, including the two slowest
Rscript run_all.R 10 30 31      # a chosen subset, by step number
Rscript R/30_maup_scale.R       # any single script, standalone
```

Each step logs to `outputs/logs/<step>.log`; figures land in
`outputs/figures/`, tables and LaTeX fragments in `outputs/tables/`. A failing
step does not abort the run — the summary at the end reports status and wall
time for each.

**Which steps need the raw download.** Steps `01` and `02`, plus one section of
`04` and the last section of `50` (supplementary Figures S1–S3), read the
829 MB DEIS microdata. They are *not* in the default set and they announce
themselves and skip cleanly when the file is absent. Step `02` exists so a
reviewer can check that the shipped panel really is what the raw microdata
yield: it rebuilds `deaths_long.csv` and reports, cell by cell, whether it
matches.

## Raw-data policy

All raw inputs are **public**, obtained from their issuing agencies, and **not
redistributed here**. `data/raw/` ships empty apart from a README documenting
each source, its URL, its size, and which script consumes it.
`Rscript R/01_download_raw.R` fetches what can be fetched automatically:

| Input | Agency | Automated? |
|---|---|---|
| Death microdata 1990–2023 (≈830 MB CSV) | DEIS / MINSAL | yes (`R/01_download_raw.R deis`) |
| Comuna income-poverty SAE waves 2011–2022 | Ministerio de Desarrollo Social | yes (`R/01_download_raw.R sae`) |
| Comuna-centroid elevation (SRTM 90 m) | OpenTopoData API | yes (`R/01_download_raw.R elevation`) |
| Population projections, base 2017 | INE | no — file name changes per release; the derived person-years ship in `data/derived/pop_long.csv` |
| Census 2017 microdata (≈600 MB) | INE | no — gated behind `build_census <- TRUE` in `R/03_covariates.R` |
| Comuna geometries | `chilemapas` R package | `install.packages("chilemapas")` |
| DEIS health-facility registry | DEIS / MINSAL | no — a moving daily export; the exact 2026-08-11 snapshot is frozen in `data/derived/` |

See `data/raw/README.md` for the full detail and
`data/derived/README.md` for a per-file description of everything that ships.

## Software environment

The published run used **R 4.4.0** on macOS (aarch64-apple-darwin20), recorded
in `docs/sessionInfo.txt`. Packages used across the pipeline:

| Package | Version in the published run | Used for |
|---|---|---|
| `mgcv` | 1.9-4 | every model: NB GAM/GAMM, thin-plate and MRF smooths, concurvity, `gam.vcomp` |
| `dplyr` | 1.1.4 | data assembly |
| `tidyr` | 1.3.1 | reshaping |
| `ggplot2` | 4.0.0 | all figures |
| `sf` | 1.0-16 | centroids, projections (EPSG:4674 → 32719) |
| `chilemapas` | 0.3.0 | comuna/region geometries and the official code table |
| `readxl` | 1.4.3 | the MDS poverty workbooks |
| `data.table` | 1.18.2.1 | the raw-microdata steps (`R/02`, `R/04` part 3) |
| `patchwork` | 1.2.0 | multi-panel figures |
| `ggrepel` | 0.9.5 | figure labels |
| `MASS` | base recommended | `mvrnorm` bootstrap in the seasonal model |
| `spdep` | optional | only `R/15`'s neighbour helpers; the paper's Moran's I is hand-rolled in `R/00_setup.R` and needs no package |

Install what you are missing:

```r
install.packages(c("mgcv","dplyr","tidyr","ggplot2","sf","chilemapas",
                   "readxl","data.table","patchwork","ggrepel"))
```

`R/00_setup.R` resolves the repository root by walking up to `run_all.R`; there
are no absolute paths and no `here` dependency, so the repo works wherever it
is cloned.

## Repository layout

```
run_all.R                 master runner (see the step table above)
R/00_setup.R              paths, constants, shared ggplot theme, Moran helpers
R/01_download_raw.R       fetch the public raw inputs into data/raw/
R/02_build_panel.R        rebuild + validate the death panel from raw  [raw]
R/03_covariates.R         covariate provenance; MDS SAE poverty waves (Table S8)
R/04_documentation_audit.R person-years, exclusions, Moran spec, influence
R/09_descriptive_screen.R  non-spatial 28-cell screen, VIFs (Table S3, Fig S11)
R/10_primary_spatial_models.R  PRIMARY models (Table 1, Fig 4, Tables S5, S6)
R/11_spatialplus.R        Spatial+ re-estimate (Table 2 block)
R/12_car_bym_models.R     adjacency graph + ICAR/BYM areal models (S15–S18, Fig S13)
R/16_figure1_surface.R    small-area surface selection + FIGURE 1 (BYM surface)
R/13_moran_global_local.R global Moran + LISA v3 (Figure 5, Tables S23–S24)
R/14_focal_suicide_model.R focal mixed model (Figure 6, Figure S10)
R/15_diagnostics_concurvity_dispersion.R  concurvity, dispersion (Table 2)
R/17_focal_coefficients.R focal-model coefficient table (Table S2)
R/20_panel_spatiotemporal.R  panel GAMMs + sparsity (Table S12)
R/21_poverty_waves.R      wave-matched poverty refits (Table S9)
R/22_seasonality_harmonic.R  harmonic model + profile-likelihood CIs (Fig 7, S4, S22)
R/23_temporal_windows.R   six-period replication + robustness master
R/24_period_interaction_and_trends.R  period LRTs, COVID, yearly gradient (S7)
R/25_temporal_dependence.R  residual temporal dependence, AR(1), block bootstrap
                            (Tables S19–S21, Figure S14)
R/30_maup_scale.R         MAUP three-scale + fixed-metric columns (Table S14)
R/31_specification_sensitivity_evalues.R  all-subsets + E-values (Table S13)
R/32_measured_mechanisms.R  altitude + facility density (Table S10)
R/40_undetermined_intent.R  misclassification sensitivity (Table S11)
R/41_descriptives_and_rates.R  regional ASR, superseded surface (Table S1, S4–S8 figs)
R/50_figures.R            Figures 2, 4, 5, S9, S11, S12 (S1–S3 need raw)
R/51_tables.R             LaTeX fragments for Tables 1, 2, S6, S7
data/raw/                 empty by design; README documents every source
data/derived/             the tables the analysis runs on; README describes each
outputs/{figures,tables,logs}/   products of run_all.R
docs/RESULTS_MAP.md       ← every result in the paper → script → output file
docs/sessionInfo.txt      the recorded computational environment
```

Every script carries a header stating which paper results it produces, its
inputs and its outputs, and runs standalone given the derived data — with one
hard chain that `run_all.R` respects: **R/12 → R/16 → R/13 → R/50**. `R/12`
builds the comuna adjacency graph; `R/16` fits the Besag–York–Mollié surface of
Figure 1 on that graph and writes `data/derived/comuna_stab_rate_bym.csv`;
`R/13` runs the local Moran analysis on that surface; `R/50` maps it. `R/25`
likewise needs the fitted panel models from `R/20`.

## Where does each number come from?

**[`docs/RESULTS_MAP.md`](docs/RESULTS_MAP.md)** is the map: one row per result
in the manuscript and in Additional file 1 — all seven main-text figures, the
three main tables, the supplement's Tables S1–S24 and Figures S1–S14, and the
load-bearing in-text numbers — against the script and output file that produce
it. It records which values
were re-executed and verified when this repository was assembled, and it ends
with an explicit **UNTRACED** section listing what could *not* be tied to a
script. Read that section: it is the honest boundary of this replication.

The map is written against the **final** manuscript. Note two consequences of
the last revision round: the map layer of Figure 1 is now a Besag–York–Mollié
surface rather than a thin-plate one (the thin-plate surface compressed
variation in well-measured comunas — calibration slope 0.44 against 0.96), and
the local-Moran analysis was recomputed against it, which changed the cluster
counts materially (global *I* 0.93 → 0.57; 92/82 High-High/Low-Low → 22/61).
The superseded figures have been deleted from `outputs/figures/`;
`data/derived/comuna_stab_rate.csv` is kept only as the comparator that
`R/16` needs to make the calibration argument.

## Data provenance and licensing

* **Code** (`R/`, `run_all.R`) — MIT, see `LICENSE`.
* **Derived tables** (`data/derived/`) — aggregate statistics computed from the
  public sources below, released here for reproducibility.
* **Raw data** — remain under the terms of their issuing agencies and are not
  redistributed: DEIS/MINSAL (death microdata), INE (population projections,
  Census 2017), Ministerio de Desarrollo Social y Familia (comuna poverty SAE
  waves). Anyone reusing the derived tables should cite both this repository
  and the issuing agencies.

The study uses only de-identified, publicly released aggregate vital-statistics
and census data and required no ethical approval.

## Citation

Machine-readable metadata is in `CITATION.cff`.

```bibtex
@article{richter2026chile,
  author  = {Richter, Francisco},
  title   = {The Latitude Gradient of Injury-Cause Mortality across Chile's
             Comunas, 2002--2023: an ecological study},
  journal = {International Journal of Health Geographics},
  year    = {2026},
  doi     = {10.1186/s12942-026-00517-y}
}

@software{richter2026chilecode,
  author = {Richter, Francisco},
  title  = {Replication code and derived data for "The Latitude Gradient of
            Injury-Cause Mortality across Chile's Comunas, 2002--2023"},
  year   = {2026},
  url    = {https://github.com/franciscorichter/chile-injury-mortality}
}
```

Contact: Francisco Richter, `richtf@usi.ch`.
