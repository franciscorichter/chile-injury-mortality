# RESULTS MAP

Every result in the manuscript and in Additional file 1, mapped to the script
that produces it and the file it lands in.

**Paper:** "Decomposing the Latitude Gradient of Injury-Cause Mortality across
Chile's Comunas, 2002–2023: an ecological study" (Francisco Richter,
Università della Svizzera italiana), under revision at the *International
Journal of Health Geographics*.

Paths are relative to the repository root. `R/NN` means `R/NN_*.R`. Values are
quoted as they appear in the manuscript (rounded); the scripts print more
digits.

**Verification status.** All values in the tables below marked ✅ were
reproduced by executing the named script in this repository on 2026-08-15 and
comparing the output with the manuscript. Values marked ⏳ come from scripts
that were not executed during assembly (they are long-running or need the raw
microdata); the code is the same code that produced the published numbers, but
the agreement was not re-checked here. The **UNTRACED** section at the bottom
lists what could not be tied to a script at all — read it.

---

## 1. Main-text figures

| Result | What it shows | Script | Output file | ✔ |
|---|---|---|---|---|
| **Figure 1** (`fig:horiz`) | Chile rotated along latitude, shaded by the stabilized comuna suicide rate, with per-cause smooths beneath | `R/50_figures.R` §Figure 1 (map layer built by `R/41`) | `outputs/figures/fig_horizontal_chile_v2.png` | ✅ byte-identical to the published PNG |
| **Figure 2** (`fig:covars`) | The three social covariates against latitude | `R/50_figures.R` §Figure 2 | `outputs/figures/fig_covariates.png` | ✅ (block lifted verbatim from the legacy `relatitude.R`; window-independent — see note ①) |
| **Figure 3** (`fig:concept`) | Conceptual diagram of what `beta_lat` estimates | **not R** — TikZ drawn inline in `paper_bmc.tex` | — | n/a |
| **Figure 4** (`fig:matrix`) | Spatially adjusted covariate × cause matrix | `R/50_figures.R` §Figure 4, from `R/10` | `outputs/figures/fig_matrix_spatial.png` | ✅ byte-identical |
| **Figure 5** (`fig:partial`) | Partial effect of every covariate on suicide | `R/14_focal_suicide_model.R` | `outputs/figures/fig_glmm_effects.png` | ✅ byte-identical |
| **Figure 6** (`fig:season`) | Harmonic seasonal model | `R/22_seasonality_harmonic.R` | `outputs/figures/fig_seasonality_model.png` | ✅ byte-identical |

① Figure 2 plots comuna covariates against latitude and does not involve the
mortality series, so the block is unchanged by the move from the 2018–2021 to
the 2002–2023 window. It is the one manuscript figure whose published PNG was
rendered by a legacy script rather than by a revision-round script.

## 2. Main-text tables

| Result | Script | Output file | ✔ |
|---|---|---|---|
| **Table 1** (`tab:spatmatrix`) — 21 spatially adjusted cells, RR, 95 % CI, p, BH q | `R/10_primary_spatial_models.R`; LaTeX by `R/51_tables.R` | `outputs/tables/spatial_matrix_primary.csv`, `outputs/tables/table_spatial_matrix.tex` | ✅ all 21 cells |
| **Table 2** (`tab:diag`) — identification diagnostics | see the per-row breakdown below; LaTeX by `R/51_tables.R` | `outputs/tables/table_spatial_diagnostics.tex` | ✅ / ⏳ per row |
| **Table 3** (`tab:icd`) — ICD-10 ranges | static; encoded as `ICD10_RANGES` in `R/00_setup.R` | — | ✅ |

### Table 2, row by row

| Row | Value in paper | Script | Output file | ✔ |
|---|---|---|---|---|
| Concurvity, poverty smooth (observed) | 0.03 | `R/15_diagnostics_concurvity_dispersion.R` §1 | `outputs/logs/15_deep_diagnostics.txt` | ✅ 0.03 |
| Concurvity, latitude smooth (observed) | 0.98 | `R/15` §1 | same | ✅ 0.98 |
| Spatial+, unadjusted RR per SD of poverty | 1.22 [1.17, 1.27] | `R/11_spatialplus.R` | `outputs/logs/11_spatialplus_results.txt` | ✅ 1.220 [1.172, 1.269] |
| Spatial+, RR per SD of residualized poverty | 1.15 [1.11, 1.19] | `R/11` | same | ✅ 1.148 [1.106, 1.192] |
| Spatial+, per SD of **original** poverty | 1.23 [1.16, 1.30] | `R/11` | same | ✅ 1.228 [1.162, 1.298] |
| Spatial+ basis sensitivity k = 15–100 | 1.18–1.23, p < 1e-7 | `R/11` | `outputs/tables/spatialplus_k_sensitivity.csv` | ✅ 1.183–1.231 |
| Spatial+ with region RE (original SD) | 1.22 | `R/11` §extra | `outputs/logs/11_spatialplus_extra_sensitivity.txt` | ✅ 1.215 |
| Spatial+ variant without the outcome surface | 1.08 [1.04, 1.12] | `R/11` | `outputs/logs/11_spatialplus_results.txt` | ✅ 1.079 [1.041, 1.119] |
| Exposure smooth k = 30, edf 24.9, 54.7 % of poverty variance | — | `R/11` | same | ✅ edf 24.90, 54.7 % |
| Residual SD 2.93 pp = 67 % of poverty SD 4.35 pp | — | `R/11` | same | ✅ 2.9320 / 4.3544 = 67.3 % |
| Dispersion, ΔAIC (Poisson − NB) | 825 | `R/15` §3 | `outputs/logs/15_deep_diagnostics.txt` | ✅ 825.0 |
| Poisson Pearson dispersion | 5.15 | `R/15` §3 | same | ✅ 5.15 |
| Moran's I, baseline (no covariates) | 0.45 | `R/04_documentation_audit.R` §f | `outputs/logs/04_panel_audit.txt` | ✅ 0.446 |
| Moran's I, non-spatial screen, k = 8 NN | 0.17 (p = .001) | `R/04` §f; also `R/10`, `R/13` | `outputs/logs/04_panel_audit.txt`, `outputs/tables/spatial_diagnostics.csv` | ✅ 0.172 (p = .001) |
| Moran's I, non-spatial screen, k = 4 / distance band | 0.21 / 0.12 | `R/04` §f | `outputs/logs/04_panel_audit.txt` | ✅ 0.211 / 0.122 |
| Moran's I, primary spatial models, per cause | ≤ 0.11 | `R/10` | `outputs/tables/spatial_diagnostics.csv` | ✅ max 0.109 (homicide) |
| Moran's I, focal model (+ region + smooth) | ≈ 0.01 | not printed by any script in this repository | — | ⚠ see UNTRACED §9 |
| MAUP, poverty / latitude RR per SD, comuna | 1.22 / 1.15 | `R/30_maup_scale.R` | `outputs/tables/maup_scales.csv` | ✅ 1.2195 / 1.1509 |
| MAUP, province (n = 56) | 1.08 / 1.15 | `R/30` | same | ✅ 1.0819 / 1.1524 |
| MAUP, region (n = 16) | 1.00 / 1.10 | `R/30` | same | ✅ 0.9978 / 1.1015 |

## 3. Supplement (Additional file 1)

| Result | Script | Output file | ✔ |
|---|---|---|---|
| **Table S1** — regional age-standardized and crude suicide rates | `R/41_descriptives_and_rates.R` §1 | `outputs/tables/regional_asr_2002_2023.csv` | ✅ Aysén 15.1 … Metropolitana 8.1 |
| **Figure S1** — age-at-death histogram by sex | `R/50_figures.R` §S1-S3 (**needs raw DEIS**) | `outputs/figures/fig_eda_agehist_sex.png` | ⏳ not run (raw-gated) |
| **Figure S2** — age at death by sex across causes | `R/50` §S1-S3 (**raw**) | `outputs/figures/fig_eda_age_by_cause.png` | ⏳ |
| **Figure S3** — cause composition by sex | `R/50` §S1-S3 (**raw**) | `outputs/figures/fig_eda_cause_by_sex.png` | ⏳ |
| **Figure S4** — latitude gradient within each sex | `R/41` §3 | `outputs/figures/fig_sex_gradient.png` | ✅ male slope 0.35 r = 0.77, female 0.03 r = 0.53 |
| **Figure S5** — age-specific rates by sex | `R/41` §3 | `outputs/figures/fig_age_profile.png` | ✅ male peak 33.4 at 80+, female 5.4 |
| **Figure S6** — gradient within age bands | `R/41` §3 | `outputs/figures/fig_gradient_by_age.png` | ✅ slopes 0.18–0.40, interaction p = 0.156 |
| **Figure S7** — age × region heatmap | `R/41` §3 | `outputs/figures/fig_age_heatmap.png` | ✅ byte-identical |
| **Figure S8** — national trend by sex | `R/41` §3 | `outputs/figures/fig_trend.png` | ✅ peak 12.47 in 2008, 9.36 in 2023 |
| **Figure S9** — exploratory sex-stratified model | `R/50_figures.R` §S9 | `outputs/figures/fig_sex_effects.png` | ✅ see the S9 text row below |
| **Table S2** — focal NB mixed model | `R/09_descriptive_screen.R` + `R/14_focal_suicide_model.R` | `outputs/logs/09.log`, `outputs/logs/14.log` | ✅ edf 3.2 / 2.4, p 0.65 / 0.055, RE SD 0.059, dev 50.7 %, θ 24.3 |
| **Table S3** — 28-cell non-spatial descriptive screen | `R/09` (canonical) and `R/10` (reproduction with BH q) | `outputs/tables/matrix_full_2002_2023.csv`, `outputs/tables/nonspatial_matrix_reproduction.csv` | ✅ all 28 cells |
| **Table S4** — harmonic seasonal model comparison + coefficients | `R/22_seasonality_harmonic.R` | `outputs/tables/seasonality_model_comparison.csv`, `seasonality_model_table.csv`, `.tex` | ✅ AIC 1659.0 / 1520.8 / 1524.0 / 1523.9 / 1539.0 |
| **Table S5** — per-cause diagnostics of the primary models | `R/10` | `outputs/tables/spatial_diagnostics.csv` | ✅ all θ, dev.expl, surface edf, Moran before/after |
| **Table S6** — basis-dimension and coordinate sensitivity | `R/10`; LaTeX by `R/51` | `outputs/tables/k_sensitivity_poverty.csv`, `projection_sensitivity.csv`, `table_sensitivity.tex` | ✅ k table exact; max \|ΔRR\| projected = 0.0079 |
| **Figure S11** — non-spatial descriptive matrix | `R/50` §S11, from `R/09` | `outputs/figures/fig_covariate_matrix.png` | ✅ (rendering differs by a few KB from the published PNG; all 28 values identical) |
| **Table S7** — period-specific poverty RR | `R/24_period_interaction_and_trends.R` §1; LaTeX by `R/51` | `outputs/tables/period_implied_povRR.csv`, `table_period_povRR.tex` | ✅ 1.27 / 1.27 / 1.23 / 1.22 / 1.31 / 1.35 |
| **Table S8** — cross-wave poverty correlations | `R/03_covariates.R` §2 | `outputs/tables/crosswave_pearson.csv`, `crosswave_spearman.csv` | ✅ rebuilt from the freshly downloaded MDS .xlsx |
| **Table S9** — wave-matched poverty refits | `R/21_poverty_waves.R` | `outputs/tables/wave_matched_povRR.csv` | ✅ all 12 rows, both columns |
| **Table S10** — altitude and facility density | `R/32_measured_mechanisms.R` | `outputs/tables/measured_mechanisms_models.csv` | ✅ all RR/CI (see the AIC caveat in UNTRACED) |
| **Table S11** — undetermined intent and ill-defined causes by region | `R/40_undetermined_intent.R` (model rows) + `data/derived/undetermined_by_region.csv` (the tabulated counts) | `outputs/tables/undetermined_regional_asr_combined.csv`, `undetermined_comuna_model_combined.csv` | ✅ 115 deaths; latRR 1.1509→1.1510; povRR 1.2195→1.2196 |
| *Table S12* | **does not exist** — the number is skipped in the supplement | — | n/a |
| **Figure S12** — undetermined-intent deaths | `R/50` §S12 | `outputs/figures/fig_undetermined.png` | ✅ byte-identical |
| **Table S13** — spatio-temporal panel models | `R/20_panel_spatiotemporal.R` | `outputs/tables/panel_gamm_*.csv` | ✅ AIC 11092.6/11092.2/11066.1/11042.2; poverty 1.218/1.228/1.231; θ 79.0/79.0/90.4/109.2; period RR 1.23–1.32; RE SD 0.208 / surface 0.064 / ti 0.017 |
| **Table S14** — all-subsets specification sensitivity | `R/31_specification_sensitivity_evalues.R` | `outputs/tables/allsubsets_poverty.csv` | ✅ range 1.189–1.239 |
| **Table S15** — aggregation-scale (MAUP) sensitivity with CIs | `R/30_maup_scale.R` | `outputs/tables/maup_scales.csv` | ✅ exact |
| *Tables S16–S17* | **not yet in the manuscript**: reserved for the CAR/BYM analysis, `R/12_car_bym_models.R` | `outputs/tables/adjacency_*.csv`, `suicide_model_*.csv`, `suicide_bym_*.csv`, `allcause_*.csv` | ⏳ see §5 |
| *Tables S18–S19* | **not yet in the manuscript**: local Moran / LISA, `R/13_moran_global_local.R` | `outputs/tables/lisa_summary.csv`, `lisa_clusters_named.csv` | ✅ reproduced (16 HH / 35 LL / 4 HL / 1 LH on the crude SMR; 92 HH / 82 LL on the Figure-1 surface; 7 significant before adjustment, 0 after) |

## 4. Load-bearing in-text numbers

| Result | Value in paper | Script | Output file | ✔ |
|---|---|---|---|---|
| Suicides, 2002–2023 | 40,725 | `R/04` §b (and every model script) | `outputs/logs/04_panel_audit.txt` | ✅ 40,725 |
| Person-years of exposure, 345 comunas | 388,700,395 (388.7 million) | `R/04` §b | `outputs/logs/04_panel_audit.txt` | ✅ exact |
| Comunas analysed / omitted | 345 of 346; Antártica omitted, 2,164 person-years, 3 injury deaths, ≈98 inhabitants/yr | `R/04` §a | same | ✅ exact |
| Record-level exclusions | 143,088 in the seven groups; 323 without age in years; 29 unknown residence; 352 excluded; 142,733 analysed | `R/04` §3 (**needs raw DEIS**) | `outputs/logs/04_panel_audit.txt` | ⏳ raw-gated |
| External-cause deaths; missing comuna/age | 173,347; 38 (0.02 %); 10 (0.006 %) | `R/02_build_panel.R` (**raw**) and `data/derived/undetermined_by_year.csv` | `outputs/logs/02_build_panel.txt` | ⏳ raw-gated |
| Suicide poverty RR, spatially adjusted | **1.24 [1.18, 1.30]** | `R/10` | `outputs/tables/spatial_matrix_primary.csv` | ✅ 1.238 [1.177, 1.302], q = 1.6e-15 |
| Suicide poverty RR, non-spatial screen | 1.22 [1.17, 1.27] | `R/09`, `R/10` | `matrix_full_2002_2023.csv` | ✅ exact |
| Suicide latitude RR, descriptive screen | 1.15 [1.11, 1.19], ≈2.4 % per degree | `R/09`; per-degree re-expression in `R/10` §beta | `outputs/logs/10_beta_latitude_numbers.txt` | ✅ 1.1509; 1.0242/degree; SD of abs. latitude 5.88° |
| Latitude coefficient when forced into the spatial model | suicide RR 0.59 [0.09, 3.81] | `R/10` (4-covariate variant) | `outputs/tables/spatial_matrix_4cov_variant.csv` | ✅ 0.586 [0.090, 3.813] |
| **Spatial+ 1.23 per original SD** | 1.23 [1.16, 1.30] | `R/11` | `outputs/logs/11_spatialplus_results.txt` | ✅ 1.228 [1.162, 1.298] |
| **Wave-matched range 1.11–1.27** | 1.12 / 1.14 / 1.21 / 1.27 by aligned sub-period | `R/21` | `outputs/tables/wave_matched_povRR.csv` | ✅ 1.119 / 1.137 / 1.211 / 1.266 |
| Pooled estimate with the six-wave mean | 1.21 vs 1.22 | `R/21` | same | ✅ 1.206 vs 1.220 |
| Cross-wave poverty stability | Pearson 0.71–0.85; each wave vs 2022 0.71–0.77 | `R/03` §2 | `outputs/tables/crosswave_pearson.csv` | ✅ exact |
| **Harmonic peak-to-mean 1.13 [1.11, 1.15]** | national | `R/22` | `outputs/logs/22_seasonality_key_numbers.txt` | ✅ 1.131 [1.113, 1.150] |
| Peak month | 11.6 [11.4, 11.9] | `R/22` | same | ✅ 11.60 [11.35, 11.86] |
| Seasonality LRT | χ²₂ = 142.2, p < 1e-30 | `R/22` | same | ✅ 142.17, p = 1.3e-31 |
| Second harmonic | χ²₂ = 0.83, p = 0.66 | `R/22` | same | ✅ exact |
| **Latitude × season interaction p = 0.62** | χ²₂ = 0.95 | `R/22` | same | ✅ 0.95, p = 0.6231 |
| Region heterogeneity beyond latitude | χ²₂₈ = 40.9, p = 0.055 | `R/22` | same | ✅ 40.92, p = 0.0547 |
| Amplitude flat across latitude | 1.13 at 20 °S and at 50 °S | `R/22` | same | ✅ 1.134 / 1.133 |
| Regional amplitudes | Aysén 1.35 [1.18, 1.59]; Magallanes 1.27 [1.13, 1.46]; RM 1.14 [1.11, 1.18] | `R/22` | `outputs/tables/seasonality_region_amplitude_ci.csv` | ✅ exact |
| Suicides with valid month and region | 40,716 | `R/22` | `outputs/logs/22_seasonality_key_numbers.txt` | ✅ exact |
| **Undetermined intent: 115 vs 40,725** | 0.28 per 100 suicides; 101 in 2004 (87.8 %); none in 17 of 22 years | `R/02` (**raw**, extraction) → `data/derived/undetermined_by_year.csv`; `R/51` §2 re-prints the totals | `outputs/logs/51.log` | ✅ 115 / 40,725 / 0.28 from the shipped extraction; the raw extraction itself is ⏳ |
| Undetermined sensitivity, regional slope | 0.183 → 0.184; r 0.77 → 0.76; max regional shift +0.13 (Aysén) | `R/40` | `outputs/tables/undetermined_regional_asr_combined.csv` | ✅ exact |
| Undetermined sensitivity, comuna model | latitude 1.1509 → 1.1510; poverty 1.2195 → 1.2196 | `R/40` | `outputs/tables/undetermined_comuna_model_combined.csv` | ✅ exact |
| **MAUP 1.22 / 1.08 / 1.00** | poverty by scale | `R/30` | `outputs/tables/maup_scales.csv` | ✅ exact |
| **E-values 1.78 / 1.57** | poverty 1.78 (1.63); latitude 1.57 (1.46) | `R/31` | `outputs/tables/evalues.csv` | ✅ 1.778 (1.633) / 1.568 (1.459) |
| **All-subsets range 1.19–1.24** | across 16 specifications, all p < 1e-15 | `R/31` | `outputs/tables/allsubsets_poverty.csv` | ✅ 1.189–1.239, max p = 3.8e-16 |
| **Global Moran before / after** | 0.17 → 0.09 for suicide; ≤ 0.11 for every primary model; baseline 0.45 | `R/04` §f, `R/10`, `R/13` | `outputs/tables/spatial_diagnostics.csv`, `lisa_summary.csv` | ✅ 0.1722 → 0.0948; baseline 0.446 |
| **LISA cluster counts** | (r3 round, not yet in the manuscript) crude SMR 16 HH / 35 LL / 4 HL / 1 LH; stabilized surface 92 HH / 82 LL; residuals 7 → 0 significant | `R/13` | `outputs/tables/lisa_summary.csv` | ✅ exact |
| Regional gradient | 0.18 per 100,000 per degree south; r = 0.77, R² = 0.59, p = 5.4e-4 | `R/41` §1 | `outputs/tables/regional_asr_2002_2023.csv` | ✅ 0.183, r = 0.766, R² = 0.59, p = 5.4e-4 |
| Regional range | 8.1 (Metropolitana) to 15.1 (Aysén) | `R/41` §1 | same | ✅ exact |
| Figure-1 map layer | national rate 10.5/100k/yr; stabilized range 5.5–19.3, median 12.6; k = 40, edf 25.5 | `R/41` §2 / `R/04` §d | `data/derived/comuna_stab_rate.csv` | ✅ exact; re-derivation matches the shipped file to 0 |
| Latitude × period LRT | p = 0.58, AIC favours pooled | `R/24` §1 | `outputs/tables/period_interaction_LRT.csv` | ✅ p = 0.5774, ΔAIC −6.21 |
| Poverty × period LRT | p = 0.010, AIC favours interaction by 5.2 | `R/24` §1 | same | ✅ p = 0.0096, ΔAIC 5.18 |
| COVID sensitivity | latitude RR moves by 0.004 | `R/24` §2 | `outputs/tables/covid_sensitivity.csv` | ✅ 1.1509 → 1.1470 |
| Sub-period suicide counts | 4,155–8,035 per block | `R/23_temporal_windows.R` | `outputs/tables/robustness_master.csv` | ✅ 4,155 / 6,668 / 6,899 / 7,361 / 7,607 / 8,035 |
| Latitude absorbed / poverty survives in every block | — | `R/23` | same | ✅ all six blocks |
| Sparsity of the annual panel | 19 % of 7,590 comuna-years with zero suicides; 136 of 345 comunas < 2/yr; median 55 pooled | `R/20` §sparsity | `outputs/tables/sparsity_summary.csv` | ✅ 7,590; 19.26 %; 136 (39.4 %); median 55 |
| Panel model estimates | latitude 1.15 [1.11, 1.19]; poverty 1.22 [1.17, 1.27] non-spatial; 1.23 [1.17, 1.29] spatial; comuna RE SD 0.21; surface SD 0.06; ti() SD ≈0.02; ΔAIC 50; poverty × period p = 1.1e-6 | `R/20` | `outputs/tables/panel_gamm_*.csv` | ✅ 1.151 [1.109,1.193]; 1.218 [1.171,1.267]; 1.228 [1.172,1.287]; 0.208 / 0.064 / 0.017; ΔAIC 50.04; p = 1.11e-6 |
| Jackknife influence, rare causes | drowning 1.52 → 1.59/1.59; fire 1.50 → 1.54/1.51; poisoning 1.14 → 1.13/1.14 | `R/04` §2 | `outputs/logs/04_panel_audit.txt` | ✅ 1.519→1.588/1.586; 1.504→1.542/1.509; 1.145→1.133/1.141 |
| VIFs | latitude 1.10, poverty 1.51, rurality 1.43, indigeneity 1.25 | `R/09` | `outputs/logs/09.log` | ✅ exact |
| Poverty–latitude correlation | r = −0.09 | `R/09`, `R/50` §Figure 2 | `outputs/logs/09.log` | ✅ −0.09 |
| Altitude–latitude correlation | r = −0.51 | `R/32` | `outputs/logs/32.log` | ✅ −0.511 |
| Facility density–rurality correlation | r = 0.65 | `R/32` | same | ✅ 0.653 |
| Coordinate anisotropy | latitude span 37.3°; 67–106 km per degree of longitude | `R/04` §e | `outputs/logs/04_panel_audit.txt` | ✅ 37.3°; 67.0 / 92.8 / 106.2 |
| Moran distance band | 0.38° ≈ 38 km; 63 comunas with no neighbour | `R/04` §f | same | ✅ 0.376°, ≈38 km, 63 comunas |
| Exploratory sex model (S9 text) | female main RR 0.87; poverty 1.30 [1.25, 1.37] male vs 1.08 [1.02, 1.14] female, interaction p = 5e-12; latitude 1.19 vs 1.03, p = 2e-6; ΔAIC −71 | `R/50` §S9 | `outputs/logs/50.log` | ✅ 0.873; 1.304/1.078, p = 4.9e-12; 1.187/1.025, p = 2.1e-6; ΔAIC −70.96 |
| Yearly gradient stability | 22 positive slopes, 21 significant, 0.100–0.372, trend p = 0.96 | `R/24` §3, §5 | `outputs/tables/yearly_gradient_trend.csv` | ✅ exact |

## 5. Results computed but **not yet in the manuscript**

These are complete analyses from the r3 revision round whose text and tables
had not been merged into `paper_bmc.tex` / `additional_file_1.tex` at the time
this repository was assembled. They are included so a reviewer sees the whole
record. Supplement numbers S16–S19 are reserved for them.

| Analysis | Script | Key figures | ✔ |
|---|---|---|---|
| CAR / BYM areal models, suicide (six specifications) | `R/12_car_bym_models.R` §0–2 | poverty RR M0b 1.220, M1 TPRS 1.238, M3 ICAR ≈1.22, M4 BYM ≈1.22, M5 1.241; AIC 2888.6 / 2882.0 / ≈2840 / ≈2715; residual Moran 0.172 → 0.095 → ≈0.00 (ICAR) → ≈0.02 (BYM); BYM fitted structured SD ≈0.18 vs unstructured ≈0.10; corr(structured field, TPRS surface) ≈0.86–0.88; adjacency 804 edges, 4 isolates repaired, one component, degree median 5 | ✅ suicide block re-run and verified — see note ② |
| All-cause (seven-cause) BYM comparison and concordance | `R/12` §3–5 | per-cause BYM vs the primary spatial matrix; `fig_bym.png` | ⏳ still fitting when the repository was committed |
| Local Moran / LISA + named clusters | `R/13_moran_global_local.R`, `R/50` §LISA | see the S18–S19 row above; `fig_lisa_clusters.png` | ✅ |

② **Numerical tolerance in the CAR/BYM block.** The specifications that carry
no ICAR/MRF term reproduce the working repository *exactly* (M0b AIC 2888.59,
M1 2881.96, M5 2716.72; poverty 1.220 / 1.238 / 1.241). The ICAR and BYM fits
land a few AIC points away (M3 2835.1 here vs 2844.7 there; M4 2714.3 vs
2715.8) and the poverty rate ratio moves in the third decimal (1.218 vs
1.222), because a 345-level MRF smooth has a flat, multi-modal smoothing-
parameter surface and `mgcv` can settle on slightly different optima. Every
qualitative conclusion is unchanged: poverty ≈1.22 under BYM, residual Moran's
I driven to non-significance, and the fitted structured field strongly
correlated with the thin-plate surface. **If these tables go into the
supplement, the author should fix `method=` / starting values, or quote the
estimates to two decimals.**

---

## UNTRACED

Values in the manuscript that this repository cannot tie to a specific script,
listed rather than guessed.

1. ~~Table S10, the AIC row.~~ **RESOLVED during assembly.**
   `R/32_measured_mechanisms.R` prints `AIC: m4=2888.6  m5e=2890.3
   m5h=2890.6  m6=2892.3`, matching Table S10 exactly. (2888.6 also equals the
   M0b AIC reported by `R/12`, because both fit the same four-covariate
   non-spatial specification — a consistency check, not a coincidence.)

1b. **DISCREPANCY FOUND — supplement text, "5,093 operational establishments
   nationally."** The DEIS registry snapshot contains 5,093 rows coded
   `"Vigente en Operación Habitual"` and a further 210 coded
   `"Vigente en operación habitual"` (lower-case *o*). `R/32` selects with
   `grepl("^Vigente", EstadoFuncionamiento)`, so the facility-density covariate
   that produced Table S10 is built on **5,303** establishments, not 5,093.
   No model result changes — Table S10 is what the code produces — but the
   prose figure does not match the covariate. **The author should either
   correct the sentence to 5,303 or tighten the filter to the exact
   capitalisation and re-run `R/32`.**

2. **Methods, "the WHO modelled series within 0.3–0.5 per 100,000."**
   The comparison of the registry age-standardized series against the WHO
   Global Health Observatory modelled series was done in the legacy
   `verify_national.R` (2018–2021 window, raw-data dependent) and has no
   2002–2023 script in this repository. The WHO series itself is not archived
   here. Not reproducible from this repository as it stands.

3. **Methods, "medical certification of deaths nationally was already
   near-universal (99.0 % by 2003)"** and the ill-defined-cause shares
   (1.6 % nationally; 0.8 % Arica to 4.6 % La Araucanía).
   The ill-defined shares are computed by `R/02_build_panel.R`-equivalent raw
   extraction and are present in `data/derived/undetermined_by_region.csv`
   (column `illdef_pct_all`), so they are traceable; the 99.0 % figure is a
   literature value (Núñez & Icaza 2006), not a computed result.

4. **Introduction, "a national rate of ≈6.8 per 100,000 in 2021, as modelled by
   the WHO."** External literature value, not computed here.

5. **Figure 1's cause-curve panel parameters** (quasi-Poisson GAM smooths on
   latitude, k = 6). These are inside `R/50_figures.R` §Figure 1 and reproduce
   the published PNG byte for byte, but the individual smooth statistics are
   not written to any table.

6. **Results, "the fitted national peak falls in late November"** — the
   calendar interpretation of peak month 11.60. Arithmetic on a reproduced
   number, no separate script.

7. **`data/derived/pop_long.csv`** has no build script in this repository (see
   `data/raw/README.md` §2). Its totals are validated against the manuscript
   (388,700,395 person-years) by `R/04`, but the step from the INE workbook to
   the panel is not scripted. **This is the single largest reproducibility gap
   in the repository** and the author should decide whether to script it or to
   deposit the INE workbook alongside the code.

9. **Table 2, "focal model (+region+smooth) Moran's I ≈ 0.01".**
   No script in this repository prints this exact quantity. `R/15` §5 computes
   Moran's I on the *matrix* model (no region RE, no smooth); `R/12` reports
   0.001 for the ICAR specification and 0.029 for BYM. The published value most
   likely came from an interactive session on the focal model with both the
   region random effect and `s(lon,lat)`. **The author should either add that
   one line to `R/15` or soften the claim to "negligible".**

10. **`data/derived/undetermined_by_year.csv` and `undetermined_by_region.csv`**
   ship as extracted rather than being rebuilt by `R/02_build_panel.R`
   (which rebuilds only the comuna × age counts needed by `R/40`). The
   extraction logic is documented in the header of `R/02`, but the by-year and
   by-region tables would need that section extended to be regenerated from
   raw.
