# RESULTS MAP

Every result in the **final** manuscript and in Additional file 1, mapped to
the script that produces it and the file it lands in.

**Paper:** "The Latitude Gradient of Injury-Cause Mortality across Chile's
Comunas, 2002–2023: an ecological study" (Francisco Richter, Università della
Svizzera italiana), *International Journal of Health Geographics*.

Paths are relative to the repository root. `R/NN` means `R/NN_*.R`. Values are
quoted as they appear in the manuscript (rounded); the scripts print more
digits.

**Verification status.** ✅ = re-executed in this repository and compared with
the final manuscript. ⏳ = not executed here (long-running, or needs the raw
microdata); the code is the code that produced the published number, but the
agreement was not re-checked. The **UNTRACED** section at the bottom lists what
could not be tied to a script at all.

> **Renumbering note.** The r3 revision round renumbered the main-text figures
> (a LISA map entered as Figure 5) and the supplement (now Tables S1–S24,
> Figures S1–S14). Some script-internal file names still carry drafting-round
> labels — `tables_S16_S19.tex` in `R/12`, `tables_S24_S26.tex` in `R/25`,
> `table_S27_amplitude.tex` in `R/22`. The mapping below uses the FINAL numbers.

---

## 1. Main-text figures (final numbering)

| Fig | What it shows | Script | Output file | ✔ |
|---|---|---|---|---|
| **1** (`fig:horiz`) | Chile rotated along latitude, shaded by the **BYM** stabilized comuna suicide rate, with per-cause smooths beneath | `R/16_figure1_surface.R` §5 | `outputs/figures/fig_horizontal_chile_v3.png` | ✅ **byte-identical** to the published render; the surface itself reproduces bit-for-bit (max \|diff\| = 0 over 345 comunas) |
| **2** (`fig:covars`) | The three social covariates against latitude | `R/50_figures.R` §Figure 2 | `outputs/figures/fig_covariates.png` | ✅ (poverty–latitude r = −0.09) |
| **3** (`fig:concept`) | Conceptual diagram of what `beta_lat` estimates | **not R** — TikZ inline in `paper_bmc.tex` | — | n/a |
| **4** (`fig:matrix`) | Spatially adjusted covariate × cause matrix | `R/50_figures.R` §Figure 4, from `R/10` | `outputs/figures/fig_matrix_spatial.png` | ✅ byte-identical |
| **5** (`fig:lisa`) | **LISA cluster maps** (four panels), against the BYM surface | `R/13_moran_global_local.R` → `R/50_figures.R` §Figure 5 | `outputs/figures/fig_lisa_clusters_v3.png` | ✅ data bit-identical; the PNG differs from the published render by 459 bytes of encoding — see section 5 |
| **6** (`fig:partial`) | Partial effect of every covariate on suicide | `R/14_focal_suicide_model.R` | `outputs/figures/fig_glmm_effects.png` | ✅ byte-identical |
| **7** (`fig:season`) | Harmonic seasonal model, **profile-likelihood intervals** | `R/22_seasonality_harmonic.R` §figure v2 | `outputs/figures/fig_seasonality_model_v2.png` | ✅ |

## 2. Main-text tables

| Result | Script | Output file | ✔ |
|---|---|---|---|
| **Table 1** (`tab:spatmatrix`) — 21 spatially adjusted cells | `R/10`; LaTeX by `R/51` | `spatial_matrix_primary.csv`, `table_spatial_matrix.tex` | ✅ all 21 cells |
| **Table 2** (`tab:diag`) — identification diagnostics | per-row below; LaTeX by `R/51` | `table_spatial_diagnostics.tex` | ✅ / ⏳ per row |
| **Table 3** (`tab:icd`) — ICD-10 ranges | static; `ICD10_RANGES` in `R/00_setup.R` | — | ✅ |

### Table 2, row by row

| Row | Value in paper | Script | Output | ✔ |
|---|---|---|---|---|
| Concurvity, poverty smooth (worst / observed) | 0.59 / 0.03 | `R/15` §1, `R/30` §fixed-metric | `outputs/logs/15_deep_diagnostics.txt` | ✅ 0.594 / 0.032 |
| Concurvity, latitude smooth (worst / observed) | 1.00 / 0.98 | same | same | ✅ 1.000 / 0.980 |
| Spatial+, unadjusted RR per SD of poverty | 1.22 [1.17, 1.27] | `R/11` | `outputs/logs/11_spatialplus_results.txt` | ✅ 1.220 [1.172, 1.269] |
| Spatial+, per SD of residualized poverty | 1.15 [1.11, 1.19] | `R/11` | same | ✅ 1.148 [1.106, 1.192] |
| Spatial+, per SD of **original** poverty | 1.23 [1.16, 1.30] | `R/11` | same | ✅ 1.228 [1.162, 1.298] |
| Spatial+ basis sensitivity k = 15–100 | 1.18–1.23 | `R/11` | `spatialplus_k_sensitivity.csv` | ✅ 1.183–1.231 |
| Spatial+ with region RE / without outcome surface | 1.22 / 1.08 [1.04, 1.12] | `R/11` §extra | `11_spatialplus_extra_sensitivity.txt` | ✅ 1.215 / 1.079 |
| Exposure smooth k = 30, edf 24.9, 54.7 % of variance; residual SD 2.93 pp = 67 % of 4.35 | — | `R/11`, `R/30` | same | ✅ exact |
| Dispersion ΔAIC (Poisson − NB) 825; Poisson Pearson dispersion 5.15 | — | `R/15` §3 | `15_deep_diagnostics.txt` | ✅ 825.0 / 5.15 |
| Per-cause dispersion θ, primary models, 8.0 (homicide) – 59.5 (falls) | — | `R/10` | `spatial_diagnostics.csv` | ✅ exact |
| Moran's I, baseline (no covariates) | 0.45 | `R/04` §f | `04_panel_audit.txt` | ✅ 0.446 |
| Moran's I, non-spatial screen, k = 8 / k = 4 / distance band | 0.17 / 0.21 / 0.12 | `R/04` §f, `R/10`, `R/13` | `spatial_diagnostics.csv` | ✅ 0.172 / 0.211 / 0.122 |
| Moran's I, primary spatial models, per cause | ≤ 0.11; significant in 5 of 7 (k = 8), 3 of 7 (band) | `R/10` | `spatial_diagnostics.csv` | ✅ max 0.109 |
| MAUP per-SD, comuna / province / region | poverty 1.22 / 1.08 / 1.00; latitude 1.15 / 1.15 / 1.10 | `R/30` §1 | `maup_scales.csv` | ✅ exact |

## 3. Supplement (Additional file 1) — final numbering

| Result | Script | Output file | ✔ |
|---|---|---|---|
| **Table S1** — regional age-standardized and crude rates | `R/41` §1 | `regional_asr_2002_2023.csv` | ✅ Aysén 15.1 … Metropolitana 8.1 |
| **Table S2** — **focal-model coefficient table** (NEW in r3) | `R/17_focal_coefficients.R` | `focal_coefficients.csv`, `focal_smooth_contrasts.csv`, `table_S2_new.tex` | ✅ rurality 0.99 [0.95,1.03] p=0.65; indigeneity 1.05 [1.00,1.10] p=0.055; poverty smooth p90/p10 1.69 [1.48,1.91]; latitude 1.31 [1.15,1.49]; region RE SD 0.059 [0.024,0.147] p=0.016; full-range poverty RR 3.22 [2.22,4.68]; posterior vs delta agree to 0.003 |
| **Table S3** — 28-cell non-spatial screen | `R/09`, `R/10` | `matrix_full_2002_2023.csv` | ✅ all 28 cells |
| **Table S4** — harmonic seasonal model comparison | `R/22` §1 | `seasonality_model_comparison.csv`, `seasonality_model_table.tex` | ✅ AIC 1659.0 / 1520.8 / 1524.0 / 1523.9 / 1539.0 |
| **Table S5** — per-cause diagnostics of the primary models | `R/10` | `spatial_diagnostics.csv` | ✅ |
| **Table S6** — basis-dimension and coordinate sensitivity | `R/10`; LaTeX by `R/51` | `k_sensitivity_poverty.csv`, `projection_sensitivity.csv` | ✅ max \|ΔRR\| = 0.0079 |
| **Table S7** — period-specific poverty RR | `R/24` §1; LaTeX by `R/51` | `period_implied_povRR.csv` | ✅ 1.27/1.27/1.23/1.22/1.31/1.35 |
| **Table S8** — cross-wave poverty correlations | `R/03` §2 | `crosswave_pearson.csv` | ✅ rebuilt from the downloaded MDS .xlsx |
| **Table S9** — wave-matched poverty refits | `R/21` | `wave_matched_povRR.csv` | ✅ all 12 rows |
| **Table S10** — altitude and facility density | `R/32` | `measured_mechanisms_models.csv` | ✅ incl. AIC 2888.6/2890.3/2890.6/2892.3 |
| **Table S11** — undetermined intent by region | `R/40` + `data/derived/undetermined_by_region.csv` | `undetermined_*.csv` | ✅ 115 deaths; latRR 1.1509→1.1510 |
| **Table S12** — spatio-temporal panel models (was S13) | `R/20` | `panel_gamm_*.csv` | ✅ AIC 11092.6/11092.2/11066.1/11042.2; poverty 1.218/1.228/1.231 |
| **Table S13** — all-subsets specification sensitivity (was S14) | `R/31` | `allsubsets_poverty.csv` | ✅ range 1.189–1.239 |
| **Table S14** — MAUP, per-SD **and fixed-metric** columns (was S15) | `R/30` §1 + §fixed-metric | `maup_scales.csv`, `maup_scale_invariant.csv` | ✅ fixed metric poverty +4.35 pp 1.220/1.124/0.997; latitude +5.88° 1.151/1.104/1.065; SDs 4.35→2.95→2.53 and 5.88→8.46→9.02 |
| **Table S15** — adjacency graph construction (NEW) | `R/12` §1 | `adjacency_summary.csv`, `adjacency_isolates.csv`, `adjacency_bridges.csv` | ✅ identical to source: 847 contiguity edges, 4 isolates, +8, 2 components, +1 bridge, **856 edges**, degree median 5 (1–12); independently confirmed against `spdep::poly2nb` (§7) |
| **Table S16** — suicide: heterogeneity vs dependence (NEW) | `R/12` §2 | `suicide_model_fit.csv`, `suicide_model_coefs.csv` | ✅ **exact match, all seven models** (see §5) |
| **Table S17** — 21-cell matrix under ICAR and BYM (NEW) | `R/12` §3 | `allcause_coefs.csv`, `allcause_rr_wide.csv`, `allcause_concordance.csv` | ✅ produced; the LaTeX rendering `tables_S16_S19.tex` is **byte-identical** to the source |
| **Table S18** — fit and residual Moran's I, four specifications, incl. the areal-effect-excluded column (NEW) | `R/12` §3 + §4 | `allcause_diagnostics.csv`, `allcause_moran.csv`, `allcause_moran_nore.csv` | ✅ `allcause_moran_nore.csv` **bit-identical** to the source: areal-effect-excluded I = 0.119–0.613 (paper: 0.12–0.61), p = 0.001 in all 14 fits, and in **14 of 14** it exceeds the corresponding non-spatial model's I (0.095–0.452; paper: 0.10–0.45) |
| **Table S19** — residual **temporal** dependence (NEW) | `R/25` §1, §4, §6 | `temporal_ac_period_panel.csv`, `temporal_ac_annual_panel.csv` | ✅ **both panels bit-identical** to source. Six-period: lag-1 excess **+0.0499**, z = 3.12, p = 0.0005 (paper ≈ +0.050, z ≈ +3.1, p < 0.001); lag-2 +0.003, z = 0.19, p = 0.42 (paper: no lag-2 signal). Annual: lags 1–3 excess **+0.0685 / +0.0450 / +0.0310**, z = 6.45 / 4.30 / 3.15 (paper +0.068 / +0.045 / +0.031); 100 largest comunas **+0.1217** (paper +0.122); expected count ≥ 1 **+0.0620** (paper +0.062) |
| **Table S20** — model-based AR(1) checks (NEW) | `R/25` §2 (six-period panel), §4 (annual) | `ar1_model_comparison.csv`, `ar1_status.csv`, `ar1_gamm_phi.csv`, `ar1_gamm_annual.csv` | ✅ all four **bit-identical** to source. Six-period Φ = **0.08665**, SE ratio 1.0146, poverty coefficient shift 0.008 SE, poverty rate ratio **1.21146 → 1.21127**. Annual Φ = **0.06237**, poverty **1.22670 → 1.22533**, SE ratio 0.9923 |
| **Table S21** — comuna-block bootstrap SEs (NEW) | `R/25` §3 | `block_bootstrap.csv` | ✅ deterministic columns (β, model SE) exactly identical to source; the bootstrap itself is drawn in the parent process before any fork, so it is reproducible and invariant to the core count (verified identical at 2 and 8 cores) — see section 6 |
| **Table S22** — seasonal amplitude, **profile-likelihood** vs percentile intervals (NEW) | `R/22` §amplitude | `region_amplitude_ci_corrected.csv`, `table_S27_amplitude.tex` | ✅ Arica [1.000,1.212] p=0.711; Tarapacá [1.143,1.443]; R.M. [1.104,1.174]; Aysén [1.161,1.579]; Magallanes [1.116,1.454] p=0.002 |
| **Table S23** — LISA cluster counts (v3) | `R/13` | `lisa_summary_v3.csv` | ✅ **bit-identical** to the source: crude SMR I = 0.372 (16/35/4/1); BYM surface I = **0.572** (22/61/3/2); screen residuals I = 0.172 (7 significant); adjusted residuals I = 0.095 (0 significant) |
| **Table S24** — comunas in each significant local cluster (v3) | `R/13` | `lisa_clusters_named_v3.csv` | ✅ bit-identical (151 rows) |

### Supplement figures

| Fig | Script | Output | ✔ |
|---|---|---|---|
| **S1–S3** | `R/50` §S1-S3 (**raw-gated**) | `fig_eda_*.png` | ⏳ raw-gated |
| **S4–S8** | `R/41` §3 | `fig_sex_gradient / age_profile / gradient_by_age / age_heatmap / trend.png` | ✅ |
| **S9** | `R/50` §S9 | `fig_sex_effects.png` | ✅ |
| **S10** | `R/14` | `fig_glmm_structure.png` | ✅ |
| **S11** | `R/50` §S11 | `fig_covariate_matrix.png` | ✅ |
| **S12** | `R/50` §S12 | `fig_undetermined.png` | ✅ byte-identical |
| **S13** (NEW) | `R/12` §6 | `fig_bym.png` | ✅ produced |
| **S14** (NEW) | `R/25` §5 | `fig_temporal_dependence.png` | ✅ **byte-identical** to the published render |

## 4. Load-bearing in-text numbers

| Result | Value in paper | Script | Output | ✔ |
|---|---|---|---|---|
| Suicides, 2002–2023 | 40,725 | `R/04` §b | `04_panel_audit.txt` | ✅ |
| Person-years, 345 comunas | 388,700,395 | `R/04` §b | same | ✅ exact |
| Comunas 345 of 346; Antártica omitted (2,164 py, 3 deaths) | — | `R/04` §a | same | ✅ |
| Record-level exclusions (143,088 → 352 excluded → 142,733) | — | `R/04` §3 (**raw**) | same | ⏳ raw-gated |
| External-cause deaths 173,347; 38 no comuna; 10 no age | — | `R/02` (**raw**) | `02_build_panel.txt` | ⏳ raw-gated |
| Suicide poverty RR, spatially adjusted | **1.24 [1.18, 1.30]** | `R/10` | `spatial_matrix_primary.csv` | ✅ 1.238 [1.177, 1.302] |
| Suicide poverty RR, non-spatial screen | 1.22 [1.17, 1.27] | `R/09` | `matrix_full_2002_2023.csv` | ✅ |
| Suicide latitude RR, screen; ≈2.4 % per degree | 1.15 [1.11, 1.19] | `R/09`, `R/10` §beta | `10_beta_latitude_numbers.txt` | ✅ 1.1509; 2.42 %/deg; SD 5.88° |
| Latitude forced into the spatial model | RR 0.59 [0.09, 3.81] | `R/10` variant | `spatial_matrix_4cov_variant.csv` | ✅ 0.586 [0.090, 3.813] |
| **Spatial+ 1.23 per original SD** | 1.23 [1.16, 1.30] | `R/11` | `11_spatialplus_results.txt` | ✅ |
| **Wave-matched range 1.11–1.27** | by aligned sub-period | `R/21` | `wave_matched_povRR.csv` | ✅ 1.119/1.137/1.211/1.266 |
| Six-wave mean under the primary spec | 1.31 (against 1.21 unadjusted) | `R/21` | same | ✅ 1.314 / 1.206 |
| **Harmonic peak-to-mean 1.13 [1.11, 1.15]**; peak month 11.6 [11.4, 11.9] | — | `R/22` §1 | `22_seasonality_key_numbers.txt` | ✅ 1.131 [1.113,1.150]; 11.60 [11.35,11.86] |
| Seasonality LRT χ²₂ = 142.2; 2nd harmonic p = 0.66; **latitude × season p = 0.62**; region heterogeneity χ²₂₈ = 40.9, p = 0.055 | — | `R/22` §1 | same | ✅ exact |
| Amplitude flat: 1.13 at 20 °S and 50 °S | — | `R/22` §1 | same | ✅ 1.134 / 1.133 |
| **Undetermined intent: 115 vs 40,725**, 0.28 per 100; 101 in 2004 | — | `R/02` (raw) → `data/derived/`; `R/51` §2 reprints | `51.log` | ✅ from the shipped extraction |
| Undetermined sensitivity: slope 0.183 → 0.184; latRR 1.1509 → 1.1510 | — | `R/40` | `undetermined_*.csv` | ✅ exact |
| **MAUP 1.22 / 1.08 / 1.00** (per SD) | — | `R/30` §1 | `maup_scales.csv` | ✅ |
| **E-values 1.78 / 1.57** | poverty 1.78 (1.63); latitude 1.57 (1.46) | `R/31` | `evalues.csv` | ✅ 1.778 (1.633) / 1.568 (1.459) |
| **All-subsets range 1.19–1.24** | — | `R/31` | `allsubsets_poverty.csv` | ✅ 1.189–1.239 |
| **Global Moran before / after** | 0.17 → 0.09 (suicide); baseline 0.45 | `R/04`, `R/10`, `R/13` | `spatial_diagnostics.csv` | ✅ 0.1722 → 0.0948 |
| **LISA, crude SMR** | I = 0.37; 56 significant; HH 16 (9 Biobío, 5 Araucanía, 2 Ñuble); LL 35 (11 RM, 16 far north, 8 Magallanes); 4 HL + 1 LH | `R/13` | `lisa_summary_v3.csv`, `lisa_clusters_named_v3.csv` | ✅ 0.372; 16/35/4/1 |
| **LISA, stabilized BYM surface** | I = **0.57**; HH **22** (10 Araucanía, 9 Biobío); LL **61** (30 RM, 17 far north, 9 Valparaíso, 5 Biobío); Magallanes leaves the Low–Low class | `R/13` | same | ✅ I = 0.572; HH 22 = Araucanía 10 + Biobío 9 + Ñuble 2 + Los Lagos 1; LL 61 = RM 30 + Valparaíso 9 + Tarapacá 7 + Antofagasta 6 + Biobío 5 + Arica 4 (far north = 7+6+4 = 17); no Magallanes comuna in LL |
| **LISA, residuals** | non-spatial screen 7 comunas (1 HH Antuco, 4 LL Magallanes, 2 HL Timaukel/Iquique); primary spatial model **0** comunas, minimum q = 0.28 | `R/13` | same | ✅ 1 HH Biobío + 4 LL Magallanes + 2 HL (Magallanes, Tarapacá) = 7; adjusted residuals none |
| **Figure 1 BYM surface** | rate range 5.1–29.0, median 12.4; national rate 10.5 | `R/16` §5 | `data/derived/comuna_stab_rate_bym.csv`, `fig1_caption_numbers.csv` | ✅ 5.078–29.021, median 12.36; surface identical to the published CSV |
| Figure 1 BYM **component SDs** | 0.31 [0.24, 0.40] and 0.21 [0.18, 0.23] on the log scale | `R/16` §6 (ported after the first pass — otherwise untraced) | `outputs/logs/03e_log.txt` | ✅ 0.3073 [0.2377, 0.3972] and 0.2055 [0.1814, 0.2327] |
| **Superseded surface, the case against it** | calibration slope 0.44 against 0.96 over the 108 comunas with ≥100 suicides; regional MAE 8.7 % against 0.3 %; k = 150 does not remove it | `R/16` §1–2, §4 | `largecount_calibration.csv`, `bym_comparison.csv`, `bym_region_aggregate.csv` | ✅ 0.4357 against 0.9610; MAE 8.66 % against 0.31 %; k = 150 gives 0.5302 |
| **AR(1) parameter, six-period panel** — *gamm `corAR1` profile estimate* | Φ = 0.087 | `R/25` §2 | `ar1_gamm_phi.csv` | ✅ 0.08665 |
| **AR(1) parameter, six-period panel** — *plug-in bias-corrected lag-1*, a **different estimator** on the **same** panel; do not conflate with the line above | (not quoted in the paper) | `R/25` §1 | `temporal_ac_rho_plugin.csv` | ✅ 0.0689 |
| **AR(1) parameter, annual panel** — *gamm `corAR1`* | Φ = 0.062 | `R/25` §4 | `ar1_gamm_annual.csv` | ✅ 0.06237 |
| Adjacency graph | 856 edges, one component | `R/12` §1 | `adjacency_summary.csv` | ✅ exact |
| Regional gradient 0.18/degree, r = 0.77, R² = 0.59, p = 5.4e-4 | — | `R/41` §1 | `regional_asr_2002_2023.csv` | ✅ 0.183, r = 0.766 |
| Latitude × period LRT p = 0.58; poverty × period p = 0.010, ΔAIC 5.2 | — | `R/24` §1 | `period_interaction_LRT.csv` | ✅ 0.5774 / 0.0096 / 5.18 |
| COVID sensitivity: latitude RR moves 0.004 | — | `R/24` §2 | `covid_sensitivity.csv` | ✅ |
| Yearly gradient: 22 positive, 21 significant (2016 p = 0.12), 0.10–0.37, mean 0.25, trend p = 0.96 / 0.97 | — | `R/24` §3, §5 | `yearly_gradient_trend.csv` | ✅ exact |
| Sub-period suicide counts 4,155–8,035 | — | `R/23` | `robustness_master.csv` | ✅ |
| Sparsity: 19 % of 7,590 comuna-years zero; 136 of 345 < 2/yr; median 55 pooled | — | `R/20` §sparsity | `sparsity_summary.csv` | ✅ exact |
| VIFs 1.10 / 1.51 / 1.43 / 1.25; poverty–latitude r = −0.09 | — | `R/09` | `09.log` | ✅ |
| Altitude–latitude r = −0.51; facility–rurality r = 0.65; **5,303 operational establishments** | — | `R/32` | `32.log` | ✅ −0.511 / 0.653 / 5,303 |
| Jackknife influence: drowning 1.52 → 1.59; fire 1.50 → 1.54/1.51; poisoning 1.14 → 1.13/1.14 | — | `R/04` §2 | `04_panel_audit.txt` | ✅ |
| Coordinate anisotropy: span 37.3°, 67–106 km/degree; distance band 0.38° ≈ 38 km, 63 comunas with no neighbour | — | `R/04` §e, §f | same | ✅ |
| Exploratory sex model: poverty 1.30 against 1.08, p = 5e-12; latitude 1.19 against 1.03, p = 2e-6; ΔAIC −71 | — | `R/50` §S9 | `50.log` | ✅ |

---
## 5. Provenance of the derived figures and tables

Two figures in `outputs/figures/` were first added to this repository as copies
of the published renders rather than as products of a pipeline run. Both have
since been regenerated here and the copies overwritten:

* **Figure 1** — `R/16` reproduces `data/derived/comuna_stab_rate_bym.csv` to
  the last digit (maximum absolute difference 0 across all 345 comunas) and the
  regenerated PNG is byte-identical to the published render.
* **Figure 5** — `R/13` reproduces all five `lisa_*_v3.csv` tables bit for bit,
  including the 345-row per-comuna file and the 151-row cluster listing. The
  PNG differs from the published render by 459 bytes in an 825 KB file: that is
  PNG encoding, not content. `R/50` emits a `geom_pointrange(fatten=)`
  deprecation under ggplot2 4.0.0 that the published render predates, and every
  plotted value is identical.

Three earlier notes in this file have been withdrawn as artefacts of comparing
against stale output files rather than the current ones, and are recorded here
so the corrections are not lost: a claimed numerical tolerance in the CAR/BYM
fits (they match exactly, to five decimals), a claimed adjacency edge count of
804 (it is 856; the script uses `sf::st_intersects`, not `st_touches`), and a
discrepancy in the healthcare-facility count (the covariate is built on the
5,303 establishments the registry records under two capitalisations of its
operational status, which is what the supplement states).

Superseded outputs have been removed from `outputs/figures/` so the archive
does not ship figures the paper does not contain:
`fig_horizontal_chile_v2.png` (the thin-plate Figure 1),
`fig_lisa_clusters.png` (the LISA analysis against that surface) and
`fig_seasonality_model.png` (the percentile-interval seasonality figure).
`data/derived/comuna_stab_rate.csv` is retained and marked superseded, because
`R/16` needs it as the comparator that produces the calibration argument.

## 6. Execution status

Every script in `R/` has been executed in this repository against the final
manuscript, with two documented exceptions:

* **The raw-data-gated steps.** `R/01`, `R/02`, the third section of `R/04` and
  the final section of `R/50` (supplementary Figures S1–S3) read the 829 MB
  DEIS microdata, which is public but not redistributed here. They announce
  themselves and skip cleanly when the file is absent. Nothing else depends on
  them: the derived tables in `data/derived/` are what the models consume.
* **`R/25` sections 1, 2, 4 and 5** were executed and verified in an earlier
  pass and were not re-executed after the section-3 bootstrap was made
  deterministic. The generator kind is saved and restored around section 3
  precisely so that those sections are unaffected; that restoration is
  unit-tested.

Two independent checks of the assembly are committed and repeatable as
`Rscript docs/audit_sections.R`:

* a **cross-section capture audit**, which searches every composed script for
  names whose value depends on the order in which sections run — the failure
  mode introduced by concatenating scripts that originally ran as separate
  processes. Nine names are flagged across the repository and all nine are
  benign (dplyr non-standard-evaluation column names, base functions, and one
  constant defined twice with numerically identical values).
* an **RNG audit**, which lists every call consuming randomness with its
  nearest preceding `set.seed()` and flags every parallel apply. The result is
  zero unseeded randomness calls, and one parallel apply — the block bootstrap
  of `R/25` section 3, whose resamples are drawn in the parent process before
  any fork so that the result is reproducible and invariant to the core count.

---

## Known limitations of this archive

The following are recorded so that a reader can tell exactly how far the
reproduction extends. None of them affects the models, tables or figures that
`run_all.R` produces; they concern provenance and, in two cases, quantities the
manuscript takes from external sources.

1. **The population denominators are supplied, not rebuilt.**
   `data/derived/pop_long.csv` holds the comuna × year × age-group × sex
   person-years derived from the INE base-2017 projections
   (388,700,395 person-years over the 345 analysed comunas, 2002–2023). The
   step from the INE workbook to that panel is not scripted here, because the
   workbook's file name changes between INE releases. `R/04` validates the
   panel's totals against the figures reported in the paper, but the build
   itself cannot be re-run from this archive. This is the widest provenance gap
   in the repository.

2. **Two undetermined-intent tables are supplied, not rebuilt.**
   `data/derived/undetermined_by_year.csv` and `undetermined_by_region.csv`
   ship as extracted from the raw microdata. `R/02_build_panel.R` rebuilds only
   the comuna × age-group counts that `R/40` consumes; extending it to the
   by-year and by-region tabulations would require adding that section. The
   extraction rules are documented in the header of `R/02`.

3. **The WHO comparison is not reproduced here.** The Methods statement that
   the registry series tracks the WHO modelled series within 0.3–0.5 per
   100,000 was computed in an earlier, 2018–2021 analysis against a WHO Global
   Health Observatory series that is not archived in this repository, and no
   script here recomputes it.

4. **Two figures are literature values, not computed quantities.** The
   Introduction's national rate of approximately 6.8 per 100,000 for 2021 is
   the WHO modelled estimate, and the statement that medical certification was
   near-universal by 2003 (99.0 %) is from Núñez & Icaza (2006). Neither is
   produced by any script here.

5. **Figure 1's cause-curve panel reports no separate statistics.** The seven
   per-cause quasi-Poisson smooths on latitude (basis dimension 6) are fitted
   inside `R/16` section 5 to draw the panel; their individual fit statistics
   are not written to any table.

6. **Two quoted values are arithmetic on scripted output.** The description of
   the fitted seasonal peak as falling in "late November" is the calendar
   reading of the reproduced peak month of 11.60, and the "far-northern cold
   spot to 17" of the LISA analysis is the sum of three regional tallies that
   `R/13` writes individually to `lisa_clusters_by_region_v3.csv`
   (Tarapacá 7, Antofagasta 6, Arica y Parinacota 4).

### Residual spatial autocorrelation of the focal suicide model

`R/15` section 5 computes the residual Moran's I of the focal suicide model —
the specification carrying both the region random effect and the thin-plate
surface `s(lon,lat)` — using the same deviance residuals, row-standardized
weights and 999-permutation null as every other Moran's I in the paper. The
values obtained are:

| model | k = 4 NN | k = 8 NN | distance band |
|---|---|---|---|
| focal, region effect only | 0.142 | 0.103 | 0.114 |
| focal, region effect + `s(lon,lat)`, k = 30 | 0.146 | 0.107 | 0.114 |
| focal, region effect + `s(lon,lat)`, k = 100 | 0.146 | 0.107 | 0.114 |

All are significant at p ≤ 0.008. For comparison, the covariate-free baseline
is 0.446, the non-spatial screen is 0.172 on k = 8 weights, the primary
spatially adjusted suicide model is 0.095, and the adjacency-based models of
`R/12` give −0.013 (ICAR) and 0.016 (BYM).
