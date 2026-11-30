# Open aortic arch surgery in the Netherlands, 2013–2024: independent statistical analysis

This is a reproducible R pipeline for the nationwide NHR cohort of open aortic arch surgery in 15 Dutch centres. It covers national volume, case mix, early outcomes, failure to rescue, organ-protection practice, centre variation, long-term survival and survival relative to the general population.

The analysis was developed independently. It is based only on the extract's variable list, the NHR Handbook Cardiochirurgie (v22.2.1), the research questions and established methods. No earlier scripts or results were used.

| Document | Content |
|---|---|
| `statistical_analysis_plan.md` | Questions, endpoints, models, covariates, missing data, multiplicity, sensitivity analyses. Written before analysis. |
| `statistical_methods_report.md` | Why each method was chosen, the assumptions and checks, and how to interpret the results. |
| `results/imputation/analysis_report.md`, `results/complete_case/analysis_report.md` | Generated on each run: every key number, read from the fitted models, for each missing-data method. |
| `results/comparison_missing_data/` | Key estimates from both methods side by side. |

> **Status.** The pipeline has not yet been run on the patient data. Nothing in this repository is a study result.

## Version 36: run everything

`run_v36.R` runs the whole project in one go: the main pipeline (`run_all.R`) and then every standalone analysis for papers 1, 2 and 3, each in a fresh R process. In RGui: `source(file.choose())` and choose `run_v36.R`. If the main pipeline has already been run in this folder: `ALLEEN_NIEUW <- TRUE; source("run_v36.R")`. The status of every script is printed at the end and saved in `results/logs/v36_status.csv` (with a run id and the checksum of the cohort file); each standalone script has its own log in `results/logs/`.

New in v36 (variable definitions unchanged since v34):

* complete-case analysis only; the multiple-imputation route is disabled and stops with an error;
* the run stops when the main pipeline fails, so old and new results cannot be mixed;
* a missing `incl_cohort` variable stops the validation (override: `ARCH_ALLOW_NO_INCL=1`);
* paper 1: three estimands for the year trend, selection versus adjustment, failure-to-rescue sensitivity (`paper1_v36.R`);
* collinearity (GVIF), follow-up and unknown-pathology checks (`checks_v36.R`);
* papers 2 and 3: primary outcome one-year mortality (`statistical_analysis_plan_paper2_3.md`); thresholds exploratory, edge replicates kept in the interval, non-linearity required, absolute risk difference instead of NNT; temperature risk curve from the same centre-fixed-effect model as the odds ratios; instrument analysis labelled hypothesis-generating;
* chronic dissection and infection: excluded and only counted per year (no subgroup analyses);
* all standalone output under `results/complete_case/`.

| Standalone script | Paper | Content | Overview file |
|---|---|---|---|
| `checks_v36.R` | all | follow-up, unknown pathology, collinearity | `checks_v36/overzicht_checks_v36.txt` |
| `paper1_v36.R` | 1 | three estimands, selection vs adjustment, FTR sensitivity | `paper1_v36/overzicht_paper1_v36.txt` |
| `dissectie_groepen.R` | 1 | codes 30/40 per year; dissection code by urgency; sensitivity | `dissection_groups/overzicht_dissectie_groepen.txt` |
| `review_checks.R` | 1 | review checks | `review_checks/overzicht_review.txt` |
| `sens_2018.R` | 1 | sensitivity from 2018; unclassifiable procedures | `sens_2018/overzicht_2018.txt` |
| `cox_no_euroscore.R` | 1 | piecewise and landmark Cox with and without EuroSCORE II | `cox_no_euroscore/overzicht_cox.txt` |
| `period_cr2.R` | 1 | Figure 2C, cluster-robust period comparison | `period_cr2/overzicht_period_cr2.txt` |
| `sens_strict_groups.R` | 1 | acute versus strictly elective | `sens_strict_groups/overzicht_strict_groups.txt` |
| `volume.R` | 2 | volume-outcome, strict groups, splines, Davies test, thresholds | `volume/overzicht_volume.txt` |
| `centre_perfusion.R` | 3 | perfusion practice and volume per centre | `centre_perfusion/overzicht_centre_perfusion.txt` |
| `perfusie_uitkomst.R` | 3 | outcome variation between centres; practice and outcome | `perfusion_outcome/overzicht_perfusie_uitkomst.txt` |
| `perfusie_alle_data.R` | 3 | five perfusion variables and outcome; all / acute / elective | `perfusion_all_data/overzicht_perfusie_alle_data.txt` |
| `temperatuur_uitkomst.R` | 3 | temperature and outcome; acute dissection and elective aneurysm separately | `temperature_outcome/overzicht_temperatuur_uitkomst.txt` |

Overview files are under `results/complete_case/`. The six group-dependent scripts (from `sens_strict_groups.R` down) are run once per group definition, set with `ARCH_GROUPDEF`, and write to `<analysis>_D1`, `_D2` and `_D3`:

| Definition | Acute | Other group |
|---|---|---|
| D1 (paper 1) | urgentie 30/40 or acute dissection code | non-acute: urgentie 10/20 or aneurysm code without an acute classification |
| D2 | urgentie 30/40 (dissection or aneurysm) | elective: urgentie 10 without dissection code |
| D3 | urgentie 30/40 and acute dissection code | elective: urgentie 10 without dissection code |

## Folder structure

```
aortic_arch_analysis/
├── R/00_config.R              paths, NHR codings, ranges, analysis settings (edit here)
├── R/functions.R              shared functions (model fitting, pooling, splines, survival tools)
├── 00_check_environment.R     checks R/package versions, data file, model fitting, parallel (run first)
├── 01_data_validation.R       structure, codings, ranges, duplicates, consistency, derived variables
├── 02_cohort_descriptives.R   flow diagram, Table 1, case-mix trends, missing data, (optional) multiple imputation
├── 03_volume_trends.R         annual counts and rates, Poisson/negative binomial, acute vs non-acute
├── 04_clinical_outcomes.R     risk-adjusted trends, standardised risks, centre variation, LOS, failure to rescue
├── 05_organ_protection.R      temperature, hypothermia, circulatory arrest; within/between-centre trends
├── 06_survival_analysis.R     Kaplan-Meier, Cox, PH checks, piecewise HRs, RMST, landmark, conditional survival
├── 07_population_survival.R   expected survival, Ederer II, Pohar-Perme, SMR, excess hazard
├── 08_sensitivity_analyses.R  prespecified sensitivity analyses
├── 09_tables_figures.R        Tables 1-3, figures, supplement workbook, consistency checks, report
├── 10_compare_missing_data_methods.R   multiple imputation vs complete case (only when imputation is switched on)
├── review_checks.R            standalone, after run_all.R: review checks for paper 1 (acute vs non-acute without EuroSCORE II,
│                              flow counts, arrest-duration missingness, valve coding, extended adjustment, survival/SMR CIs)
├── run_all.R                  runs everything in fresh R sessions (04-09 once per missing-data method)
├── run_complete_case.R        same, complete-case analysis only (no imputation; much faster)
├── data/external/             CBS 37360ned (life tables) and 03759ned (population): public, CC BY 4.0
├── data/derived/              intermediate files (never committed)
└── results/                   all output (never committed)
```

## How to run

1. **R ≥ 4.2** (tested for compatibility with R 4.2.3 on macOS; see below) with the packages `data.table`, `ggplot2`, `lme4`, `survival`, `mice`, `ordinal`, `clubSandwich`, `MASS`, `patchwork`, `scales`, `writexl`, `readxl` and `haven`. On Ubuntu they are available as `r-cran-*` packages; elsewhere, use `install.packages()`. Exact versions are written to `results/session_info.txt`.
2. The data file is read directly from your desktop: **`AORTABOOG_NL_schoon v3(1).xlsx`** (first sheet). The code looks in `Desktop` and `Bureaublad`, including a desktop redirected to OneDrive. The file is only read, never changed or copied. If the file name, sheet or location changes, edit `RAW_FILE_NAME` / `RAW_FILE_SHEET` at the top of `R/00_config.R`, or set the full path in the environment variable `ARCH_RAW_DATA`.
3. From this folder, first run `Rscript 00_check_environment.R`. It checks R and package versions, finds and reads the data file, and tests model fitting and parallel processing. Then run `Rscript run_all.R` (which repeats the check as its first step). In R: `setwd(dirname(file.choose())); source("run_all.R")`. By default this runs the complete-case analysis only (no imputation); results are written to `results/complete_case/`. After a stop, `START <- "05"; source("run_all.R")` resumes at that step.

**On a Mac (Intel, R 4.2.3):** open Terminal, `cd` to the unzipped `aortic_arch_analysis` folder and run the commands above. Install the packages once from R with `install.packages(c("data.table","ggplot2","lme4","survival","mice","ordinal","clubSandwich","MASS","patchwork","scales","writexl","readxl","haven"))`. Parallel fitting works on macOS when run with `Rscript` from Terminal. The data file is found on `~/Desktop`, including an iCloud- or OneDrive-synced desktop.
4. **Review `results/01_validation/validation_report.md` first.** By default the pipeline stops if a coded variable contains values that are not in the NHR handbook (`strict_coding = TRUE`). This is deliberate: it is better to stop than to guess what an undocumented code means.

### Settings (environment variables or `R/00_config.R`)

| Variable | Default | Meaning |
|---|---|---|
| `ARCH_M` | 20 | number of imputations |
| `ARCH_NSIM` | 500 | simulation draws for standardised-risk intervals |
| `ARCH_CORES` | cores − 1 | parallel model fits across imputations (Linux/macOS) |
| `ARCH_GLMM_FALLBACK` | `bobyqa` | last-resort refit for GLMM convergence warnings (`none` = faster; warnings are still reported) |

**Runtime.** Complete-case only: roughly an hour. With the optional imputation (m = 20) on a 4-core machine, expect several hours more, mostly in `04_clinical_outcomes.R`.

## Missing data: two analyses

The adjusted analyses (scripts 04, 05, 06, 08, 09) are run as a **complete-case analysis** (primary, default). Multiple imputation is optional: set `ARCH_METHODS="imputation,complete_case"` to run both. Descriptive results (01–03) and population-referenced survival (07) do not depend on this and are produced once. To run one method only, set `ARCH_MISSING=imputation` or `ARCH_MISSING=complete_case` and run the individual scripts.

## Main outputs (`results/`)

* `imputation/publication/` and `complete_case/publication/`:
  * Table 1 (baseline characteristics, acute vs non-acute), Table 2 (organ protection), Table 3 (early outcomes);
  * Figures 1–8: volume, case mix, adjusted trends, organ protection, centre variation, Kaplan–Meier curves, landmark curves, relative survival;
  * supplementary figures S1–S4;
  * `Tables_and_Supplement.xlsx`;
  * `consistency_checks_tables_figures_models.csv`.
* `01_validation/`, `02_descriptives/`, `03_volume/`, `07_population/`: shared results, as CSV.
* `imputation/` and `complete_case/`: each holds `04_outcomes/`, `05_organ_protection/`, `06_survival/`, `08_sensitivity/`, `publication/` and `analysis_report.md`.
* `complete_case/16_paper1_extra/` (script 16): year x acute interaction, year trends overall and per group (from 2013 and 2015), acute vs non-acute odds ratios, standardised risk per year and group, perfusion practice per year and group, failure-to-rescue decomposition, complete vs incomplete covariate data, centre practice profile, piecewise and landmark hazard ratios.
* `complete_case/figures_paper1/` (script 17): Figures 1–10 and S1 for paper 1 (PNG, TIFF, PDF, SVG), drawn directly from the output of scripts 02, 03, 07 and 16.
* `comparison_missing_data/`: `MI_vs_CC_comparison.xlsx`, `MI_vs_CC_summary.md`, forest plot.
* `session_info.txt`, `logs/`.

All tables and figures are produced from the fitted analyses. None contain values entered by hand.

## Data protection

* Patient-level data, derived data and results are excluded by `.gitignore`. Keep the extract on secured local storage.
* Centres are anonymised (A–O, ordered by volume) in every output. The key is stored only in `data/derived/centre_key.rds`.
* Outputs are aggregates. Before external sharing, check small cells against NHR publication rules.

## Points to confirm with the data provider

These are flagged in the analysis plan (§1.3) and are not assumed:

* that `bronrij` is a row number and there is no patient identifier;
* that `jaar` is the operation year, `leeftijd` is the age in completed years, `overltijd_dag` is the number of days from operation to death or the status check, and `opnameduur` is the number of days from operation to discharge;
* the rules behind the `*_clean`, `pathologie_groep`, `klasse`, `s1_via_bewijs`, `excl_reden`/`incl_cohort` and `overl120d` variables;
* the eGFR formula;
* whether `circ_arrest_duur` includes periods with antegrade cerebral perfusion;
* whether 2024 registrations are complete.

## Data sources

* NHR Handbook Cardiochirurgie v22.2.1 (codings).
* CBS StatLine 37360ned, *Levensverwachting; geslacht, leeftijd* (version 22 June 2026).
* CBS StatLine 03759ned, *Bevolking op 1 januari en gemiddeld* (exported 18 July 2026).

Both CBS tables are published under CC BY 4.0 (source: CBS).
