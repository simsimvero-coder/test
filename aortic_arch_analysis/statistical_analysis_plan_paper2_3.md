# Statistical analysis plan, papers 2 and 3 (addendum, v36)

**Status and honesty statement.** This addendum was written on 30 November 2026, after exploratory analyses of both questions had been run and seen (v35 and earlier). It is therefore not a pre-registration. Its purpose is to fix, from v36 onward, one primary outcome and one primary analysis per paper, so that the remaining analyses are reported as secondary or exploratory and are not selected on significance. Results that were seen before this date are reported as such.

## Common to both papers

* **Cohort**: the analysis cohort of paper 1 (open or hybrid arch surgery with cardiopulmonary bypass, 15 centres). Chronic dissection (code 30) and infection (code 40) are excluded and are not analysed as subgroups; these codes exist only from 1 July 2022, so before that date such patients cannot be identified and remain in the cohort. This is a limitation.
* **Missing data**: complete-case analysis only (investigators' decision). No imputation. For every model the number of patients and events is reported. Sensitivity: operations from 2018 (near-complete registration).
* **Groups**: acute and elective surgery are different diseases and are always analysed separately. Three definitions are reported side by side: D1 (paper 1: urgentie 30/40 or dissection code versus the rest), D2 (urgentie 30/40 versus urgentie 10 without dissection code), D3 (urgentie 30/40 and dissection code versus urgentie 10 without dissection code). **Which definition is primary for papers 2 and 3 has not yet been decided by the investigators**; until then all three are reported in full and none is given priority. Elective operations with a dissection code stay where the definition puts them (acute in D1, neither group in D2/D3).
* **Primary outcome: one-year mortality** (operations up to 2023). Secondary: in-hospital and 30-day mortality, stroke with permanent deficit, renal failure, primary composite, major complication, long-term survival.
* **Clustering**: 15 centres. CR2 cluster-robust standard errors with Satterthwaite degrees of freedom; centre-level bootstrap for curves. Centres are never ranked.
* **Multiplicity**: the primary analysis of each paper is one test per group. Secondary outcomes: Benjamini-Hochberg within group and model, labelled secondary. Everything else is exploratory.

## Paper 2: volume and outcome

* **Primary analysis**: one-year mortality against centre-year volume in the same group, as a continuous exposure (odds ratio per 10 operations/year), adjusted for age (spline), sex, logit EuroSCORE II, previous cardiac surgery and calendar year; period 2018-2024.
* **Shape**: restricted cubic spline (3 knots), CR2 Wald tests of any effect and of non-linearity. Sensitivity: 4 knots, centre mean annual volume, previous-year volume, total arch volume, random centre intercept, within/between-centre decomposition, Cox model for long-term survival.
* **Exploratory only**: tertiles, the Davies test (assumes independent patients), elbow and hinge thresholds, and the comparison of centres below and above a threshold. A threshold is called "supported" only with a significant volume effect, significant non-linearity, a decreasing curve in at least 95% of centre-bootstrap replicates and fewer than half of the hinge solutions at the edge; the interval uses all replicates. The difference in standardised risk is reported as an absolute risk difference, not as a number needed to treat. No minimum-volume recommendation is derived from 15 centres.

## Paper 3: perfusion strategy and outcome

* **Primary exposure**: nadir temperature, (i) in categories deep (<=20 C), low-moderate (20.1-24), high-moderate (24.1-28, reference), mild/normothermia (>28), and (ii) continuous with a restricted cubic spline.
* **Primary analysis**: one-year mortality, logistic regression with centre as fixed effect (patients compared within their own centre), centre-year volume in the same group, case mix (age, sex, logit EuroSCORE II, previous cardiac surgery, year; in the acute group also salvage urgency and dissection code) and procedure (root, descending aorta, valve, CABG, FET).
* **Strategy model (secondary)**: temperature, circulatory arrest yes/no and arrest duration together. Cardiopulmonary bypass and cross-clamp time are reported separately as markers of operative complexity and intraoperative problems, not as strategy, and are not in the primary model. Collinearity is reported (generalised variance inflation factors).
* **Exploratory only**: arrest duration by temperature interaction, three-level decomposition of temperature policy, centre preference as instrument (hypothesis-generating; exclusion restriction not verifiable), explained centre variation, and the analysis adjusted for type of cerebral perfusion (recorded for acute dissection in a few years only).
* **Interpretation**: observational; confounding by indication (extent of arch repair is not recorded) cannot be excluded. The number of centres that contribute to each within-centre comparison is reported.
