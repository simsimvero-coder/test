# Paper 3a – Methods (draft, 28-12-2026)

Items marked [check] must be verified against the NHR data dictionary or study protocol before submission.

## Study design and data source
This retrospective cohort study used data from the Netherlands Heart Registration (NHR), a nationwide quality registry that prospectively collects data on all cardiac surgical procedures in the Netherlands. Fifteen centres performing aortic arch surgery contributed data. All analyses were performed within a secure remote research environment; only aggregated results left this environment. [check: ethics approval / waiver of informed consent, NHR data request number]

## Study population
We included adult patients who underwent non-acute (elective or urgent) aortic arch surgery with hypothermic circulatory arrest between 2013 and 2024. Acute (emergency) procedures were excluded. [check: definition of acute in the NHR] Patients recorded as having no circulatory arrest but with a recorded circulatory arrest duration of more than 5 minutes were classified as having circulatory arrest. Patients with and without concomitant coronary artery bypass grafting (CABG) or valve surgery were included.

Because registration of the nadir temperature was considerably more complete from 2018 onwards, the main analysis was restricted to operations performed between 2018 and 2024; the full period 2013–2024 was analysed as a sensitivity analysis.

## Exposure
The exposure was the nadir body temperature during cardiopulmonary bypass (°C), analysed as a continuous variable. [check: site of temperature measurement in the NHR] For categorical analyses, temperature was classified according to the international consensus on hypothermia in aortic arch surgery (Yan et al., Ann Cardiothorac Surg 2013;2:163–8): deep hypothermia ≤20.0 °C (including profound hypothermia ≤14.0 °C), moderate hypothermia 20.1–28.0 °C, and mild hypothermia 28.1–34.0 °C. Moderate hypothermia was the reference category.

## Outcomes
The primary outcome was operative mortality, defined as death during the index hospital admission or within 30 days of surgery. The key secondary outcome was a composite of major complications: renal failure, stroke (any), or gastrointestinal complication. Further secondary outcomes, each analysed separately, were in-hospital mortality, 30-day mortality, 1-year mortality (operations up to the last year with complete 1-year follow-up), renal failure, any stroke, stroke with residual neurological deficit, mechanical ventilation >24 hours, re-intervention for bleeding or tamponade within 30 days (including percutaneous drainage), and gastrointestinal complication. [check: NHR definitions of each complication] A composite was considered present if any component was present, absent if all components were absent, and missing otherwise.

## Covariates
Patient characteristics used for adjustment were age, sex, logistic EuroSCORE II (logit-transformed) and previous cardiac surgery. Concomitant CABG or valve surgery and the duration of circulatory arrest were not included in the main adjustment set; their roles were examined in separate analyses (see below).

## Statistical analysis
Continuous variables are presented as mean (standard deviation) or median (interquartile range), and categorical variables as numbers and percentages. Included and excluded patients were compared with the t-test or Wilcoxon rank-sum test and the chi-square or Fisher exact test. Analyses were complete case; no imputation was performed.

### Nadir temperature and outcome
The association between nadir temperature and each outcome was estimated with logistic regression in three sequential models:
- Model 1: nadir temperature only.
- Model 2: model 1 plus age, sex, EuroSCORE II and previous cardiac surgery.
- Model 3: model 2 plus a random intercept per hospital (multilevel logistic regression), to account for clustering of patients within hospitals.

Temperature was first entered as a linear term, and odds ratios (OR) are reported per 1 °C and per 5 °C higher nadir temperature; an OR above 1 indicates that a higher temperature was associated with higher odds of the outcome. To allow for a non-linear association, temperature was subsequently modelled with a restricted cubic spline with three knots at the 10th, 50th and 90th percentiles. The overall association and the departure from linearity were tested with likelihood ratio tests (spline model versus a model without temperature, and spline model versus the linear model, respectively). From the spline models, standardised risks were calculated by averaging predicted probabilities over all patients at fixed temperatures (for model 3 with the random effect set to zero, i.e. an average hospital). The temperature with the lowest estimated risk was determined in steps of 0.2 °C within the range supported by the data (at least 20 patients, at least 3 events and at least 3 non-events within ±1 °C); its 95% interval was obtained from 1,000 draws from the multivariate normal distribution of the fixed-effect estimates. ORs with 95% confidence intervals (CI) relative to 24 °C were plotted across the supported temperature range.

To distinguish patient-level from hospital-level associations, model 3 was additionally fitted with temperature decomposed into the hospital mean temperature (between-hospital component) and the deviation of each patient's temperature from that mean (within-hospital component).

### Deep versus moderate versus mild hypothermia
The temperature categories were compared with multilevel logistic regression (model 3 covariates and a random intercept per hospital).

### Adjustment for duration of circulatory arrest
Because temperature and arrest duration are chosen together and adjustment for duration may therefore remove part of the effect of temperature, duration was not part of the main model. Its influence was assessed by fitting model 3 in patients with known arrest duration without (model 3A) and with (model 3B) adjustment for arrest duration (restricted cubic spline, three knots at the 10th, 50th and 90th percentiles). Both models were fitted in the same patients, so that differences reflect the adjustment only.

### Interaction between temperature and duration of circulatory arrest
Effect modification by arrest duration was assessed by adding duration (per 10 minutes, centred at 30 minutes) and its product with temperature (centred at 24 °C), both as continuous variables, to model 3. ORs per 5 °C higher temperature are reported at arrest durations of 15, 30, 45 and 60 minutes, together with standardised risks at 20, 24 and 28 °C. This analysis describes differences in the temperature–risk association across observed arrest durations and was not interpreted causally.

### Isolated versus concomitant surgery
Effect modification by concomitant CABG or valve surgery was assessed with an interaction term between temperature and concomitant surgery, and with analyses stratified by concomitant surgery (age, sex, EuroSCORE II, previous cardiac surgery and a random intercept per hospital).

### Duration of circulatory arrest and complications
The association between arrest duration and each outcome was estimated with multilevel logistic regression, adjusted for nadir temperature and the model 3 covariates, and is reported as OR per 10 minutes longer arrest. Non-linearity was tested with a likelihood ratio test of a restricted cubic spline (three knots) against the linear term.

### General
Multilevel models were fitted by maximum likelihood (Laplace approximation); standard errors of fixed effects were derived from the model's RX-based covariance matrix. All tests were two-sided with a significance level of 0.05. No correction for multiple testing was applied; secondary analyses are considered exploratory. Analyses were performed in R version 4.5 [check exact version] using the packages lme4 and data.table.

## Main deviations from earlier analysis plans (internal note, not for the manuscript)
- Main analysis compares all patients as individuals (multilevel random intercept), not within hospitals (fixed effect); the within/between decomposition shows both.
- MMM composite replaced by major complication (renal failure, stroke, GI); mortality, ventilation and bleeding are analysed separately.
- No adjustment for concomitant surgery in the main model (examined as effect modifier only).
