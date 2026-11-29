# =============================================================================
# temperatuur_uitkomst.R  (one file; run after run_all.R has created data/derived)
# Paper 3: nadir temperature (and circulatory arrest) in relation to outcome.
# Acute and elective surgery are different diseases and are analysed separately
# throughout. The groups follow ARCH_GROUPDEF (see GROUP_DEFS in R/functions.R):
#   D1 acute = urgentie 30/40 or dissection code; non-acute = rest (paper 1);
#   D2 acute = urgentie 30/40 (dissection or aneurysm); elective = urgentie 10, no dissection code;
#   D3 acute = urgentie 30/40 and dissection code;      elective = urgentie 10, no dissection code.
# Output: results/<method>/temperature_outcome_<definition>/.
#   Subgroups (described, and modelled where numbers allow): chronic dissection
#   (code 30) and infection (code 40); these are outside the main cohort and are
#   taken from data/derived/validated.rds with the same surgical selection.
# Design follows the registry literature on this question:
#   - temperature categories as in Yan et al. 2013 / Englum et al. EJCTS 2017 /
#     GOT ICE (Hughes et al. Circulation 2024): deep <=20, low-moderate 20.1-24,
#     high-moderate 24.1-28 (reference), mild/normothermia >28 C;
#   - temperature as a continuous variable with restricted cubic splines and
#     clustering by centre (Seese et al. JTCVS 2023; Xue et al. JTCVS 2024);
#   - arrest duration per 10 minutes (O'Hara et al. Ann Thorac Surg 2020) and its
#     interaction with temperature (Benedetto et al. EJCTS 2021: arrest < / >= 30 min).
# Sections (per disease group):
#   A. Practice: temperature, categories, arrest and its duration; per period.
#   B. Temperature category -> outcome. Model 1 (primary): centre fixed effect +
#      centre-year volume in the same group + case mix + procedure, CR2 by centre.
#      Model 2: random centre intercept + centre mean volume. Also from 2018 only,
#      and Cox for long-term survival (stratified by centre, robust SE).
#   C. Temperature continuous: spline; CR2 Wald tests (any effect, non-linearity);
#      OR versus 25 C at fixed temperatures; standardised risk curve with centre
#      bootstrap band (ARCH_TEMP_BOOT, default 200).
#   D. Arrest duration and temperature: crude outcome by arrest-duration band within
#      temperature stratum; OR per 10 min by stratum; interaction test.
#   E. Centre preference as instrument: mean nadir temperature of the centre in the
#      previous year (same group). First-stage strength, reduced form, and 2SLS
#      risk difference per 2 C lower (centre bootstrap).
#   F. Policy over time: centre median temperature per period; three-level
#      decomposition (centre mean / centre-year deviation / patient deviation).
#   G. Does temperature and arrest practice explain outcome variation between
#      centres (median odds ratio before and after)?
#   H. Acute dissection, years with cerebral perfusion recorded: section B
#      additionally adjusted for type of cerebral perfusion.
#   S. Subgroups: chronic dissection (code 30) and infection (code 40), both recorded
#      only from 1 July 2022, and elective operations with a dissection code
#      (probable chronic dissection, all years).
# Case mix: age (spline), sex, logit EuroSCORE II, previous cardiac surgery, year;
# acute group also salvage versus emergency urgency and acute dissection code. Procedure: root, descending
# aorta, valve, CABG, FET. All analyses are observational. Aggregate output only.
# Output: results/<method>/temperature_outcome/
# Use in RGui:  source(file.choose())   and choose this file.
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  map <- if (.Platform$OS.type == "windows") utils::choose.dir(caption = "Kies de map aortic_arch_analysis") else
    readline("Pad naar de map aortic_arch_analysis: ")
  if (is.na(map) || !file.exists(file.path(map, "R", "00_config.R")))
    stop("Dit is niet de projectmap: R/00_config.R ontbreekt in ", map)
  setwd(map)
}
Sys.setenv(ARCH_METHODS = "complete_case", ARCH_MISSING = "complete_case")
source(file.path("R", "00_config.R")); source(file.path("R", "functions.R"))
suppressMessages({ library(data.table); library(splines); library(survival); library(ggplot2) })
cat("Projectmap:", getwd(), "\nGebruikt cohort: data/derived/cohort.rds, gemaakt op",
    format(file.mtime(file.path(CONFIG$derived_dir, "cohort.rds")), "%Y-%m-%d %H:%M"), "\n")
SUB <- paste0("temperature_outcome_", group_def())
options(width = 250)
B_BOOT <- as.integer(Sys.getenv("ARCH_TEMP_BOOT", "200"))
set.seed(CONFIG$seed)
log_msg("Start temperatuur_uitkomst")

specs <- load_derived("specs.rds")
TCAT <- c("High-moderate (24.1-28)", "Deep (<=20)", "Low-moderate (20.1-24)", "Mild/normothermia (>28)")
prep <- function(d) {
  d <- copy(d); d[, centrum := as.character(centrum)]
  d[, `:=`(
    temp4   = factor(fcase(temp_min <= 20, TCAT[2], temp_min <= 24, TCAT[3], temp_min <= 28, TCAT[1], temp_min > 28, TCAT[4]), TCAT),
    tlow2   = -temp_min / 2,
    arrest  = as.integer(circ_arrest_b),
    ca10    = fifelse(circ_arrest_b %in% 1 & ca_min > 0, ca_min / 10, NA_real_),
    salvage = as.integer(urgentie %in% 40),
    period  = cut(year, c(2012, 2016, 2020, 2024), c("2013-2016", "2017-2020", "2021-2024")))]
  if ("stroke_any" %in% names(d)) d[, stroke_all := stroke_any]
  d
}
co <- prep(load_derived("cohort.rds"))
co[, grp := group_of(co)]
G <- setNames(lapply(group_labels(), function(g) co[grp %in% g]), group_labels())
for (g in names(G)) {                       # centre-year volume in the same group
  cy <- G[[g]][, .(vol_year = .N), by = .(centrum, year)]
  G[[g]] <- merge(G[[g]], cy, by = c("centrum", "year"))
  G[[g]][, vol_mean := mean(vol_year[!duplicated(year)]), by = centrum]
  G[[g]][, `:=`(vol10 = vol_year / 10, volb10 = vol_mean / 10)]
}
OUTS <- c(dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality",
          stroke_def = "Stroke with permanent deficit", stroke_all = "Any stroke", delirium = "Delirium",
          renal = "Renal failure", comp_primary = "Primary composite", major_compl = "Major complication")
OUTS <- OUTS[names(OUTS) %in% names(co)]
end_of <- function(v) if (v == "d1y") CONFIG$d1y_last_year else max(CONFIG$study_years)
safe <- function(expr, what) tryCatch(expr, error = function(e) { log_msg("  skipped (", what, "): ", conditionMessage(e)); NULL })
keep_terms <- function(t, d) t[vapply(t, function(x) { v <- all.vars(as.formula(paste("~", x)))
  all(v %in% names(d)) && all(vapply(v, function(z) uniqueN(d[[z]][!is.na(d[[z]])]) > 1, logical(1))) }, logical(1))]
base_terms <- function(d) keep_terms(c("year_c", covar_terms(COVARS_M1, specs), "salvage", "acute_dissection",
                                       "root_inv", "desc_inv", "conc_valve", "conc_cabg", "hybrid_fet"), d)
cc_rows <- function(d, f) d[complete.cases(d[, intersect(all.vars(f), names(d)), with = FALSE])]
fm <- function(v, rhs) as.formula(paste(v, "~", paste(rhs, collapse = " + ")), env = globalenv())
cr2 <- function(m, d, pat) {
  ct <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite")
  ct <- ct[grepl(pat, ct$Coef), ]; tq <- qt(.975, ct$df_Satt)
  data.table(term = ct$Coef, or = exp(ct$beta), lower = exp(ct$beta - tq * ct$SE), upper = exp(ct$beta + tq * ct$SE), p = ct$p_Satt)
}
dsub <- function(g, v, from = 2013) G[[g]][!is.na(get(v)) & year >= from & year <= end_of(v)]
ci <- function(o, l, u, p = NA) paste0(sprintf("%.2f (%.2f-%.2f)", o, l, u), fifelse(!is.na(p) & p < .05, "*", ""))
rcs_basis <- function(x, kn) {
  k <- length(kn); nrm <- (kn[k] - kn[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - kn[j], 0)^3 - pmax(x - kn[k - 1], 0)^3 * (kn[k] - kn[j]) / (kn[k] - kn[k - 1]) +
         pmax(x - kn[k], 0)^3 * (kn[k - 1] - kn[j]) / (kn[k] - kn[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("ts", seq_len(ncol(m))); m
}

# ---- A. Practice ------------------------------------------------------------------------------
A <- rbindlist(lapply(names(G), function(g) rbind(
  G[[g]][, .(group = g, period = "All years", n = .N, temp_recorded = sum(!is.na(temp_min)),
             temp_median = as.numeric(median(temp_min, na.rm = TRUE)), temp_q1 = as.numeric(quantile(temp_min, .25, na.rm = TRUE)),
             temp_q3 = as.numeric(quantile(temp_min, .75, na.rm = TRUE)),
             deep_pct = 100 * mean(temp4 == TCAT[2], na.rm = TRUE), lowmod_pct = 100 * mean(temp4 == TCAT[3], na.rm = TRUE),
             highmod_pct = 100 * mean(temp4 == TCAT[1], na.rm = TRUE), mild_pct = 100 * mean(temp4 == TCAT[4], na.rm = TRUE),
             arrest_pct = 100 * mean(arrest, na.rm = TRUE), arrest_min_median = as.numeric(median(ca10 * 10, na.rm = TRUE)),
             in_hospital_pct = 100 * mean(dzh, na.rm = TRUE), stroke_deficit_pct = 100 * mean(stroke_def, na.rm = TRUE))],
  G[[g]][, .(group = g, n = .N, temp_recorded = sum(!is.na(temp_min)),
             temp_median = as.numeric(median(temp_min, na.rm = TRUE)), temp_q1 = as.numeric(quantile(temp_min, .25, na.rm = TRUE)),
             temp_q3 = as.numeric(quantile(temp_min, .75, na.rm = TRUE)),
             deep_pct = 100 * mean(temp4 == TCAT[2], na.rm = TRUE), lowmod_pct = 100 * mean(temp4 == TCAT[3], na.rm = TRUE),
             highmod_pct = 100 * mean(temp4 == TCAT[1], na.rm = TRUE), mild_pct = 100 * mean(temp4 == TCAT[4], na.rm = TRUE),
             arrest_pct = 100 * mean(arrest, na.rm = TRUE), arrest_min_median = as.numeric(median(ca10 * 10, na.rm = TRUE)),
             in_hospital_pct = 100 * mean(dzh, na.rm = TRUE), stroke_deficit_pct = 100 * mean(stroke_def, na.rm = TRUE)),
         by = .(period = as.character(period))][order(period)], use.names = TRUE)))
A2 <- rbindlist(lapply(names(G), function(g) rbindlist(lapply(names(OUTS), function(v) {
  d <- dsub(g, v)[!is.na(temp4)]
  d[, .(group = g, outcome = v, n = .N, events = sum(get(v) == 1), pct = 100 * mean(get(v) == 1)), by = temp4][order(temp4)] }))))
write_out(A, SUB, "A_practice"); write_out(A2, SUB, "A2_crude_outcome_by_temperature_category")

# ---- B. Temperature category -> outcome ---------------------------------------------------------
B <- list()
for (g in names(G)) for (v in names(OUTS)) for (from in c(2013, 2018)) {
  d <- dsub(g, v, from)[!is.na(temp4)]
  if (sum(d[[v]] == 1) < 20) next
  log_msg("B ", g, " / ", v, " / from ", from)
  f1 <- fm(v, c("temp4", base_terms(d), "vol10", "factor(centrum)")); d1 <- cc_rows(d, f1)
  r <- safe(cr2(suppressWarnings(glm(f1, binomial, d1)), d1, "^temp4"), paste("B M1", g, v))
  if (!is.null(r)) B[[length(B) + 1]] <- cbind(group = g, outcome = v, from = from, model = "1. centre fixed + volume (CR2)", n = nrow(d1), events = sum(d1[[v]] == 1), r)
  if (from == 2013) {
    f2 <- fm(v, c("temp4", base_terms(d), "volb10", "(1 | centrum)")); d2 <- cc_rows(d, f2)
    r <- safe({ m <- lme4::glmer(f2, d2, binomial, control = lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
                cf <- summary(m)$coefficients; k <- grep("^temp4", rownames(cf), value = TRUE)
                data.table(term = k, or = exp(cf[k, 1]), lower = exp(cf[k, 1] - 1.96 * cf[k, 2]), upper = exp(cf[k, 1] + 1.96 * cf[k, 2]), p = cf[k, 4]) },
              paste("B M2", g, v))
    if (!is.null(r)) B[[length(B) + 1]] <- cbind(group = g, outcome = v, from = from, model = "2. random intercept + volume", n = nrow(d2), events = sum(d2[[v]] == 1), r)
  }
}
B <- rbindlist(B); B[, contrast := paste(sub("^temp4", "", term), "vs high-moderate")]
B[, p_bh := p.adjust(p, "BH"), by = .(group, from, model)]
write_out(B, SUB, "B_temperature_category_outcome")
# Long-term survival
BC <- rbindlist(lapply(names(G), function(g) safe({
  d <- G[[g]][!is.na(time_d) & !is.na(status) & !is.na(temp4)][, t_years := pmax(time_d, .5) / 365.25]
  f <- as.formula(paste("Surv(t_years, status) ~", paste(c("temp4", base_terms(d), "vol10", "strata(centrum)"), collapse = " + ")))
  d <- cc_rows(d, f); m <- coxph(f, d, cluster = centrum); s <- summary(m)$coefficients; k <- grep("^temp4", rownames(s), value = TRUE)
  data.table(group = g, contrast = paste(sub("^temp4", "", k), "vs high-moderate"), n = m$n, deaths = m$nevent,
             hr = exp(s[k, "coef"]), lower = exp(s[k, "coef"] - 1.96 * s[k, "robust se"]), upper = exp(s[k, "coef"] + 1.96 * s[k, "robust se"]),
             p = s[k, "Pr(>|z|)"]) }, paste("Cox", g))))
write_out(BC, SUB, "B_cox_long_term_survival")

# ---- C. Temperature continuous (spline) ----------------------------------------------------------
TGRID <- c(18, 20, 22, 24, 26, 28, 30); TREF <- 25
C1 <- list(); C2 <- list(); CURVE <- list()
for (g in names(G)) for (v in names(OUTS)) {
  d <- dsub(g, v)[!is.na(temp_min)]
  if (sum(d[[v]] == 1) < 30) next
  log_msg("C ", g, " / ", v)
  kn <- unique(as.numeric(quantile(d$temp_min, c(.10, .50, .90)))); if (length(kn) < 3) next
  Bm <- rcs_basis(d$temp_min, kn); d[, (colnames(Bm)) := as.data.table(Bm)]; bn <- colnames(Bm)
  f <- fm(v, c(bn, base_terms(d), "vol10", "factor(centrum)")); dd <- cc_rows(d, f)
  r <- safe({
    m <- suppressWarnings(glm(f, binomial, dd)); ml <- suppressWarnings(glm(fm(v, c("tlow2", base_terms(dd), "vol10", "factor(centrum)")), binomial, dd))
    V <- clubSandwich::vcovCR(m, cluster = dd$centrum, type = "CR2")
    w_all <- clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(bn), vcov = V, test = "HTZ")
    w_nl  <- clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(bn[-1]), vcov = V, test = "HTZ")
    lin <- cr2(ml, dd, "^tlow2$")
    C1[[length(C1) + 1]] <- data.table(group = g, outcome = v, n = nrow(dd), events = sum(dd[[v]] == 1), knots = paste(round(kn, 1), collapse = "/"),
      or_per_2C_lower = lin$or, lower = lin$lower, upper = lin$upper, p_linear = lin$p,
      p_any_effect_spline = w_all$p_val, p_nonlinear = w_nl$p_val, aic_linear = AIC(ml), aic_spline = AIC(m))
    cf <- coef(m)[bn]; Vb <- as.matrix(V)[bn, bn]; b0 <- rcs_basis(TREF, kn)
    C2[[length(C2) + 1]] <- rbindlist(lapply(TGRID, function(t) { k <- drop(rcs_basis(t, kn) - b0); e <- sum(k * cf); se <- sqrt(drop(t(k) %*% Vb %*% k))
      data.table(group = g, outcome = v, temperature = t, reference = TREF, or = exp(e), lower = exp(e - 1.96 * se), upper = exp(e + 1.96 * se)) }))
    # standardised risk curve with centre bootstrap (centre as fixed effect omitted here: random resampling of whole centres)
    if (v %in% c("dzh", "d1y", "stroke_def", "renal")) {
      Xb <- model.matrix(fm(v, c(base_terms(dd), "vol10"))[-2], dd); y <- dd[[v]]; tt <- dd$temp_min
      grid <- seq(quantile(tt, .05), quantile(tt, .95), length.out = 25)
      curve_of <- function(rows) { X <- Xb[rows, , drop = FALSE]
        ft <- suppressWarnings(glm.fit(cbind(X, rcs_basis(tt[rows], kn)), y[rows], family = binomial())); b <- ft$coefficients; b[is.na(b)] <- 0
        vapply(grid, function(t) mean(plogis(drop(cbind(X, rcs_basis(rep(t, length(rows)), kn)) %*% b))), 0) }
      est <- curve_of(seq_len(nrow(dd))); idx <- split(seq_len(nrow(dd)), dd$centrum)
      bs <- vapply(seq_len(B_BOOT), function(i) tryCatch(curve_of(unlist(idx[sample(names(idx), length(idx), TRUE)], use.names = FALSE)),
                                                         error = function(e) rep(NA_real_, length(grid))), numeric(length(grid)))
      CURVE[[length(CURVE) + 1]] <- data.table(group = g, outcome = v, temperature = grid, risk_pct = 100 * est,
        lower = 100 * apply(bs, 1, quantile, .025, na.rm = TRUE), upper = 100 * apply(bs, 1, quantile, .975, na.rm = TRUE))
    }
    TRUE }, paste("C", g, v))
}
C1 <- rbindlist(C1); C2 <- rbindlist(C2); CURVE <- rbindlist(CURVE)
write_out(C1, SUB, "C1_temperature_continuous_tests"); write_out(C2, SUB, "C2_or_versus_25C"); write_out(CURVE, SUB, "C3_standardised_risk_curve")

# ---- D. Arrest duration and temperature -----------------------------------------------------------
D1 <- list(); D2 <- list()
for (g in names(G)) for (v in names(OUTS)) {
  d <- dsub(g, v)[!is.na(ca10) & !is.na(temp_min)]
  d[, tstr := factor(fifelse(temp_min <= 24, "<=24 C", ">24 C"), c(">24 C", "<=24 C"))]
  d[, caband := cut(ca10 * 10, c(0, 20, 30, 40, 60, Inf), c("<20", "20-29", "30-39", "40-59", ">=60"), right = FALSE)]
  if (sum(d[[v]] == 1) < 30) next
  D1[[length(D1) + 1]] <- d[, .(group = g, outcome = v, n = .N, events = sum(get(v) == 1), pct = 100 * mean(get(v) == 1)), by = .(tstr, caband)][order(tstr, caband)]
  f <- fm(v, c("ca10:tstr", "tstr", base_terms(d), "vol10", "factor(centrum)")); dd <- cc_rows(d, f)
  r <- safe({ m <- suppressWarnings(glm(f, binomial, dd)); a <- cr2(m, dd, "ca10")
    fi <- fm(v, c("ca10", "ca10:tstr", "tstr", base_terms(dd), "vol10", "factor(centrum)")); mi <- suppressWarnings(glm(fi, binomial, dd))
    pint <- cr2(mi, dd, "^ca10:tstr|^tstr.*:ca10")$p
    data.table(group = g, outcome = v, n = nrow(dd), events = sum(dd[[v]] == 1), stratum = sub(".*tstr", "", a$term),
               or_per_10min = a$or, lower = a$lower, upper = a$upper, p = a$p, p_interaction = pint[1]) }, paste("D", g, v))
  if (!is.null(r)) D2[[length(D2) + 1]] <- r
}
D1 <- rbindlist(D1); D2 <- rbindlist(D2)
write_out(D1, SUB, "D1_crude_outcome_by_arrest_duration_and_temperature"); write_out(D2, SUB, "D2_arrest_duration_by_temperature_stratum")

# ---- E. Centre preference as instrument ------------------------------------------------------------
E <- list()
for (g in names(G)) {
  pref <- G[[g]][!is.na(temp_min), .(z_n = .N, z = mean(temp_min)), by = .(centrum, year)][z_n >= 5][, year := year + 1L][, .(centrum, year, zlow2 = -z / 2)]
  dg <- merge(G[[g]], pref, by = c("centrum", "year"))
  for (v in intersect(c("dzh", "d30", "d1y", "stroke_def", "renal"), names(OUTS))) {
    d <- dg[!is.na(get(v)) & year <= end_of(v) & !is.na(temp_min)]
    W <- c(base_terms(d), "volb10"); f1 <- as.formula(paste("tlow2 ~", paste(c("zlow2", W), collapse = " + ")), env = globalenv())
    d <- cc_rows(d, update(f1, as.formula(paste(". ~ . +", v)))); if (sum(d[[v]] == 1) < 30 || uniqueN(d$centrum) < 6) next
    r <- safe({
      s1 <- lm(f1, d); fs <- clubSandwich::coef_test(s1, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite"); fs <- fs[fs$Coef == "zlow2", ]
      rf <- cr2(suppressWarnings(glm(fm(v, c("zlow2", W)), binomial, d)), d, "^zlow2$")
      X <- model.matrix(as.formula(paste("~", paste(W, collapse = " + "))), d); y <- d[[v]]; x <- d$tlow2; z <- d$zlow2
      tsls <- function(rows) { Xr <- X[rows, , drop = FALSE]; xh <- lm.fit(cbind(Xr, z[rows]), x[rows])$fitted.values
        b <- lm.fit(cbind(Xr, xh), y[rows])$coefficients; 100 * b[length(b)] }
      est <- tsls(seq_len(nrow(d))); idx <- split(seq_len(nrow(d)), d$centrum)
      bs <- vapply(seq_len(max(B_BOOT, 200)), function(i) tryCatch(tsls(unlist(idx[sample(names(idx), length(idx), TRUE)], use.names = FALSE)), error = function(e) NA_real_), 0)
      data.table(group = g, outcome = v, n = nrow(d), events = sum(y == 1), centres = uniqueN(d$centrum),
                 first_stage_coef = fs$beta, first_stage_F = (fs$tstat)^2,
                 reduced_form_or = rf$or, rf_lower = rf$lower, rf_upper = rf$upper, rf_p = rf$p,
                 iv_risk_diff_pp_per_2C_lower = est, iv_lower = quantile(bs, .025, na.rm = TRUE), iv_upper = quantile(bs, .975, na.rm = TRUE)) },
      paste("E", g, v))
    if (!is.null(r)) E[[length(E) + 1]] <- r
  }
}
E <- rbindlist(E); write_out(E, SUB, "E_centre_preference_instrument")

# ---- F. Policy over time -----------------------------------------------------------------------------
F1 <- rbindlist(lapply(names(G), function(g) {
  x <- G[[g]][!is.na(temp_min), .(n = .N, med = as.numeric(median(temp_min))), by = .(centre_lab, period)][n >= 5]
  w <- dcast(x, centre_lab ~ period, value.var = "med"); pc <- intersect(c("2013-2016", "2017-2020", "2021-2024"), names(w))
  if (length(pc) >= 2) w[, change_first_to_last := get(pc[length(pc)]) - get(pc[1])]
  cbind(group = g, w[order(centre_lab)]) }), fill = TRUE)
F2 <- list()
for (g in names(G)) for (v in names(OUTS)) {
  d <- dsub(g, v)[!is.na(temp_min)]; if (sum(d[[v]] == 1) < 30) next
  d[, tc := mean(tlow2), by = centrum]; d[, tcy := mean(tlow2), by = .(centrum, year)]
  d[, `:=`(t_centre = tc, t_centre_year = tcy - tc, t_patient = tlow2 - tcy)]
  f <- fm(v, c("t_centre", "t_centre_year", "t_patient", base_terms(d), "volb10")); dd <- cc_rows(d, f)
  r <- safe(cr2(suppressWarnings(glm(f, binomial, dd)), dd, "^t_"), paste("F", g, v))
  if (!is.null(r)) F2[[length(F2) + 1]] <- cbind(group = g, outcome = v, n = nrow(dd), events = sum(dd[[v]] == 1), r)
}
F2 <- rbindlist(F2)
write_out(F1, SUB, "F1_centre_median_temperature_by_period"); write_out(F2, SUB, "F2_three_level_decomposition")

# ---- G. Does practice explain centre variation? --------------------------------------------------------
Gv <- list()
for (g in names(G)) for (v in intersect(c("dzh", "d30", "d1y", "stroke_def", "renal", "comp_primary"), names(OUTS))) {
  d <- dsub(g, v)[!is.na(temp4) & !is.na(arrest)]; if (sum(d[[v]] == 1) < 30) next
  f0 <- fm(v, c(base_terms(d), "(1 | centrum)")); d <- cc_rows(d, f0)
  r <- safe({ ct <- lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
    s0 <- as.numeric(lme4::VarCorr(lme4::glmer(f0, d, binomial, control = ct))$centrum)
    s1 <- as.numeric(lme4::VarCorr(lme4::glmer(fm(v, c("temp4", "arrest", base_terms(d), "(1 | centrum)")), d, binomial, control = ct))$centrum)
    data.table(group = g, outcome = v, n = nrow(d), events = sum(d[[v]] == 1), mor_case_mix = exp(sqrt(2 * s0) * qnorm(.75)),
               mor_plus_temperature_arrest = exp(sqrt(2 * s1) * qnorm(.75)), variance_explained_pct = if (s0 > 1e-8) 100 * (1 - s1 / s0) else NA_real_) },
    paste("G", g, v))
  if (!is.null(r)) Gv[[length(Gv) + 1]] <- r
}
Gv <- rbindlist(Gv); write_out(Gv, SUB, "G_centre_variation_explained")

# ---- H. Acute dissection with cerebral perfusion recorded ------------------------------------------------
H <- list(); Hn <- NULL
if ("sacp_group" %in% names(co)) {
  dh0 <- G[["Acute"]][seg_ad %in% TRUE & !is.na(sacp_group)]
  Hn <- dh0[, .N, by = .(year, sacp_group)][order(year, sacp_group)]
  for (v in names(OUTS)) {
    d <- dh0[!is.na(get(v)) & year <= end_of(v) & !is.na(temp4)]; if (sum(d[[v]] == 1) < 20) next
    for (adj in c("without", "with")) {
      f <- fm(v, c("temp4", if (adj == "with") "sacp_group", base_terms(d), "volb10")); dd <- cc_rows(d, f)
      r <- safe(cr2(suppressWarnings(glm(f, binomial, dd)), dd, "^temp4"), paste("H", v, adj))
      if (!is.null(r)) H[[length(H) + 1]] <- cbind(outcome = v, cerebral_perfusion_in_model = adj, n = nrow(dd), events = sum(dd[[v]] == 1), r)
    }
  }
}
H <- rbindlist(H); if (nrow(H)) { H[, contrast := paste(sub("^temp4", "", term), "vs high-moderate")]; write_out(H, SUB, "H_acute_dissection_with_cerebral_perfusion") }

# ---- S. Subgroups: chronic dissection and infection --------------------------------------------------------
S1 <- NULL; S2 <- list()
sg <- safe({
  dv <- readRDS(derived_path("validated.rds"))
  s <- dv[included == TRUE & !is.na(jaar) & jaar %in% CONFIG$study_years & ECC %in% c(10, 20, 30) &
          !(aotachir_benadering %in% c(20, 21)) & !(chir_benadering %in% 50)]
  if (isTRUE(CONFIG$exclude_no_aortic_approach)) s <- s[!(aotachir_benadering %in% 0)]
  if (!isTRUE(CONFIG$keep_unknown_approach)) s <- s[!is.na(aotachir_benadering)]
  if ("drop_duplicate" %in% names(s)) s <- s[drop_duplicate == FALSE]
  s <- prep(s[p_chronic %in% TRUE | p_infect %in% TRUE | (seg_ad %in% TRUE & urgentie %in% 10)])
  s[, subgroup := fcase(p_infect %in% TRUE, "Infection (code 40)", p_chronic %in% TRUE, "Chronic dissection (code 30)",
                        default = "Elective with dissection code (probable chronic dissection)")]
  s }, "subgroups from validated.rds")
if (!is.null(sg) && nrow(sg)) {
  S1 <- sg[, .(n = .N, centres = uniqueN(centrum), elective_pct = 100 * mean(urgentie %in% 10), temp_recorded = sum(!is.na(temp_min)),
               temp_median = as.numeric(median(temp_min, na.rm = TRUE)), deep_pct = 100 * mean(temp4 == TCAT[2], na.rm = TRUE),
               arrest_pct = 100 * mean(arrest, na.rm = TRUE), arrest_min_median = as.numeric(median(ca10 * 10, na.rm = TRUE)),
               in_hospital_pct = 100 * mean(dzh, na.rm = TRUE), d30_pct = 100 * mean(d30, na.rm = TRUE),
               stroke_deficit_pct = 100 * mean(stroke_def, na.rm = TRUE), renal_pct = 100 * mean(renal, na.rm = TRUE)), by = subgroup]
  S1b <- rbindlist(lapply(intersect(c("dzh", "d30", "stroke_def", "renal"), names(sg)), function(v)
    sg[!is.na(get(v)) & !is.na(temp4), .(outcome = v, n = .N, events = sum(get(v) == 1), pct = 100 * mean(get(v) == 1)), by = .(subgroup, temp4)][order(subgroup, temp4)]))
  write_out(S1, SUB, "S1_subgroups_description"); write_out(S1b, SUB, "S1b_subgroups_crude_by_temperature")
  for (sgn in unique(sg$subgroup)) for (v in intersect(c("dzh", "d30", "comp_primary", "major_compl"), names(sg))) {
    d <- sg[subgroup == sgn & !is.na(get(v)) & !is.na(temp_min)]; if (sum(d[[v]] == 1) < 20) next
    f <- fm(v, c("tlow2", keep_terms(c("year_c", covar_terms(COVARS_REDUCED, specs)), d))); dd <- cc_rows(d, f)
    if (sum(dd[[v]] == 1) < 20 || uniqueN(dd$centrum) < 4) next
    r <- safe(cr2(glm(f, binomial, dd), dd, "^tlow2$"), paste("S", sgn, v))
    if (!is.null(r)) S2[[length(S2) + 1]] <- cbind(subgroup = sgn, outcome = v, n = nrow(dd), events = sum(dd[[v]] == 1), r)
  }
}
S2 <- rbindlist(S2); if (nrow(S2)) write_out(S2, SUB, "S2_subgroups_temperature_per_2C")

# ---- Figure: standardised risk by nadir temperature --------------------------------------------------------
if (nrow(CURVE)) {
  cv <- copy(CURVE)[, outcome := factor(outcome, levels = names(OUTS), labels = OUTS)]
  p <- ggplot(cv, aes(temperature, risk_pct)) + geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#B5DAC6", alpha = .6) +
    geom_line(colour = "#1B5E4B", linewidth = .9) + facet_grid(outcome ~ group, scales = "free_y") +
    labs(x = "Nadir temperature (°C)", y = "Case-mix-standardised risk (%)",
         caption = "Restricted cubic spline (3 knots); adjusted for case mix, procedure and centre volume; band: centre bootstrap.") +
    theme_pub() + theme(plot.background = element_rect(fill = "white", colour = NA))
  save_fig(p, SUB, "risk_by_nadir_temperature", 9, 10)
}

# ---- Overview -----------------------------------------------------------------------------------------------
f3 <- function(x) { x <- copy(x); num <- names(x)[vapply(x, is.numeric, logical(1))]
  if (length(num)) x[, (num) := lapply(.SD, function(z) ifelse(abs(z) >= 100, round(z, 1), signif(z, 3))), .SDcols = num]; x[] }
pr <- function(x, ...) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 3000, row.names = FALSE, ...))
wideB <- function(g, mod, fr) { x <- B[group == g & model == mod & from == fr]; if (!nrow(x)) return("(geen resultaten)")
  x[, cell := ci(or, lower, upper, p)]; w <- dcast(x, contrast ~ outcome, value.var = "cell"); setcolorder(w, c("contrast", intersect(names(OUTS), names(w)))); pr(w) }
out <- c(sprintf("Temperature and outcome - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), paste("Groups:", GROUP_DEFS[[group_def()]]),
  "==== 0. Groepsindeling ====", capture.output(print(group_counts(co), row.names = FALSE)), "",
  "OR (95%-BI); * P < .05 (ongecorrigeerd). Referentie temperatuur: high-moderate (24.1-28 C).", "",
  "==== A. Praktijk per groep en periode ====", pr(f3(A)), "",
  "==== A2. Ruwe uitkomst (%) per temperatuurcategorie ====",
  pr(dcast(A2[, .(group, temp4, outcome, cell = sprintf("%.1f (%d/%d)", pct, events, n))], group + temp4 ~ outcome, value.var = "cell")), "")
for (g in names(G)) out <- c(out, sprintf("######################## %s ########################", toupper(g)), "",
  sprintf("==== %s B1. Temperatuurcategorie -> uitkomst, HOOFDMODEL (centrum vast + volume, CR2), 2013-2024 ====", g), wideB(g, "1. centre fixed + volume (CR2)", 2013), "",
  sprintf("==== %s B2. Zelfde, random intercept centrum ====", g), wideB(g, "2. random intercept + volume", 2013), "",
  sprintf("==== %s B3. Hoofdmodel, alleen vanaf 2018 ====", g), wideB(g, "1. centre fixed + volume (CR2)", 2018), "",
  sprintf("==== %s B4. Lange-termijnoverleving (Cox, HR) ====", g), pr(f3(BC[group == g, !"group"])), "",
  sprintf("==== %s C1. Temperatuur continu: OR per 2 C kouder, toets op enig effect en op niet-lineariteit ====", g), pr(f3(C1[group == g, !"group"])), "",
  sprintf("==== %s C2. OR ten opzichte van 25 C (spline) ====", g),
  pr(if (nrow(C2[group == g])) dcast(C2[group == g, .(temperature, outcome, cell = sprintf("%.2f (%.2f-%.2f)", or, lower, upper))], temperature ~ outcome, value.var = "cell") else NULL), "",
  sprintf("==== %s D1. Ruwe uitkomst (%%) naar arrestduur (min) binnen temperatuurstratum ====", g),
  pr(if (nrow(D1[group == g])) dcast(D1[group == g, .(outcome, tstr, caband, cell = sprintf("%.1f (%d/%d)", pct, events, n))], outcome + tstr ~ caband, value.var = "cell") else NULL), "",
  sprintf("==== %s D2. OR per 10 min arrest per temperatuurstratum, met interactietoets ====", g), pr(f3(D2[group == g, !"group"])), "",
  sprintf("==== %s E. Voorkeur van het centrum als instrument (gemiddelde temperatuur vorig jaar) ====", g), pr(f3(E[group == g, !"group"])), "",
  sprintf("==== %s F1. Mediane temperatuur per centrum en periode ====", g), pr(F1[group == g, !"group"]), "",
  sprintf("==== %s F2. Drie niveaus: centrumgemiddelde / afwijking centrum-jaar / afwijking patient (OR per 2 C kouder) ====", g),
  pr(if (nrow(F2[group == g])) F2[group == g, .(outcome, n, events, level = term, OR = ci(or, lower, upper, p), p = signif(p, 3))] else NULL), "",
  sprintf("==== %s G. Verklaart temperatuur + arrest de variatie tussen centra? (MOR) ====", g), pr(f3(Gv[group == g, !"group"])), "")
out <- c(out, "######################## ACUTE DISSECTIE MET CEREBRALE PERFUSIE GEREGISTREERD ########################",
  "==== H0. Aantallen per jaar en type ====", pr(Hn), "",
  "==== H. Temperatuurcategorie -> uitkomst, zonder en met correctie voor type cerebrale perfusie ====",
  pr(if (nrow(H)) H[, .(outcome, cerebral_perfusion_in_model, contrast, n, events, OR = ci(or, lower, upper, p), p = signif(p, 3))] else NULL), "",
  "######################## SUBGROEPEN: CHRONISCHE DISSECTIE EN INFECTIE ########################",
  "==== S1. Beschrijving ====", pr(if (!is.null(S1)) f3(S1) else NULL), "",
  "==== S1b. Ruwe uitkomst per temperatuurcategorie ====", pr(if (!is.null(S1)) f3(S1b) else NULL), "",
  "==== S2. OR per 2 C kouder (leeftijd, geslacht, EuroSCORE II, jaar; CR2), waar >= 20 events ====",
  pr(if (nrow(S2)) S2[, .(subgroup, outcome, n, events, OR = ci(or, lower, upper, p), p = signif(p, 3))] else NULL))
f_out <- file.path(out_dir(SUB), "overzicht_temperatuur_uitkomst.txt")
writeLines(out, f_out)
cat("\n\n============ KLAAR ============\nOverzicht:", normalizePath(f_out), "\n")
log_msg("Done. Overview in ", f_out)
