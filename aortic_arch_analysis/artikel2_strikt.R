# =============================================================================
# artikel2_strikt.R - ONE file: paper 2 (volume and outcome) in the STRICT cohort,
# i.e. without patients who also had coronary artery bypass grafting or mitral,
# tricuspid or pulmonary valve surgery. Centre volume is counted over these same
# isolated arch operations (ARCH_VOL_ALL=1 before sourcing: over all arch operations). It contains volume.R and knikpunt_check.R, writes them into
# the project folder (an existing, different version is first copied to the folder
# oude_scripts_<date>), runs each in a fresh R process and puts the overviews together
# in artikel2_strikt_resultaten.txt.
#   1. volume.R          D1 (primary definition)
#   2. knikpunt_check.R  breakpoint: leave-one-centre-out, bootstrap under the linear null
#   3. artikel2_extra.R  2013-2024, non-acute volume as predictor for acute, absolute risks
#   4. volume.R          D2          5. volume.R  D3     (sensitivity definitions)
# The results file starts with a short summary (SAMENVATTING).
# Earlier results in the full cohort are NOT overwritten (they stay in volume_D1 and volume_strict_D1 etc.).
# Needs: the v36 project folder in which run_v36.R has been run (data/derived exists).
# Use in RGui:   source(file.choose())   and choose this file.
#   SNEL <- TRUE     before sourcing: only steps 1 to 3 (definition D1)
#   OPNIEUW <- TRUE  before sourcing: also rerun what already finished
# After an interruption: source the file again; finished parts are skipped.
# =============================================================================
local({ of <- NULL; for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile; if (!is.null(of)) break }
  if (!is.null(of) && file.exists(file.path(dirname(normalizePath(of)), "R", "00_config.R"))) setwd(dirname(normalizePath(of))) })
if (!file.exists(file.path("R", "00_config.R"))) {
  map <- if (.Platform$OS.type == "windows" && interactive()) utils::choose.dir(caption = "Kies de projectmap (waarin run_v36.R en de map R staan)") else NA
  if (is.na(map) || !file.exists(file.path(map, "R", "00_config.R"))) stop("Projectmap niet gevonden: zet dit bestand in de map met run_v36.R en de map R.")
  setwd(map)
}
if (!file.exists(file.path("data", "derived", "cohort.rds"))) stop("data/derived/cohort.rds ontbreekt: draai eerst run_v36.R in deze map.")
if (!any(grepl("group_of <- function", readLines(file.path("R", "functions.R"), warn = FALSE))))
  stop("R/functions.R is niet de versie van v36 (de groepsdefinities ontbreken). Gebruik de map van v36.")
cat("==== Artikel 2 in het strikte cohort ====\nProjectmap:", getwd(), "\n")
Sys.setenv(ARCH_STRICT = "1", ARCH_METHODS = "complete_case", ARCH_MISSING = "complete_case", ARCH_VOLUME_BOOT = Sys.getenv("ARCH_VOLUME_BOOT", "500"))
.na_flag <- function(n) { v <- exists(n, envir = globalenv()) && isTRUE(get(n, envir = globalenv())); if (exists(n, envir = globalenv())) rm(list = n, envir = globalenv()); v }
.na_snel <- .na_flag("SNEL"); .na_fresh <- .na_flag("OPNIEUW")
.na_code <- list()
.na_code[["volume.R"]] <- r"-----(
# =============================================================================
# volume.R  (standalone; not part of run_all.R)
# Run from the project folder after the main pipeline has created data/derived:
#   source("volume.R")
# Paper 2: volume-outcome relation for open aortic arch surgery, 2018-2024
# (period with complete classification and registration). Same analysis cohort as
# paper 1. Groups follow ARCH_GROUPDEF (D1, D2 or D3; see GROUP_DEFS in R/functions.R);
# output goes to results/<method>/volume_<definition>/. Earlier description (D-strict):
#   Acute    = urgentie 30 (emergency) or 40 (salvage), or acute dissection (code 20)
#              in any aortic segment (identical to the acute group of paper 1);
#   Elective = urgentie 10 (elective) without a dissection code (20) in any segment.
#              Chronic dissection (30) and infection (40) are already excluded from the
#              cohort. Urgent operations (urgentie 20) and operations with unknown
#              urgency belong to neither group and are left out of the group analyses;
#              their number is reported (section 0).
#   (superseded by ARCH_GROUPDEF.)
#
# Methods follow the volume-outcome literature (Kawczynski et al., Eur Heart J 2023;
# Heuts et al., Eur Respir J 2025; Govers et al., EJCTS 2026):
#   1. Volume per centre: (a) centre-year volume in the same group (primary,
#      patient-level exposure), (b) centre mean annual volume 2018-2024 (centre
#      characteristic, used for tertiles and as sensitivity), (c) total centre
#      volume (all arch operations), (d) previous-year volume.
#   2. Descriptive: outcomes by volume tertile of centres; adjusted OR/HR per tertile.
#   3. Linear: OR per 10 operations/year, CR2 cluster-robust (Satterthwaite) and
#      random-intercept sensitivity; within/between-centre decomposition (Mundlak).
#   4. Non-linearity: restricted cubic splines with 3 (primary) and 4 knots;
#      CR2 Wald tests of any volume effect and of non-linearity; AIC vs linear.
#      Davies test (as in segmented::davies.test, written out; no package needed) for a change in slope (breakpoint) of the
#      volume term in the adjusted logistic model; it treats patients as independent,
#      so it is a sensitivity check next to the cluster-robust spline tests.
#      Segmented (piecewise linear) model with one breakpoint (4c): breakpoint by
#      profile likelihood with a centre-bootstrap interval, slopes below and above
#      with CR2. Written out here; the package 'segmented' is not needed.
#      Leave-one-centre-out for the linear association (3b).
#   5. Threshold: (a) elbow method on the case-mix-standardised risk curve (point of
#      maximum distance to the chord, as in Kawczynski/Heuts), (b) hinge model
#      (risk falls linearly up to k, flat above), both with 95% intervals from a
#      centre-level cluster bootstrap (whole centres resampled). A threshold is only
#      labelled "supported" if the overall volume effect is significant, the curve
#      decreases, and the bootstrap places it away from the edge of the data.
#   6. Absolute difference in standardised risk between about 10 operations/year and the
#      threshold (percentage points; descriptive, not a causal number needed to treat).
#   Outcomes: in-hospital (primary), 30-day and one-year mortality, primary composite,
#   major complication, failure to rescue (adjusted for number of complications).
#   7. Long-term survival: Cox models (robust SE by centre; gamma frailty
#      sensitivity), linear, spline and tertiles.
#   8. Practice by threshold: centres below versus at/above the volume threshold X
#      (centre mean annual volume in the same group) compared on perfusion practice
#      (nadir temperature, deep hypothermia, circulatory arrest and its duration, CPB
#      and cross-clamp time), procedure, case mix and outcomes. X = the supported elbow
#      threshold for in-hospital mortality; if none is supported, the median centre
#      volume is used and flagged. Override with Sys.setenv(ARCH_VOLUME_THRESHOLD = "x")
#      (one value) or "acute,elective" (two values). Patient-level tests (Wilcoxon/chi-square)
#      and centre-adjusted regressions with CR2 standard errors (15 centres).
# Adjustment throughout: age (spline), sex, logit EuroSCORE II, previous cardiac
# surgery, calendar year. 15 centres: all centre-level inference is limited.
# Output: results/volume/*.csv, figures, and overzicht_volume.txt (summary also shown in the console)
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(survival); library(ggplot2) })
start_log("volume")
log_msg("Missing-data method: ", method_label())
# Strict cohort of paper 2 (decided by the investigators, 6 December 2026): patients who also had coronary artery
# bypass grafting or mitral, tricuspid or pulmonary valve surgery are left out of the ANALYSIS. Centre volume is
# still counted over all operations in the group (the experience of a centre). ARCH_STRICT=0 gives the full cohort.
STRICT <- !identical(Sys.getenv("ARCH_STRICT", "1"), "0")
strict_flag <- function(d) {
  miss <- setdiff(c("conc_cabg", "mklepchir", "tklepchir", "pklepchir"), names(d))
  if (length(miss)) stop("Strict cohort: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written. (ARCH_STRICT=0 runs the full cohort.)")
  is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
  is1(d$conc_cabg) | is1(d$mklepchir) | is1(d$tklepchir) | is1(d$pklepchir)
}
# Volume is counted over the same isolated arch operations as the analysis (investigators, 7 December 2026).
# ARCH_VOL_ALL=1 counts volume over all arch operations in the group, including those with CABG or other valve surgery.
VOL_ISO <- STRICT && !identical(Sys.getenv("ARCH_VOL_ALL", "0"), "1")
SUB <- paste0(if (VOL_ISO) "volume_isolated_" else if (STRICT) "volume_strict_" else "volume_", group_def())
P0 <- 2018; P1 <- max(CONFIG$study_years)
B_BOOT <- as.integer(Sys.getenv("ARCH_VOLUME_BOOT", "500"))
set.seed(CONFIG$seed)

cohort <- load_derived("cohort.rds")
surg   <- load_derived("surgical_cohort.rds")
specs  <- load_derived("specs.rds")
d0     <- copy(analysis_datasets()[[1]])
GROUPS <- GROUP_DEFS[[group_def()]]
GRPS   <- group_labels()
grp_of <- function(d) group_of(d)
cohort <- copy(cohort)[, grp := grp_of(cohort)]
cohort_vol <- if (VOL_ISO) cohort[!strict_flag(cohort)] else cohort          # operations that count towards centre volume
if (VOL_ISO && all(c("conc_cabg", "mklepchir", "tklepchir", "pklepchir") %in% names(surg))) surg <- surg[!strict_flag(surg)]
d0[, grp := grp_of(d0)]
EXCL <- NULL
if (STRICT) {
  d0[, x_left_out := strict_flag(d0)]
  EXCL <- d0[year >= 2018 & year <= max(CONFIG$study_years), .(patients = .N, left_out = sum(x_left_out), pct_left_out = round(100 * mean(x_left_out), 1),
             analysed = sum(!x_left_out)), by = .(group = fifelse(is.na(grp), "Neither group", grp))][order(group)]
  log_msg("Strict cohort: ", sum(d0$x_left_out), " of ", nrow(d0), " patients left out (CABG or mitral/tricuspid/pulmonary valve surgery)")
  d0 <- d0[x_left_out == FALSE]
}
log_msg("Groups (", GROUPS, "): ", paste(names(table(cohort$grp, useNA = "ifany")), table(cohort$grp, useNA = "ifany"), sep = " = ", collapse = "; "))
rhs    <- paste(c("year_c", covar_terms(COVARS_M1, specs)), collapse = " + ")
# Paper 2 definitions (investigators, 6 December 2026). Operative mortality: death during the index admission or
# within 30 days of surgery. Major complication: stroke with or without residual deficit, gastrointestinal
# complication or renal failure. Failure to rescue: operative mortality among patients with a major complication.
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
d0[, opmort := any1(dzh, d30)]
d0[, major_compl := any1(stroke_def, stroke_nodef, renal, gi)]
d0[, n_compl := rowSums(cbind(any1(stroke_def, stroke_nodef), renal, gi) == 1, na.rm = TRUE)]
d0[, ftr := fifelse(major_compl %in% 1, opmort, NA_integer_)]
N_OPMORT_NA <- sum(is.na(d0$opmort) & d0$year >= 2018)
log_msg("Operative mortality: ", sum(d0$opmort == 1, na.rm = TRUE), " deaths; not determinable in ", N_OPMORT_NA, " patients from 2018 (left out of that analysis)")
PRIMARY <- "opmort"    # primary outcome of paper 2 (statistical_analysis_plan_paper2_3.md)
OUTS   <- c(opmort = "Operative mortality (in hospital or within 30 days)", d1y = "One-year mortality",
            ftr = "Failure to rescue (operative death after major complication)",
            dzh = "In-hospital mortality", d30 = "30-day mortality", comp_primary = "Primary composite", major_compl = "Major complication")
OUTS   <- OUTS[names(OUTS) %in% names(d0)]
rhs_for <- function(v) if (v == "ftr") paste(rhs, "+ n_compl") else rhs
end_of <- function(v) if (v == "d1y") min(CONFIG$d1y_last_year, P1) else P1
safe   <- function(expr, what) tryCatch(expr, error = function(e) { log_msg("  skipped (", what, "): ", conditionMessage(e)); NULL })

# ---- 1. Volume measures --------------------------------------------------------------------
d0[, centrum_chr := as.character(centrum)]
vg <- cohort_vol[!is.na(grp), .N, by = .(centrum_chr = as.character(centrum), year, grp)]
vt <- surg[, .(vol_total = .N), by = .(centrum_chr = as.character(centrum), year)]
vp <- copy(vg)[, year := year + 1L][, .(centrum_chr, year, grp, vol_prev = N)]
d0 <- merge(d0, vg[, .(centrum_chr, year, grp, vol_group = N)], by = c("centrum_chr", "year", "grp"), all.x = TRUE)
d0 <- merge(d0, vt, by = c("centrum_chr", "year"), all.x = TRUE)
d0 <- merge(d0, vp, by = c("centrum_chr", "year", "grp"), all.x = TRUE)
d0[is.na(vol_prev), vol_prev := 0]
cm <- vg[year >= P0 & year <= P1, .(vol_mean = sum(N) / (P1 - P0 + 1)), by = .(centrum_chr, grp)]
d0 <- merge(d0, cm, by = c("centrum_chr", "grp"), all.x = TRUE)
d0 <- d0[year >= P0 & year <= P1]
write_out(cm[order(grp, -vol_mean)], SUB, "centre_mean_annual_volume")
G0 <- cohort[year >= P0 & year <= P1, .(n = .N), by = .(grp = fifelse(is.na(grp), "Neither group", grp),
             paper1_group = as.character(urgency2), urgentie, dissection_code = seg_ad %in% TRUE)][order(grp, paper1_group, urgentie)]
write_out(G0, SUB, "group_definition_counts")
if (!is.null(EXCL)) write_out(EXCL, SUB, "strict_cohort_exclusions")

VOLS <- c(vol_group = "Centre-year volume, same group", vol_mean = "Centre mean annual volume 2018-2024",
          vol_total = "Centre-year volume, all arch surgery", vol_prev = "Previous-year volume, same group")

model_data <- function(gr, v) {
  d <- d0[grp == gr & year <= end_of(v) & !is.na(get(v))]
  d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum", if (v == "ftr") "n_compl"), with = FALSE])]
}
cr2_term <- function(m, d, term) {
  r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite")
  r <- r[r$Coef == term, ]
  data.table(or = exp(r$beta), lower = exp(r$beta - qt(.975, r$df_Satt) * r$SE),
             upper = exp(r$beta + qt(.975, r$df_Satt) * r$SE), p = r$p_Satt, df = r$df_Satt)
}
rcs_basis <- function(x, knots) {
  k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 -
         pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("vs", seq_len(ncol(m))); m
}
knots_for <- function(x, nk) unique(as.numeric(quantile(x, if (nk == 3) c(.10, .50, .90) else c(.05, .35, .65, .95))))
add_basis <- function(d, x, kn) { B <- rcs_basis(x, kn); d[, (colnames(B)) := as.data.table(B)]; colnames(B) }
elbow <- function(x, y) {                       # maximum distance to the chord (Kneedle)
  xs <- (x - min(x)) / diff(range(x)); ys <- (y - min(y)) / max(diff(range(y)), 1e-12)
  chord <- ys[1] + (ys[length(ys)] - ys[1]) * xs
  x[which.max(abs(chord - ys))]
}

# ---- 2. Descriptive: tertiles of centres -----------------------------------------------------
tert <- cm[, .(centrum_chr, vol_mean, tertile = cut(rank(vol_mean, ties.method = "first"), 3, labels = c("T1 (low)", "T2", "T3 (high)"))),
           by = grp]
d0 <- merge(d0, tert[, .(centrum_chr, grp, tertile)], by = c("centrum_chr", "grp"), all.x = TRUE)
write_out(tert[, .(centres = .N, vol_min = min(vol_mean), vol_max = max(vol_mean)), by = .(grp, tertile)][order(grp, tertile)],
          SUB, "tertile_definitions")
tert_rows <- list()
for (gr in GRPS) for (v in names(OUTS)) {
  d <- model_data(gr, v); if (sum(d[[v]] == 1) < 20) next
  crude <- d[, .(n = .N, events = sum(get(v) == 1), pct = 100 * mean(get(v) == 1)), by = tertile][order(tertile)]
  d[, tert_num := as.integer(tertile) - 1L]
  m <- glm(as.formula(paste(v, "~ tertile +", rhs_for(v))), binomial, d)
  t2 <- safe(cr2_term(m, d, "tertileT2"), "T2"); t3 <- safe(cr2_term(m, d, "tertileT3 (high)"), "T3")
  mt <- glm(as.formula(paste(v, "~ tert_num +", rhs_for(v))), binomial, d); tr <- safe(cr2_term(mt, d, "tert_num"), "trend")
  tert_rows[[length(tert_rows) + 1]] <- cbind(group = gr, outcome = v, crude,
    or_vs_T1 = c(1, t2$or, t3$or), lower = c(NA, t2$lower, t3$lower), upper = c(NA, t2$upper, t3$upper), p = c(NA, t2$p, t3$p),
    or_per_tertile = tr$or, or_per_tertile_lower = tr$lower, or_per_tertile_upper = tr$upper, p_trend = tr$p)
}
write_out(rbindlist(tert_rows, fill = TRUE), SUB, "outcomes_by_volume_tertile")

# ---- 3-4. Linear, spline, within/between ----------------------------------------------------------
lin <- list(); spl <- list(); curves <- list(); wb <- list()
for (gr in GRPS) for (v in names(OUTS)) for (vv in names(VOLS)) {
  d <- model_data(gr, v); ev <- sum(d[[v]] == 1)
  if (ev < 20) { log_msg("  ", gr, "/", v, ": too few events (", ev, ")"); next }
  log_msg(gr, " / ", v, " / ", vv)
  d[, vol := get(vv)]; d[, vol10 := vol / 10]
  lab <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], n = nrow(d), events = ev,
                    vol_p10 = quantile(d$vol, .1), vol_median = median(d$vol), vol_p90 = quantile(d$vol, .9))
  m_lin <- glm(as.formula(paste(v, "~ vol10 +", rhs_for(v))), binomial, d)
  a <- cr2_term(m_lin, d, "vol10")
  nv <- summary(m_lin)$coefficients["vol10", ]                 # sensitivity: centre ignored (patients treated as independent)
  ri <- safe({ f <- fit_mixed(as.formula(paste(v, "~ vol10 +", rhs_for(v), "+ (1 | centrum)")), d, binomial())
               e <- summary(f$fit)$coefficients["vol10", ]; c(exp(e[1]), exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2]), e[4]) }, "random intercept")
  if (is.null(ri)) ri <- rep(NA_real_, 4)
  lin[[length(lin) + 1]] <- cbind(lab, or_per_10 = a$or, lower = a$lower, upper = a$upper, p_cr2 = a$p, df_satterthwaite = a$df,
                                  or_per_10_ri = ri[1], ri_lower = ri[2], ri_upper = ri[3], ri_p = ri[4],
                                  naive_lower = exp(nv[1] - 1.96 * nv[2]), naive_upper = exp(nv[1] + 1.96 * nv[2]), p_naive_centre_ignored = nv[4], aic_linear = AIC(m_lin))
  for (nk in c(3, 4)) {
    kn <- knots_for(d$vol, nk); if (length(kn) < nk) next
    bn <- add_basis(d, d$vol, kn)
    m_s <- glm(as.formula(paste(v, "~", paste(bn, collapse = " + "), "+", rhs_for(v))), binomial, d)
    V <- clubSandwich::vcovCR(m_s, cluster = d$centrum, type = "CR2")
    w_all <- clubSandwich::Wald_test(m_s, constraints = clubSandwich::constrain_zero(bn), vcov = V, test = "HTZ")
    w_nl  <- clubSandwich::Wald_test(m_s, constraints = clubSandwich::constrain_zero(bn[-1]), vcov = V, test = "HTZ")
    lr_nl <- deviance(m_lin) - deviance(m_s)
    spl[[length(spl) + 1]] <- cbind(lab, knots = nk, knot_values = paste(round(kn, 1), collapse = "/"),
      p_overall_cr2 = w_all$p_val, p_nonlinear_cr2 = w_nl$p_val,
      p_nonlinear_lr = pchisq(lr_nl, nk - 2, lower.tail = FALSE), aic_spline = AIC(m_s), aic_linear = AIC(m_lin))
    if (nk == 3 && vv %in% c("vol_group", "vol_mean")) {
      grid <- seq(quantile(d$vol, .05), quantile(d$vol, .95), length.out = 40)
      std <- vapply(grid, function(g) { nd <- copy(d); add_basis(nd, rep(g, nrow(nd)), kn); mean(predict(m_s, nd, type = "response")) }, 0)
      curves[[length(curves) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], vol = grid, std_risk = std)
    }
  }
  if (vv == "vol_group") {                                  # Mundlak: between (centre mean) vs within (yearly deviation)
    d[, `:=`(vb10 = vol_mean / 10, vw10 = (vol_group - vol_mean) / 10)]
    m_wb <- glm(as.formula(paste(v, "~ vb10 + vw10 +", rhs_for(v))), binomial, d)
    b <- cr2_term(m_wb, d, "vb10"); w <- cr2_term(m_wb, d, "vw10")
    wb[[length(wb) + 1]] <- cbind(lab[, .(group, outcome, n, events)],
      or_between = b$or, between_lower = b$lower, between_upper = b$upper, p_between = b$p,
      or_within = w$or, within_lower = w$lower, within_upper = w$upper, p_within = w$p)
  }
}
write_out(rbindlist(lin), SUB, "linear_models")
write_out(rbindlist(spl), SUB, "spline_tests")
write_out(rbindlist(wb), SUB, "within_between_centre")
CV <- rbindlist(curves); write_out(CV, SUB, "standardised_risk_curves")

# ---- 4b. Davies test for a breakpoint in the volume slope ---------------------------------------------
# Davies test (Davies 1987, Biometrika 74:33-43), identical to segmented::davies.test
# (Muggeo; default type = "lrt", two-sided), written out so that no extra package is
# needed: k candidate breakpoints psi between the 2nd lowest and 2nd highest volume;
# for each psi the model is refitted with an extra slope term pmax(vol - psi, 0) and
# s(psi) = sign(coefficient) * sqrt(deviance reduction); M = max |s|, V = sum |diff(s)|;
# p = min(1, 2 * (1 - pnorm(M) + V * exp(-M^2 / 2) / sqrt(8 * pi))).
davies_glm <- function(fit_lin, d, k = 10) {
  x <- d$vol; sx <- sort(x); ps <- seq(sx[2], sx[length(sx) - 1], length.out = k)
  s <- vapply(ps, function(psi) {
    d$vol_psi <- pmax(x - psi, 0)
    m <- suppressWarnings(update(fit_lin, . ~ . + vol_psi, data = d))
    b <- coef(m)[["vol_psi"]]
    if (is.na(b)) NA_real_ else sign(b) * sqrt(max(0, deviance(fit_lin) - deviance(m))) }, 0)
  ok <- !is.na(s); if (sum(ok) < 3) return(NULL)
  ss <- s[ok]; M <- max(abs(ss)); V <- sum(abs(diff(ss)))
  list(statistic = ps[ok][which.max(abs(ss))], p.value = min(1, 2 * (pnorm(M, lower.tail = FALSE) + V * exp(-M^2 / 2) / sqrt(8 * pi))))
}
dav <- list()
for (gr in GRPS) for (v in names(OUTS)) for (vv in c("vol_group", "vol_mean")) {
  d <- model_data(gr, v); ev <- sum(d[[v]] == 1); if (ev < 20) next
  d[, vol := get(vv)]
  nv <- uniqueN(d$vol); if (nv < 5) next
  m <- glm(as.formula(paste(v, "~ vol +", rhs_for(v))), binomial, d)
  r <- safe(davies_glm(m, d, k = min(10L, nv - 2L)), paste("Davies", gr, v, vv))
  if (is.null(r)) next
  dav[[length(dav) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], n = nrow(d), events = ev,
    distinct_volumes = nv, best_breakpoint = unname(r$statistic), p_davies = r$p.value)
}
DV <- rbindlist(dav); if (nrow(DV)) write_out(DV, SUB, "davies_test_breakpoint")

# ---- 3b. Leave-one-centre-out: does one centre carry the linear association? ---------------------------
loco <- list()
for (gr in GRPS) for (v in intersect(c("opmort", "d1y", "dzh", "d30"), names(OUTS))) {
  d <- model_data(gr, v); if (sum(d[[v]] == 1) < 30) next
  d[, vol10 := vol_group / 10]; f <- as.formula(paste(v, "~ vol10 +", rhs_for(v)))
  full <- cr2_term(glm(f, binomial, d), d, "vol10")
  r <- rbindlist(lapply(unique(as.character(d$centrum)), function(cn) { dd <- d[as.character(centrum) != cn]
    tryCatch(cr2_term(glm(f, binomial, dd), dd, "vol10"), error = function(e) NULL) }))
  loco[[length(loco) + 1]] <- data.table(group = gr, outcome = v, centres = uniqueN(d$centrum),
    or_all_centres = full$or, lower = full$lower, upper = full$upper, p = full$p,
    or_min_when_one_centre_left_out = min(r$or), or_max = max(r$or), p_min = min(r$p), p_max = max(r$p),
    n_significant = sum(r$p < .05), n_or_below_1 = sum(r$or < 1), fits = nrow(r))
}
LOCO <- rbindlist(loco); if (nrow(LOCO)) write_out(LOCO, SUB, "leave_one_centre_out")

# ---- 4c. Segmented (piecewise linear) model: one breakpoint in the volume slope --------------------------
# logit(risk) = b1 * min(vol, psi) + b2 * max(vol - psi, 0) + covariates. psi is estimated by profile
# likelihood over a grid (10th-90th percentile of volume). Unlike the hinge model of section 5, the slope
# above the breakpoint is free (not fixed at zero). Slopes: OR per 10 operations/year below and above psi
# with CR2 standard errors, conditional on the estimated psi. The breakpoint interval comes from a centre
# bootstrap (whole centres resampled; all replicates kept, share at the edge of the grid reported).
# Whether a breakpoint exists is tested with the Davies test (4b) and the cluster-robust spline (4).
seg_profile <- function(y, X, vol, ks) {
  dev <- vapply(ks, function(k) suppressWarnings(glm.fit(cbind(X, pmin(vol, k), pmax(vol - k, 0)), y, family = binomial()))$deviance, 0)
  i <- which.min(dev); c(psi = ks[i], dev = dev[i], edge = as.numeric(i %in% c(1, length(ks))))
}
seg <- list()
for (gr in GRPS) for (v in intersect(c("opmort", "d1y", "dzh", "d30", "comp_primary"), names(OUTS))) for (vv in c("vol_group", "vol_mean")) {
  d <- model_data(gr, v); if (sum(d[[v]] == 1) < 30) next
  log_msg("  segmented ", gr, " / ", v, " / ", vv)
  X <- model.matrix(as.formula(paste("~", rhs_for(v))), d); y <- d[[v]]; vol <- d[[vv]]
  ks <- unique(as.numeric(quantile(vol, seq(.10, .90, by = .02)))); if (length(ks) < 5) next
  s0 <- seg_profile(y, X, vol, ks)
  dev_lin <- suppressWarnings(glm.fit(cbind(X, vol), y, family = binomial()))$deviance
  d[, `:=`(v_below = pmin(vol, s0[["psi"]]) / 10, v_above = pmax(vol - s0[["psi"]], 0) / 10)]
  m <- glm(as.formula(paste(v, "~ v_below + v_above +", rhs_for(v))), binomial, d)
  b <- tryCatch(cr2_term(m, d, "v_below"), error = function(e) data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  a <- tryCatch(cr2_term(m, d, "v_above"), error = function(e) data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  idx <- split(seq_len(nrow(d)), as.character(d$centrum))
  bs <- t(vapply(seq_len(B_BOOT), function(i) { rows <- unlist(idx[sample(names(idx), length(idx), replace = TRUE)], use.names = FALSE)
    tryCatch(seg_profile(y[rows], X[rows, , drop = FALSE], vol[rows], ks)[c("psi", "edge")], error = function(e) c(psi = NA_real_, edge = NA_real_)) }, numeric(2)))
  seg[[length(seg) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], n = nrow(d), events = sum(y == 1),
    breakpoint = s0[["psi"]], bp_low = quantile(bs[, 1], .025, na.rm = TRUE), bp_high = quantile(bs[, 1], .975, na.rm = TRUE),
    share_reps_at_edge = mean(bs[, 2] == 1, na.rm = TRUE), replicates_ok = sum(!is.na(bs[, 1])),
    or_per_10_below = b$or, below_lower = b$lower, below_upper = b$upper, p_below = b$p,
    or_per_10_above = a$or, above_lower = a$lower, above_upper = a$upper, p_above = a$p,
    deviance_gain_vs_linear = dev_lin - s0[["dev"]])
}
SEG <- rbindlist(seg)
if (nrow(SEG)) {
  if (exists("DV") && nrow(DV)) SEG <- merge(SEG, DV[, .(group, outcome, volume, p_davies)], by = c("group", "outcome", "volume"), all.x = TRUE)
  write_out(SEG, SUB, "segmented_model")
}

# ---- 5-6. Thresholds: elbow and hinge, with centre bootstrap; NNT ------------------------------------
hinge_fit <- function(y, X, vol, ks) {
  dev <- vapply(ks, function(k) suppressWarnings(glm.fit(cbind(X, pmin(vol, k)), y, family = binomial()))$deviance, 0)
  i <- which.min(dev)
  fh <- suppressWarnings(glm.fit(cbind(X, pmin(vol, ks[i])), y, family = binomial()))
  dl <- suppressWarnings(glm.fit(cbind(X, vol), y, family = binomial()))$deviance
  c(k = ks[i], or10 = exp(10 * tail(fh$coefficients, 1)), lr_vs_linear = dl - dev[i], edge = as.numeric(i %in% c(1, length(ks))))
}
elbow_fit <- function(y, X, vol, kn, grid) {
  Bm <- rcs_basis(vol, kn)
  f <- suppressWarnings(glm.fit(cbind(X, Bm), y, family = binomial()))
  cf <- f$coefficients; cf[is.na(cf)] <- 0
  std <- vapply(grid, function(g) mean(plogis(drop(cbind(X, rcs_basis(rep(g, length(vol)), kn)) %*% cf))), 0)
  # net_decrease: the curve ends lower than it starts. monotone: it never rises more than 0.5 percentage
  # point above its running minimum (a curve can fall, rise again and still end lower than it started).
  c(elbow = elbow(grid, std), r10 = std[which.min(abs(grid - 10))], decreasing = as.numeric(std[length(std)] < std[1]),
    monotone = as.numeric(max(std - cummin(std)) <= 0.005), std = std)
}
thr <- list(); reps_all <- list()
for (gr in GRPS) for (v in intersect(c("opmort", "dzh", "d30", "d1y", "comp_primary"), names(OUTS))) for (vv in c("vol_group", "vol_mean")) {
  d <- model_data(gr, v); if (sum(d[[v]] == 1) < 30) next
  log_msg("  thresholds ", gr, " / ", v, " / ", vv, " (", B_BOOT, " bootstrap replicates)")
  X <- model.matrix(as.formula(paste("~", rhs)), d); y <- d[[v]]; vol <- d[[vv]]
  ks <- unique(round(quantile(vol, seq(.10, .90, by = .02))))
  kn <- knots_for(vol, 3); grid <- seq(quantile(vol, .05), quantile(vol, .95), length.out = 40)
  h0 <- hinge_fit(y, X, vol, ks); e0 <- elbow_fit(y, X, vol, kn, grid)
  std0 <- e0[grep("^std", names(e0))]
  r_at <- function(x) std0[which.min(abs(grid - x))]
  # v36: absolute difference in standardised risk between the lowest volume on the grid closest to
  # 10 operations/year and the elbow (percentage points). Descriptive, not a causal number needed to treat.
  low_ref <- grid[which.min(abs(grid - 10))]
  ard <- 100 * (r_at(10) - r_at(e0[["elbow"]]))
  idx <- split(seq_len(nrow(d)), as.character(d$centrum))
  reps <- t(vapply(seq_len(B_BOOT), function(b) {
    rows <- unlist(idx[sample(names(idx), length(idx), replace = TRUE)], use.names = FALSE)
    h <- tryCatch(hinge_fit(y[rows], X[rows, , drop = FALSE], vol[rows], ks), error = function(e) rep(NA_real_, 4))
    e <- tryCatch(elbow_fit(y[rows], X[rows, , drop = FALSE], vol[rows], kn, grid)[1:4], error = function(e) rep(NA_real_, 4))
    c(h, e)
  }, numeric(8)))
  colnames(reps) <- c("k", "or10", "lr_vs_linear", "edge", "elbow", "r10", "decreasing", "monotone")
  r <- reps[stats::complete.cases(reps), , drop = FALSE]
  reps_all[[length(reps_all) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], r)
  q <- function(x, p) if (length(x)) as.numeric(quantile(x, p)) else NA_real_
  thr[[length(thr) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], n = nrow(d), events = sum(y == 1),
    centres = length(idx), replicates_ok = nrow(r),
    elbow = e0[["elbow"]], elbow_low = q(r[, "elbow"], .025), elbow_high = q(r[, "elbow"], .975),
    curve_net_decrease = e0[["decreasing"]] == 1, share_reps_net_decrease = mean(r[, "decreasing"] == 1),
    curve_monotone = e0[["monotone"]] == 1, share_reps_monotone = mean(r[, "monotone"] == 1),
    low_volume_reference = low_ref, std_risk_at_low_reference = r_at(10), std_risk_at_elbow = r_at(e0[["elbow"]]), risk_difference_pp = ard,
    hinge_threshold = h0[["k"]], hinge_low = q(r[, "k"], .025), hinge_high = q(r[, "k"], .975),      # v36: all replicates, edge solutions included
    hinge_or_per_10_below = h0[["or10"]], hinge_or_low = q(r[, "or10"], .025), hinge_or_high = q(r[, "or10"], .975),
    share_reps_hinge_at_edge = mean(r[, "edge"] == 1),
    share_reps_hinge_better_than_linear = mean(r[, "lr_vs_linear"] > 3.84 & r[, "edge"] == 0 & r[, "or10"] < 1))
}
TH <- rbindlist(thr)
sp <- rbindlist(spl)[knots == 3, .(group, outcome, volume, p_overall_cr2, p_nonlinear_cr2)]
TH <- merge(TH, sp, by = c("group", "outcome", "volume"), all.x = TRUE)
# v36: a threshold needs evidence of a volume effect AND of non-linearity (a linear decline has no threshold)
# and a curve that decreases monotonically (not merely a lower end than start) in at least 95% of the replicates
TH[, threshold_supported := p_overall_cr2 < .05 & p_nonlinear_cr2 < .05 & curve_monotone & share_reps_monotone >= .95 &
                            share_reps_hinge_at_edge < .5]
write_out(TH, SUB, "thresholds_elbow_hinge_bootstrap")
write_out(rbindlist(reps_all), SUB, "thresholds_bootstrap_replicates")

# ---- 7. Long-term survival (Cox) ---------------------------------------------------------------------
sv <- d0[!is.na(time_d) & !is.na(status)][, t_years := pmax(time_d, .5) / 365.25]
cox_rows <- list(); cox_curves <- list()
for (gr in GRPS) for (vv in c("vol_group", "vol_mean")) {
  d <- sv[grp == gr]; d <- d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum"), with = FALSE])]
  d[, vol := get(vv)]; d[, vol10 := vol / 10]
  fl <- coxph(as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs, "+ cluster(centrum)")), d)
  s <- summary(fl)$coefficients["vol10", ]
  fr <- safe(coxph(as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs, "+ frailty(centrum)")), d), "frailty")
  sf <- if (is.null(fr)) rep(NA_real_, 6) else summary(fr)$coefficients["vol10", ]
  kn <- knots_for(d$vol, 3); bn <- add_basis(d, d$vol, kn)
  fs <- coxph(as.formula(paste("Surv(t_years, status) ~", paste(bn, collapse = " + "), "+", rhs, "+ cluster(centrum)")), d)
  Vr <- fs$var; bi <- match(bn, names(coef(fs)))
  wald <- function(ii) { b <- coef(fs)[ii]; drop(t(b) %*% solve(Vr[ii, ii, drop = FALSE]) %*% b) }
  rows <- list(group = gr, volume = VOLS[[vv]], n = nrow(d), deaths = sum(d$status == 1),
               hr_per_10 = exp(s[["coef"]]), lower = exp(s[["coef"]] - 1.96 * s[["robust se"]]), upper = exp(s[["coef"]] + 1.96 * s[["robust se"]]),
               p_robust = s[["Pr(>|z|)"]],
               hr_per_10_frailty = exp(sf[1]), p_frailty = if (is.null(fr)) NA_real_ else sf[length(sf)],
               p_overall_spline_robust = pchisq(wald(bi), length(bi), lower.tail = FALSE),
               p_nonlinear_spline_robust = pchisq(wald(bi[-1]), length(bi) - 1, lower.tail = FALSE))
  if (vv == "vol_mean") {
    d[, tert_num := as.integer(tertile) - 1L]
    ft <- coxph(as.formula(paste("Surv(t_years, status) ~ tert_num +", rhs, "+ cluster(centrum)")), d)
    st <- summary(ft)$coefficients["tert_num", ]
    rows <- c(rows, hr_per_tertile = exp(st[["coef"]]), hr_tertile_lower = exp(st[["coef"]] - 1.96 * st[["robust se"]]),
              hr_tertile_upper = exp(st[["coef"]] + 1.96 * st[["robust se"]]), p_tertile_trend = st[["Pr(>|z|)"]])
    km <- survfit(Surv(t_years, status) ~ tertile, d)
    cox_curves[[length(cox_curves) + 1]] <- data.table(group = gr, tertile = sub("tertile=", "", rep(names(km$strata), km$strata)),
                                                       time = km$time, surv = km$surv, n_risk = km$n.risk)
  }
  cox_rows[[length(cox_rows) + 1]] <- as.data.table(rows)
}
write_out(rbindlist(cox_rows, fill = TRUE), SUB, "long_term_survival_cox")
KMT <- rbindlist(cox_curves); write_out(KMT[n_risk >= KM_MIN_RISK], SUB, "km_by_volume_tertile")


# ---- 8. Practice by threshold: centres < X versus >= X ------------------------------------------------
thr_env <- as.numeric(strsplit(Sys.getenv("ARCH_VOLUME_THRESHOLD", ""), ",")[[1]])
pick_x <- function(gr) {
  if (length(thr_env) == 2) return(list(x = thr_env[if (gr == "Acute") 1 else 2], source = "set by user"))
  if (length(thr_env) == 1 && !is.na(thr_env)) return(list(x = thr_env, source = "set by user"))
  t <- TH[group == gr & outcome == PRIMARY & volume == VOLS[["vol_mean"]]]
  if (nrow(t) && isTRUE(t$threshold_supported)) return(list(x = t$elbow, source = "supported elbow, one-year mortality (primary outcome)"))
  list(x = median(cm[grp == gr, vol_mean]), source = "median centre volume (no supported threshold)")
}
PRAC_CONT <- c(temp_min = "Nadir temperature (C)", ca_min = "Circulatory arrest duration (min, arrest patients)",
               ecc_min = "Cardiopulmonary bypass time (min)", aox_min = "Cross-clamp time (min)",
               age = "Age (years)", euroscore2 = "EuroSCORE II (%)")
PRAC_BIN  <- c(deep = "Deep hypothermia (<=20 C)", circ_arrest_b = "Circulatory arrest",
               root_inv = "Aortic root involved", desc_inv = "Descending aorta involved",
               hybrid_fet = "Combined open + endovascular (incl. FET)", conc_valve = "Concomitant valve surgery",
               acute_dissection = "Acute aortic dissection", female = "Female sex", prior_cs = "Previous cardiac surgery",
               opmort = "Operative mortality", dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality", comp_primary = "Primary composite",
               major_compl = "Major complication", ftr = "Failure to rescue")
d0[, deep := fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20))]
if (!"acute_dissection" %in% names(d0) && "path3" %in% names(d0)) d0[, acute_dissection := as.integer(path3 == "Acute dissection")]
cmp_rows <- list(); xinfo <- list()
for (gr in GRPS) {
  px <- pick_x(gr); X <- px$x
  d <- d0[grp == gr]; d[, side := factor(fifelse(vol_mean >= X, "high", "low"), c("low", "high"))]
  cen <- unique(d[, .(centrum_chr, vol_mean, side)])
  xinfo[[gr]] <- data.table(group = gr, threshold = X, threshold_source = px$source,
                            centres_below = sum(cen$side == "low"), centres_above = sum(cen$side == "high"),
                            patients_below = sum(d$side == "low"), patients_above = sum(d$side == "high"))
  if (min(table(cen$side)) < 2) { log_msg("  ", gr, ": fewer than 2 centres on one side of X = ", round(X, 1), "; comparison skipped"); next }
  for (vname in intersect(names(PRAC_CONT), names(d))) {
    dd <- d[!is.na(get(vname))]; if (vname == "ca_min") dd <- dd[circ_arrest_b == 1 & ca_min > 0]
    if (uniqueN(dd$side) < 2) next
    s <- dd[, .(n = .N, median = as.numeric(median(get(vname))), q1 = as.numeric(quantile(get(vname), .25)), q3 = as.numeric(quantile(get(vname), .75))), by = side]
    pw <- suppressWarnings(wilcox.test(as.formula(paste(vname, "~ side")), dd)$p.value)
    m <- lm(as.formula(paste(vname, "~ side")), dd)
    r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = dd$centrum, test = "Satterthwaite"); r <- r[r$Coef == "sidehigh", ]
    cmp_rows[[length(cmp_rows) + 1]] <- data.table(group = gr, threshold = X, variable = PRAC_CONT[[vname]], type = "median [IQR]",
      below = sprintf("%.1f [%.1f-%.1f]", s[side == "low", median], s[side == "low", q1], s[side == "low", q3]),
      above = sprintf("%.1f [%.1f-%.1f]", s[side == "high", median], s[side == "high", q1], s[side == "high", q3]),
      n_below = s[side == "low", n], n_above = s[side == "high", n], p_patient = pw,
      difference_mean = r$beta, p_centre_adjusted_cr2 = r$p_Satt)
  }
  for (vname in intersect(names(PRAC_BIN), names(d))) {
    # same year restriction as the primary analysis: one-year mortality only for operations with complete
    # potential follow-up (otherwise early deaths of the last year are counted and its survivors are not)
    dd <- d[!is.na(get(vname)) & year <= end_of(vname)]; if (uniqueN(dd$side) < 2 || sum(dd[[vname]] == 1) < 5) next
    s <- dd[, .(n = .N, k = sum(get(vname) == 1)), by = side]
    pc <- suppressWarnings(chisq.test(table(dd$side, dd[[vname]]))$p.value)
    rhs_v <- if (vname %in% c("opmort", "dzh", "d30", "d1y", "comp_primary", "major_compl", "ftr")) paste("+", rhs_for(vname)) else ""
    fv <- as.formula(paste(vname, "~ side", rhs_v))
    dm <- dd[complete.cases(dd[, intersect(c(all.vars(fv), "centrum"), names(dd)), with = FALSE])]   # v36: model rows = cluster rows
    m <- glm(fv, binomial, dm); stopifnot(nobs(m) == nrow(dm))
    r <- tryCatch(cr2_term(m, dm, "sidehigh"), error = function(e) data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
    cmp_rows[[length(cmp_rows) + 1]] <- data.table(group = gr, threshold = X, variable = PRAC_BIN[[vname]],
      type = if (rhs_v == "") "n (%); OR high vs low, unadjusted" else "n (%); OR high vs low, case-mix adjusted",
      below = sprintf("%d (%.1f)", s[side == "low", k], 100 * s[side == "low", k] / s[side == "low", n]),
      above = sprintf("%d (%.1f)", s[side == "high", k], 100 * s[side == "high", k] / s[side == "high", n]),
      n_below = s[side == "low", n], n_above = s[side == "high", n], p_patient = pc,
      or_high_vs_low = r$or, or_lower = r$lower, or_upper = r$upper, p_centre_adjusted_cr2 = r$p)
  }
}
write_out(rbindlist(xinfo), SUB, "threshold_used_for_comparison")
CMP <- rbindlist(cmp_rows, fill = TRUE); write_out(CMP, SUB, "practice_below_vs_above_threshold")

# ---- Figures --------------------------------------------------------------------------------------
GC <- setNames(c("#1B5E4B", "#5FAE88"), GRPS)
if (nrow(CV)) {
  cvp <- CV[volume == VOLS[["vol_group"]] & outcome %in% c("opmort", "dzh", "d30", "d1y")]
  ths <- TH[volume == VOLS[["vol_group"]] & outcome %in% c("opmort", "dzh", "d30", "d1y")]
  p <- ggplot(cvp, aes(vol, 100 * std_risk, colour = group)) + geom_line(linewidth = .9) +
    geom_vline(data = ths[threshold_supported == TRUE], aes(xintercept = elbow, colour = group), linetype = "22") +
    facet_wrap(~ outcome, scales = "free_y", labeller = as_labeller(OUTS)) + scale_colour_manual(values = GC, name = NULL) +
    labs(x = "Centre volume in the same group (operations per year)", y = "Case-mix-standardised risk (%)",
         caption = "Dashed line: elbow threshold, shown only where supported (see thresholds_elbow_hinge_bootstrap.csv)") + theme_pub()
  save_fig(p, SUB, "volume_outcome_spline_curves", 10, 4.5)
}
if (nrow(KMT)) {
  p <- ggplot(KMT[n_risk >= KM_MIN_RISK], aes(time, surv, colour = tertile)) + geom_step(linewidth = .7) + facet_wrap(~ group) +
    scale_colour_manual(values = c("#B5DAC6", "#5FAE88", "#1B5E4B"), name = "Centre volume") +
    scale_y_continuous(labels = scales::percent) + labs(x = "Years after surgery", y = "Survival") + theme_pub()
  save_fig(p, SUB, "survival_by_volume_tertile", 9, 4.5)
}
# ---- Summary in the console and in results/volume/overzicht_volume.txt --------------------------------
OUTD <- out_dir(SUB)
show <- function(title, f, cols = NULL) {
  x <- fread(file.path(OUTD, f)); if (!is.null(cols)) x <- x[, intersect(cols, names(x)), with = FALSE]
  num <- names(x)[vapply(x, is.numeric, logical(1))]
  x[, (num) := lapply(.SD, function(z) ifelse(abs(z) >= 100, round(z, 1), signif(z, 3))), .SDcols = num]
  cat("\n==== ", title, " ====\n", sep = ""); print(x, row.names = FALSE)
}
options(width = 250)
while (sink.number() > 0) sink()
sink(file.path(OUTD, "overzicht_volume.txt"), split = TRUE)
cat("Volume-outcome, ", P0, "-", P1, " - groups: ", paste(GRPS, collapse = " / "), " (", GROUPS, ") - ", format(Sys.time()), "\n", sep = "")
if (STRICT) { cat("\nSTRIKT COHORT: zonder patienten met CABG of mitralis-, tricuspidalis- of pulmonalisklepchirurgie.\n",
  if (VOL_ISO) "Volume is geteld over dezelfde geisoleerde boogoperaties (zonder CABG/andere klep); de indexoperatie telt mee.\n" else "Volume is geteld over ALLE operaties in de groep.\n", "Sectie 0 toont het volledige cohort.\n==== 0a. Patienten buiten de analyse (2018-", P1, ") ====\n", sep = "")
  print(EXCL, row.names = FALSE) } else cat("\nVOLLEDIG COHORT (ARCH_STRICT=0).\n")
show("0. Groepsindeling (operaties 2018-2024)", "group_definition_counts.csv")
show("1. Volumetertielen (centra)", "tertile_definitions.csv")
cat("\nPRIMAIRE UITKOMST artikel 2: operatieve sterfte (opmort: in het ziekenhuis of binnen 30 dagen; niet te bepalen bij ", N_OPMORT_NA, " patienten).\n",
    "Secundair: eenjaarssterfte (d1y) en failure to rescue (operatieve sterfte na majeure complicatie; majeure complicatie = CVA met of\n",
    "zonder restverschijnselen, gastro-intestinale complicatie of nierfalen). Primaire analyse: continu verband (sectie 3 en 4), volume in dezelfde groep.\n",
    "Knikpunt: cluster-robuuste spline (4), Davies-test (4b) en segmented model (4c). Overige uitkomsten zijn secundair;\n",
    "elbow/hinge (sectie 5) en de vergelijking onder/boven een drempel (sectie 8) zijn verkennend.\n", sep = "")
show("2. Uitkomst per volumetertiel", "outcomes_by_volume_tertile.csv",
     c("group", "outcome", "tertile", "n", "events", "pct", "or_vs_T1", "lower", "upper", "p", "or_per_tertile", "p_trend"))
show("3. Lineair (OR per 10 operaties/jaar)", "linear_models.csv",
     c("group", "outcome", "volume", "n", "events", "vol_median", "or_per_10", "lower", "upper", "p_cr2", "df_satterthwaite", "or_per_10_ri", "ri_p"))
if (file.exists(file.path(OUTD, "leave_one_centre_out.csv")))
  show("3b. Leave-one-centre-out (OR per 10 operaties/jaar, volume in dezelfde groep)", "leave_one_centre_out.csv")
show("4. Spline / niet-lineariteit", "spline_tests.csv",
     c("group", "outcome", "volume", "knots", "knot_values", "p_overall_cr2", "p_nonlinear_cr2", "p_nonlinear_lr", "aic_spline", "aic_linear"))
if (file.exists(file.path(OUTD, "davies_test_breakpoint.csv")))
  show("4b. Davies-test (knikpunt in de volumehelling; patienten als onafhankelijk behandeld)", "davies_test_breakpoint.csv")
if (file.exists(file.path(OUTD, "segmented_model.csv")))
  show("4c. Segmented model: knikpunt (centrum-bootstrap) en OR per 10 onder/boven het knikpunt (CR2, GEGEVEN het geschatte knikpunt: onzekerheid over de locatie zit niet in deze intervallen)", "segmented_model.csv")
show("5. Drempel (elbow + hinge, cluster-bootstrap) en absoluut risicoverschil; VERKENNEND", "thresholds_elbow_hinge_bootstrap.csv",
     c("group", "outcome", "volume", "elbow", "elbow_low", "elbow_high", "curve_net_decrease", "share_reps_net_decrease", "curve_monotone", "share_reps_monotone",
       "low_volume_reference", "std_risk_at_low_reference", "std_risk_at_elbow", "risk_difference_pp", "hinge_threshold", "hinge_low", "hinge_high",
       "hinge_or_per_10_below", "share_reps_hinge_better_than_linear", "p_overall_cr2", "p_nonlinear_cr2", "threshold_supported"))
show("6. Binnen- vs tussen-centrum", "within_between_centre.csv")
show("7. Overleving lange termijn (Cox)", "long_term_survival_cox.csv")
show("8a. Gebruikte drempel X per groep", "threshold_used_for_comparison.csv")
show("8b. Centra < X versus >= X: perfusie, operatie, case-mix, uitkomst", "practice_below_vs_above_threshold.csv",
     c("group", "variable", "below", "above", "p_patient", "difference_mean", "or_high_vs_low", "or_lower", "or_upper", "p_centre_adjusted_cr2"))
sink()
log_msg("Done. Results in ", OUTD)
)-----"
.na_code[["knikpunt_check.R"]] <- r"-----(
# =============================================================================
# knikpunt_check.R  (standalone; run after run_all.R)
# Robustness of the volume breakpoint for operative mortality (in hospital or within 30 days;
# primary outcome of paper 2), in-hospital, 30-day and one-year mortality (to 2023), per group definition,
# operations 2018-2024, volume = centre-year volume in the same group.
#   A. Leave-one-centre-out: breakpoint and slopes below/above with each centre
#      left out in turn.
#   C. (added after review) Parametric bootstrap under the linear null model: tests "linear
#      volume effect, no change in slope", which the permutation test (B) does not; B tests
#      "no volume effect at all". Replicates: ARCH_NULLBOOT (default 500).
#   B. Centre-permutation test of the breakpoint: the volume history of the
#      centres (year by year) is shuffled between centres, which keeps the
#      clustering of patients within centres. Statistic: gain in deviance of the
#      segmented model over the linear model. Number of permutations:
#      ARCH_PERM (default 500).
# Adjustment: age (spline), sex, logit EuroSCORE II, previous cardiac surgery, year.
# Output: results/breakpoint_check_strict/overzicht_knikpunt.txt (results/breakpoint_check/ with ARCH_STRICT=0)
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) setwd(dirname(file.choose()))
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(splines) })
# Strict cohort of paper 2 (decided by the investigators, 6 December 2026): patients who also had coronary artery
# bypass grafting or mitral, tricuspid or pulmonary valve surgery are left out of the ANALYSIS. Centre volume is
# still counted over all operations in the group (the experience of a centre). ARCH_STRICT=0 gives the full cohort.
STRICT <- !identical(Sys.getenv("ARCH_STRICT", "1"), "0")
strict_flag <- function(d) {
  miss <- setdiff(c("conc_cabg", "mklepchir", "tklepchir", "pklepchir"), names(d))
  if (length(miss)) stop("Strict cohort: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written. (ARCH_STRICT=0 runs the full cohort.)")
  is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
  is1(d$conc_cabg) | is1(d$mklepchir) | is1(d$tklepchir) | is1(d$pklepchir)
}
VOL_ISO <- STRICT && !identical(Sys.getenv("ARCH_VOL_ALL", "0"), "1")
SUB <- if (VOL_ISO) "breakpoint_check_isolated" else if (STRICT) "breakpoint_check_strict" else "breakpoint_check"; options(width = 220); set.seed(CONFIG$seed)
NPERM <- as.integer(Sys.getenv("ARCH_PERM", "500")); NBOOT <- as.integer(Sys.getenv("ARCH_NULLBOOT", "500"))
P0 <- 2018L; P1 <- max(CONFIG$study_years)
specs <- load_derived("specs.rds"); cohort <- load_derived("cohort.rds")
d0 <- copy(analysis_datasets()[[1]]); d0[, centrum := as.character(centrum)]
# Paper 2 definitions (investigators, 6 December 2026). Operative mortality: death during the index admission or
# within 30 days of surgery. Major complication: stroke with or without residual deficit, gastrointestinal
# complication or renal failure. Failure to rescue: operative mortality among patients with a major complication.
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
d0[, opmort := any1(dzh, d30)]
if (VOL_ISO) cohort <- cohort[!strict_flag(cohort)]          # volume counted over isolated arch operations only
N_ALL <- nrow(d0[year >= 2018]); if (STRICT) d0 <- d0[!strict_flag(d0)]
log_msg(if (STRICT) "Strict cohort" else "Full cohort", ": ", nrow(d0[year >= 2018]), " of ", N_ALL, " patients from 2018 analysed")
rhs <- paste(c("year_c", covar_terms(COVARS_M1, specs)), collapse = " + ")
vars <- unique(c("centrum", all.vars(as.formula(paste("~", rhs)))))
seg <- function(y, X, vol, ks) {
  dev <- vapply(ks, function(k) suppressWarnings(glm.fit(cbind(X, pmin(vol, k), pmax(vol - k, 0)), y, family = binomial()))$deviance, 0)
  i <- which.min(dev); f <- suppressWarnings(glm.fit(cbind(X, pmin(vol, ks[i]), pmax(vol - ks[i], 0)), y, family = binomial()))
  b <- tail(f$coefficients, 2)
  c(psi = ks[i], or_below = exp(10 * b[[1]]), or_above = exp(10 * b[[2]]),
    gain = suppressWarnings(glm.fit(cbind(X, vol), y, family = binomial()))$deviance - dev[i])
}
A <- list(); B <- list(); C <- list()
for (def in names(GROUP_DEFS)) {
  cg <- copy(cohort)[, grp := group_of(cohort, def)][!is.na(grp)]
  vg <- cg[, .(vol = .N), by = .(centrum = as.character(centrum), year, grp)]
  d <- merge(copy(d0)[, grp := group_of(d0, def)], vg, by = c("centrum", "year", "grp"))[year >= P0 & year <= P1]
  for (g in group_labels(def)) for (v in c("opmort", "dzh", "d30", "d1y")) {
    x <- d[grp == g & !is.na(get(v)) & year <= (if (v == "d1y") min(CONFIG$d1y_last_year, P1) else P1)]; x <- x[complete.cases(x[, ..vars])]
    if (sum(x[[v]] == 1) < 30) next
    log_msg(def, " / ", g, " / ", v)
    X <- model.matrix(as.formula(paste("~", rhs)), x); y <- x[[v]]; vol <- x$vol
    ks <- unique(as.numeric(quantile(vol, seq(.10, .90, by = .02))))
    s0 <- seg(y, X, vol, ks); cen <- sort(unique(x$centrum))
    lo <- t(vapply(cen, function(cn) { r <- x$centrum != cn; tryCatch(seg(y[r], X[r, , drop = FALSE], vol[r], ks), error = function(e) rep(NA_real_, 4)) }, numeric(4)))
    A[[length(A) + 1]] <- data.table(definition = def, group = g, outcome = v, n = nrow(x), events = sum(y == 1),
      breakpoint = s0[["psi"]], or_per10_below = s0[["or_below"]], or_per10_above = s0[["or_above"]],
      loco_breakpoint_min = min(lo[, 1], na.rm = TRUE), loco_breakpoint_max = max(lo[, 1], na.rm = TRUE),
      loco_or_below_min = min(lo[, 2], na.rm = TRUE), loco_or_below_max = max(lo[, 2], na.rm = TRUE),
      n_or_below_under_1 = sum(lo[, 2] < 1, na.rm = TRUE), n_fits = sum(!is.na(lo[, 1])))
    # centre permutation: each centre gets the yearly volumes of another centre
    vt <- vg[grp == g & year >= P0 & year <= P1]
    pg <- vapply(seq_len(NPERM), function(i) { map <- setNames(sample(cen), cen)
      vp <- vt[.(map[x$centrum], x$year), vol, on = c("centrum", "year")]
      if (anyNA(vp)) vp[is.na(vp)] <- 0
      kp <- unique(as.numeric(quantile(vp, seq(.10, .90, by = .02)))); if (length(kp) < 5) return(NA_real_)
      tryCatch(seg(y, X, vp, kp)[["gain"]], error = function(e) NA_real_) }, 0)
    B[[length(B) + 1]] <- data.table(definition = def, group = g, outcome = v, deviance_gain_vs_linear = s0[["gain"]],
      permutations = sum(!is.na(pg)), p_permutation = (1 + sum(pg >= s0[["gain"]], na.rm = TRUE)) / (1 + sum(!is.na(pg))))
    # C. Parametric bootstrap under the LINEAR null model (a linear volume effect, no change in slope), with the
    # centre structure kept: outcomes are simulated from the fitted linear model with a random centre intercept
    # (new centre effects drawn in every replicate), and the best breakpoint is searched again in every replicate.
    C[[length(C) + 1]] <- tryCatch({
      x[, vol_lin := vol]
      m0 <- lme4::glmer(as.formula(paste(v, "~ vol_lin +", rhs, "+ (1 | centrum)")), x, binomial,
                        control = lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
      ys <- simulate(m0, nsim = NBOOT, re.form = NA)
      bg <- vapply(seq_len(NBOOT), function(i) tryCatch(seg(as.numeric(ys[[i]]), X, vol, ks)[["gain"]], error = function(e) NA_real_), 0)
      # Sensitivity: the same test with the centre IGNORED (ordinary logistic model as null; patients independent)
      m00 <- glm(as.formula(paste(v, "~ vol_lin +", rhs)), binomial, x); ys0 <- simulate(m00, nsim = NBOOT)
      bg0 <- vapply(seq_len(NBOOT), function(i) tryCatch(seg(as.numeric(ys0[[i]]), X, vol, ks)[["gain"]], error = function(e) NA_real_), 0)
      data.table(definition = def, group = g, outcome = v, deviance_gain_vs_linear = s0[["gain"]],
        or_per10_linear_null = exp(10 * lme4::fixef(m0)[["vol_lin"]]), sd_centre_intercept = sqrt(as.numeric(lme4::VarCorr(m0)$centrum)),
        replicates = sum(!is.na(bg)), gain_p95_under_null = as.numeric(quantile(bg, .95, na.rm = TRUE)),
        p_bootstrap_linear_null = (1 + sum(bg >= s0[["gain"]], na.rm = TRUE)) / (1 + sum(!is.na(bg))),
        p_bootstrap_centre_ignored = (1 + sum(bg0 >= s0[["gain"]], na.rm = TRUE)) / (1 + sum(!is.na(bg0))))
    }, error = function(e) { log_msg("  bootstrap skipped: ", conditionMessage(e)); NULL })
  }
}
A <- rbindlist(A); B <- rbindlist(B); C <- rbindlist(C)
write_out(A, SUB, "A_leave_one_centre_out"); write_out(B, SUB, "B_centre_permutation"); write_out(C, SUB, "C_bootstrap_linear_null")
f3 <- function(x) { x <- copy(x); num <- names(x)[vapply(x, is.double, logical(1))]; x[, (num) := lapply(.SD, signif, 3), .SDcols = num][] }
out <- c(sprintf("Breakpoint check, early mortality, %d-%d - %s", P0, P1, format(Sys.time(), "%Y-%m-%d %H:%M")),
  if (STRICT) sprintf("STRIKT COHORT: zonder CABG en zonder mitralis-, tricuspidalis- of pulmonalisklepchirurgie (%d van %d patienten vanaf 2018). %s", nrow(d0[year >= 2018]), N_ALL, if (VOL_ISO) "Volume geteld over dezelfde geisoleerde boogoperaties." else "Volume geteld over alle operaties.") else "VOLLEDIG COHORT (ARCH_STRICT=0).", "",
  "==== A. Knikpunt en hellingen met telkens een centrum weggelaten ====", capture.output(print(f3(A), row.names = FALSE)), "",
  "==== B. Permutatietoets op centrumniveau (nulhypothese: GEEN volume-effect; volumegeschiedenis tussen centra verwisseld) ====",
  capture.output(print(f3(B), row.names = FALSE)), "",
  "==== C. Bootstrap onder het LINEAIRE nulmodel (nulhypothese: lineair volume-effect, geen verandering in helling); random intercept per centrum ====",
  "(p_bootstrap_linear_null = hoofdtoets, met centrum; p_bootstrap_centre_ignored = gevoeligheidsanalyse ZONDER rekening te houden met centrum)",
  if (nrow(C)) capture.output(print(f3(C), row.names = FALSE)) else "(geen resultaten)")
writeLines(out, file.path(out_dir(SUB), "overzicht_knikpunt.txt")); cat(out, sep = "\n"); cat("\nKLAAR\n")
)-----"
.na_code[["artikel2_extra.R"]] <- r"-----(
# =============================================================================
# artikel2_extra.R  (standalone; run after run_all.R)   Paper 2, additional analyses.
# Cohort and definitions as in the main analysis of paper 2: isolated arch operations
# (without concomitant CABG or mitral, tricuspid or pulmonary valve surgery), groups
# by definition D1 (acute = emergency/salvage urgency or dissection code; non-acute =
# rest), centre volume counted over the same isolated arch operations.
# Outcomes: operative mortality (in hospital or within 30 days), in-hospital, 30-day
# and one-year mortality (one-year: operations up to 2023).
#   1. Period 2013-2024 next to 2018-2024 (sensitivity): OR per 10 operations/year
#      with three kinds of uncertainty - CR2 by centre (main), random centre intercept,
#      and centre ignored - plus non-linearity (spline) and the segmented model.
#      Note: before 2018 the dissection code was rarely recorded, so in 2013-2017 some
#      acute dissections with non-emergency urgency sit in the non-acute group.
#   2. Does the NON-ACUTE volume of a centre predict the outcome of its ACUTE patients?
#      Exposure: non-acute operations in the same centre and year; alone, and together
#      with the acute volume. Also the mean annual non-acute volume of the centre.
#   3. Absolute risks: case-mix standardised mortality at 5, 10, 15, 20, 25 and 30
#      operations per year (3-knot spline; only volumes inside the observed 5th-95th
#      percentile), with 95% intervals from a bootstrap of centres (ARCH_ABS_BOOT, 300).
# Adjustment: age (spline), sex, logit EuroSCORE II, previous cardiac surgery, year.
# Exploratory; no adjustment for multiple testing. Output: results/complete_case/volume_extra/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_extra"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_extra")
B_ABS <- as.integer(Sys.getenv("ARCH_ABS_BOOT", "300"))
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_extra: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
iso <- function(d) !(is1(d$conc_cabg) | is1(d$mklepchir) | is1(d$tklepchir) | is1(d$pklepchir))
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
N_ALL <- nrow(d0); d0 <- d0[iso(d0)]; cohort <- cohort[iso(cohort)]
log_msg("Isolated arch operations: ", nrow(d0), " of ", N_ALL, " patients analysed")
d0[, `:=`(grp = group_of(d0, "D1"), centrum = as.character(centrum), opmort = any1(dzh, d30))]
cohort[, `:=`(grp = group_of(cohort, "D1"), centrum = as.character(centrum))]
GR <- group_labels("D1"); ACU <- "Acute"; NON <- setdiff(GR, ACU)
vg <- dcast(cohort[!is.na(grp), .N, by = .(centrum, year, grp)], centrum + year ~ grp, value.var = "N", fill = 0)
setnames(vg, c(ACU, NON), c("vol_acute", "vol_nonacute"))
d0 <- merge(d0[!is.na(grp)], vg, by = c("centrum", "year"), all.x = TRUE)
d0[, vol_own := fifelse(grp == ACU, vol_acute, vol_nonacute)]
OUTS <- c(opmort = "Operative mortality", dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality")
rhs <- paste(c("year_c", covar_terms(COVARS_M1, specs)), collapse = " + ")
end_of <- function(v) if (v == "d1y") min(CONFIG$d1y_last_year, P1) else P1
mdata <- function(g, v, p0) { d <- d0[grp == g & year >= p0 & year <= end_of(v) & !is.na(get(v))]
  d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum"), with = FALSE])] }
cr2 <- function(m, d, term) tryCatch({ r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite"); r <- r[r$Coef == term, ]
  tq <- qt(.975, r$df_Satt); c(exp(r$beta), exp(r$beta - tq * r$SE), exp(r$beta + tq * r$SE), r$p_Satt, r$df_Satt) }, error = function(e) rep(NA_real_, 5))
ci <- function(x) if (is.na(x[1])) "-" else sprintf("%.2f (%.2f-%.2f)", x[1], x[2], x[3])
ri <- function(f, d, term) tryCatch({ m <- fit_mixed(f, d, binomial()); e <- summary(m$fit)$coefficients[term, ]
  c(exp(e[1]), exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2]), e[4]) }, error = function(e) rep(NA_real_, 4))
naive <- function(m, term) { e <- summary(m)$coefficients[term, ]; c(exp(e[1]), exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2]), e[4]) }
rcs_basis <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("vs", seq_len(ncol(m))); m }
seg <- function(y, X, vol, ks) { dev <- vapply(ks, function(k) suppressWarnings(glm.fit(cbind(X, pmin(vol, k), pmax(vol - k, 0)), y, family = binomial()))$deviance, 0)
  i <- which.min(dev); c(psi = ks[i], dev = dev[i]) }

# ---- 1. Period 2013-2024 next to 2018-2024 --------------------------------------------------------
S1 <- list(); S1b <- list()
for (p0 in c(2018L, PMIN)) for (g in GR) for (v in names(OUTS)) {
  d <- mdata(g, v, p0); ev <- sum(d[[v]] == 1); if (ev < 20) next
  log_msg("1. ", p0, " / ", g, " / ", v)
  d[, vol10 := vol_own / 10]; f <- as.formula(paste(v, "~ vol10 +", rhs)); m <- glm(f, binomial, d)
  a <- cr2(m, d, "vol10"); r <- ri(as.formula(paste(v, "~ vol10 +", rhs, "+ (1 | centrum)")), d, "vol10"); nv <- naive(m, "vol10")
  S1[[length(S1) + 1]] <- data.table(period = sprintf("%d-%d", p0, end_of(v)), group = g, outcome = OUTS[[v]], n = nrow(d), events = ev,
    or_per_10_cr2 = ci(a), p_cr2 = signif(a[4], 3), df = round(a[5], 1), or_random_intercept = ci(r), p_ri = signif(r[4], 3),
    or_centre_ignored = ci(nv), p_centre_ignored = signif(nv[4], 3))
  kn <- unique(as.numeric(quantile(d$vol_own, c(.10, .50, .90)))); p_nl <- NA_real_
  if (length(kn) == 3) { B <- rcs_basis(d$vol_own, kn); d[, (colnames(B)) := as.data.table(B)]
    ms <- glm(as.formula(paste(v, "~", paste(colnames(B), collapse = " + "), "+", rhs)), binomial, d)
    p_nl <- tryCatch(clubSandwich::Wald_test(ms, constraints = clubSandwich::constrain_zero(colnames(B)[-1]),
                     vcov = clubSandwich::vcovCR(ms, cluster = d$centrum, type = "CR2"), test = "HTZ")$p_val, error = function(e) NA_real_) }
  if (ev < 30) next
  X <- model.matrix(as.formula(paste("~", rhs)), d); y <- d[[v]]; vol <- d$vol_own
  ks <- unique(as.numeric(quantile(vol, seq(.10, .90, by = .02)))); if (length(ks) < 5) next
  s0 <- seg(y, X, vol, ks); dev_lin <- suppressWarnings(glm.fit(cbind(X, vol), y, family = binomial()))$deviance
  d[, `:=`(v_below = pmin(vol, s0[["psi"]]) / 10, v_above = pmax(vol - s0[["psi"]], 0) / 10)]
  m2 <- glm(as.formula(paste(v, "~ v_below + v_above +", rhs)), binomial, d)
  S1b[[length(S1b) + 1]] <- data.table(period = sprintf("%d-%d", p0, end_of(v)), group = g, outcome = OUTS[[v]], n = nrow(d), events = ev,
    p_nonlinear_spline = signif(p_nl, 3), breakpoint = round(s0[["psi"]], 1), or_per_10_below = ci(cr2(m2, d, "v_below")), or_per_10_above = ci(cr2(m2, d, "v_above")),
    deviance_gain_vs_linear = round(dev_lin - s0[["dev"]], 2), patients_below = sum(vol < s0[["psi"]]), events_below = sum(y[vol < s0[["psi"]]] == 1))
}
S1 <- rbindlist(S1); S1b <- rbindlist(S1b)

# ---- 2. Non-acute volume as predictor of the outcome of acute patients ------------------------------------
cmn <- d0[, .(x = 1), by = .(centrum)][, x := NULL]
S2 <- list()
for (p0 in c(2018L, PMIN)) { vm <- vg[year >= p0 & year <= P1, .(nonacute_mean = sum(vol_nonacute) / (P1 - p0 + 1)), by = centrum]
  for (v in names(OUTS)) {
    d <- merge(mdata(ACU, v, p0), vm, by = "centrum", all.x = TRUE); ev <- sum(d[[v]] == 1); if (ev < 20) next
    log_msg("2. ", p0, " / ", v)
    d[, `:=`(non10 = vol_nonacute / 10, acu10 = vol_acute / 10, nonm10 = nonacute_mean / 10)]
    row <- data.table(period = sprintf("%d-%d", p0, end_of(v)), outcome = OUTS[[v]], n = nrow(d), events = ev, correlation_acute_nonacute_volume = round(cor(d$vol_acute, d$vol_nonacute), 2))
    for (mod in list(c("Non-acute volume in the same year", "non10", "non10"), c("Non-acute volume, adjusted for acute volume", "non10", "non10 + acu10"),
                     c("Acute volume, adjusted for non-acute volume", "acu10", "non10 + acu10"), c("Mean annual non-acute volume of the centre", "nonm10", "nonm10"))) {
      f <- as.formula(paste(v, "~", mod[3], "+", rhs)); m <- glm(f, binomial, d); a <- cr2(m, d, mod[2])
      r <- ri(as.formula(paste(v, "~", mod[3], "+", rhs, "+ (1 | centrum)")), d, mod[2])
      S2[[length(S2) + 1]] <- cbind(row, exposure = mod[1], or_per_10_cr2 = ci(a), p_cr2 = signif(a[4], 3), df = round(a[5], 1), or_random_intercept = ci(r), p_ri = signif(r[4], 3)) }
  } }
S2 <- rbindlist(S2)

# ---- 3. Absolute risks: standardised mortality at fixed volumes, 2018-2024 ----------------------------------
VOLS <- c(5, 10, 15, 20, 25, 30); S3 <- list()
std_risk <- function(d, v, kn, at) { B <- rcs_basis(d$vol_own, kn); d <- copy(d)[, (colnames(B)) := as.data.table(B)]
  m <- suppressWarnings(glm(as.formula(paste(v, "~", paste(colnames(B), collapse = " + "), "+", rhs)), binomial, d))
  vapply(at, function(a) { nd <- copy(d); Bn <- rcs_basis(rep(a, nrow(nd)), kn); nd[, (colnames(Bn)) := as.data.table(Bn)]; mean(predict(m, nd, type = "response")) }, 0) }
for (g in GR) for (v in names(OUTS)) {
  d <- mdata(g, v, 2018L); ev <- sum(d[[v]] == 1); if (ev < 30) next
  kn <- unique(as.numeric(quantile(d$vol_own, c(.10, .50, .90)))); if (length(kn) < 3) next
  at <- VOLS[VOLS >= quantile(d$vol_own, .05) & VOLS <= quantile(d$vol_own, .95)]; if (!length(at)) next
  log_msg("3. ", g, " / ", v, " (", B_ABS, " bootstrap replicates)")
  est <- std_risk(d, v, kn, at); idx <- split(seq_len(nrow(d)), d$centrum)
  bs <- t(vapply(seq_len(B_ABS), function(i) { rows <- unlist(idx[sample(names(idx), length(idx), replace = TRUE)], use.names = FALSE)
    tryCatch(c(std_risk(d[rows], v, kn, at), NA)[seq_along(at)], error = function(e) rep(NA_real_, length(at))) }, numeric(length(at))))
  if (length(at) == 1) bs <- matrix(bs, ncol = 1)
  ref <- which.max(at); dif <- bs - bs[, ref]
  S3[[length(S3) + 1]] <- data.table(group = g, outcome = OUTS[[v]], n = nrow(d), events = ev, crude_pct = round(100 * ev / nrow(d), 1), volume_per_year = at,
    standardised_risk_pct = sprintf("%.1f (%.1f-%.1f)", 100 * est, 100 * apply(bs, 2, quantile, .025, na.rm = TRUE), 100 * apply(bs, 2, quantile, .975, na.rm = TRUE)),
    difference_vs_highest_volume_pp = sprintf("%+.1f (%+.1f to %+.1f)", 100 * (est - est[ref]), 100 * apply(dif, 2, quantile, .025, na.rm = TRUE), 100 * apply(dif, 2, quantile, .975, na.rm = TRUE)),
    replicates_ok = sum(!is.na(bs[, 1])))
}
S3 <- rbindlist(S3)

write_out(S1, SUB, "1_linear_by_period"); write_out(S1b, SUB, "1b_shape_by_period"); write_out(S2, SUB, "2_nonacute_volume_acute_outcome"); write_out(S3, SUB, "3_absolute_risks")
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen rijen)" else capture.output(print(x, nrows = 500, row.names = FALSE))
out <- c(sprintf("Paper 2, additional analyses (isolated arch operations, definition D1) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  sprintf("Geanalyseerd: %d van %d patienten (zonder CABG of mitralis-, tricuspidalis- of pulmonalisklepchirurgie); volume over dezelfde operaties.", nrow(d0), N_ALL), "",
  "==== 1. Lineair, 2018-2024 naast 2013-2024: OR per 10 operaties/jaar; CR2 (hoofd), random intercept, centrum genegeerd ====", pr(S1), "",
  "==== 1b. Vorm: niet-lineariteit en segmented model per periode (intervallen GEGEVEN het knikpunt) ====", pr(S1b), "",
  "==== 2. Voorspelt het NIET-ACUTE volume van een centrum de uitkomst van zijn ACUTE patienten? ====", pr(S2), "",
  "==== 3. Absolute risico's: gestandaardiseerde sterfte (%) bij vaste volumes, 2018-2024; 95%-interval uit centrum-bootstrap ====",
  "(verschil = procentpunten ten opzichte van het hoogste getoonde volume)", pr(S3), "",
  "Let op: voor 2018 is de dissectiecode zelden geregistreerd; in 2013-2017 zitten daardoor acute dissecties met niet-spoed-urgentie in de niet-acute groep.")
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_extra.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
)-----"

# ---- write the scripts into the project folder --------------------------------------------
.na_backup <- paste0("oude_scripts_", format(Sys.time(), "%Y%m%d_%H%M"))
for (.f in names(.na_code)) {
  .new <- strsplit(sub("^\n", "", .na_code[[.f]]), "\n", fixed = TRUE)[[1]]
  if (file.exists(.f) && !identical(readLines(.f, warn = FALSE), .new)) {
    dir.create(.na_backup, showWarnings = FALSE); file.copy(.f, file.path(.na_backup, .f))
    cat("  oude versie bewaard:", file.path(.na_backup, .f), "\n")
  }
  writeLines(.new, .f)
}
# ---- run ---------------------------------------------------------------------------------------
.na_jobs <- data.frame(script = c("volume.R", "knikpunt_check.R", "artikel2_extra.R", if (!.na_snel) c("volume.R", "volume.R")),
                       def = c("D1", "D1", "D1", if (!.na_snel) c("D2", "D3")), stringsAsFactors = FALSE)
dir.create(file.path("results", "logs"), recursive = TRUE, showWarnings = FALSE)
.na_md5 <- unname(tools::md5sum(file.path("data", "derived", "cohort.rds")))
.na_st <- character(nrow(.na_jobs)); .na_min <- numeric(nrow(.na_jobs))
for (.i in seq_len(nrow(.na_jobs))) {
  .s <- .na_jobs$script[.i]; .d <- .na_jobs$def[.i]; .tag <- paste0(sub("\\.R$", "", .s), "_", .d)
  .done <- file.path("results", "logs", paste0("strikt_done_", .tag, ".txt")); .lg <- file.path("results", "logs", paste0("strikt_", .tag, ".log"))
  .key <- paste(.na_md5, unname(tools::md5sum(.s)))
  cat("\n(", .i, "/", nrow(.na_jobs), ") ", .s, " [", .d, "] ... ", sep = ""); flush.console()
  if (!.na_fresh && file.exists(.done) && identical(readLines(.done, warn = FALSE)[1], .key)) { .na_st[.i] <- "ok (was al klaar)"; cat(.na_st[.i], "\n"); next }
  Sys.setenv(ARCH_GROUPDEF = .d); .t <- Sys.time()
  .rc <- system2(file.path(R.home("bin"), "Rscript"), shQuote(.s), stdout = .lg, stderr = .lg)
  .na_min[.i] <- round(as.numeric(difftime(Sys.time(), .t, units = "mins")), 1)
  .na_st[.i] <- if (.rc == 0) "ok" else paste0("FAILED (exit ", .rc, ")")
  if (.rc == 0) writeLines(.key, .done)
  cat(.na_st[.i], " (", .na_min[.i], " min)\n", sep = "")
  if (.rc != 0) cat(tail(readLines(.lg, warn = FALSE), 8), sep = "\n")
}
# ---- collect the overviews -----------------------------------------------------------------------
.na_pat <- "(volume_extra|breakpoint_check_isolated|volume_isolated_D[123])[/\\\\]overzicht.*\\.txt$"
.na_all <- list.files("results", pattern = "^overzicht.*\\.txt$", recursive = TRUE, full.names = TRUE)
.na_all <- sort(.na_all[grepl(.na_pat, .na_all)])
.na_out <- "artikel2_strikt_resultaten.txt"
# ---- short summary (definition D1, volume = operations in the same group per centre per year) ---------
.na_sum <- tryCatch({
  suppressMessages(library(data.table)); .ow <- options(width = 200); rd <- function(...) { f <- file.path(...); if (file.exists(f)) fread(f) else NULL }
  vd <- file.path("results", "complete_case", "volume_isolated_D1"); bd <- file.path("results", "breakpoint_check_isolated")
  lab <- c(opmort = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", ftr = "Failure to rescue")
  VOL <- "Centre-year volume, same group"; f2 <- function(a, b, c) ifelse(is.na(a), "-", sprintf("%.2f (%.2f-%.2f)", a, b, c)); fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
  ord <- function(x) x[order(match(group, c("Acute", "Non-acute", "Elective")), match(outcome, names(lab)))]
  pr <- function(x) if (is.null(x) || !nrow(x)) "(nog niet beschikbaar)" else capture.output(print(x, nrows = 200, row.names = FALSE, class = FALSE))
  ex <- rd(vd, "strict_cohort_exclusions.csv"); li <- rd(vd, "linear_models.csv"); sp <- rd(vd, "spline_tests.csv"); sg <- rd(vd, "segmented_model.csv"); bc <- rd(bd, "C_bootstrap_linear_null.csv")
  t1 <- if (!is.null(ex)) ex[, .(Groep = group, Patienten = patients, `Buiten analyse` = left_out, `%` = pct_left_out, Geanalyseerd = analysed)]
  t2 <- if (!is.null(li)) ord(li[volume == VOL & outcome %in% names(lab)])[, .(Groep = group, Uitkomst = lab[outcome], n, Overl. = events,
          `%` = sprintf("%.1f", 100 * events / n), `OR per 10 (hoofd)` = f2(or_per_10, lower, upper), P = fp(p_cr2),
          `Random intercept` = f2(or_per_10_ri, ri_lower, ri_upper), `P ` = fp(ri_p), `Zonder centrum` = f2(or_per_10, naive_lower, naive_upper), `P  ` = fp(p_naive_centre_ignored))]
  t3 <- if (!is.null(sg)) { x <- sg[volume == VOL & outcome %in% names(lab)]
    if (!is.null(sp)) x <- merge(x, sp[volume == VOL & knots == 3, .(group, outcome, p_nl = p_nonlinear_cr2)], by = c("group", "outcome"), all.x = TRUE) else x[, p_nl := NA_real_]
    if (!is.null(bc)) x <- merge(x, bc[definition == "D1", .(group, outcome, pb = p_bootstrap_linear_null, pb0 = p_bootstrap_centre_ignored)], by = c("group", "outcome"), all.x = TRUE) else x[, `:=`(pb = NA_real_, pb0 = NA_real_)]
    ord(x)[, .(Groep = group, Uitkomst = lab[outcome], `Niet-lin. P` = fp(p_nl), `Knikpunt` = sprintf("%.0f (%.0f-%.0f)", breakpoint, bp_low, bp_high),
               `OR/10 onder knik` = f2(or_per_10_below, below_lower, below_upper), `OR/10 boven knik` = f2(or_per_10_above, above_lower, above_upper),
               `Knik P` = fp(pb), `Knik P zonder centrum` = fp(pb0), `Davies P` = fp(p_davies))] }
  c(strrep("=", 110), "SAMENVATTING ARTIKEL 2 - volume en uitkomst, 2018-2024", strrep("=", 110),
    "Cohort: geisoleerde boogoperaties (zonder CABG of mitralis-, tricuspidalis- of pulmonalisklepchirurgie).",
    "Groepen: definitie D1 (acuut = spoed/redding of dissectiecode; niet-acuut = de rest).",
    "Volume: aantal van deze operaties in dezelfde groep, per centrum per jaar. OR per 10 = per 10 operaties per jaar meer.",
    "Gecorrigeerd voor leeftijd, geslacht, EuroSCORE II, eerdere hartoperatie en jaar. Eenjaarssterfte: operaties t/m 2023.", "",
    "---- 1. Cohort ----", pr(t1), "",
    "---- 2. Rechtlijnig verband: wordt de sterfte lager bij meer volume? (OR onder 1 = lagere sterfte) ----",
    "     Hoofdanalyse = rekening gehouden met de centra (CR2). Daarnaast: random intercept per centrum, en centrum genegeerd.", pr(t2), "",
    "---- 3. Vorm van het verband: is er een knik? ----",
    "     Knik P = hoofdtoets (rekening gehouden met centrum). Operatieve sterfte = in het ziekenhuis of binnen 30 dagen.",
    "     Knikpunt met 95%-interval; de intervallen van de OR gelden gegeven het geschatte knikpunt.", pr(t3), "",
    "Meer detail (2013-2024, niet-acuut volume als voorspeller voor acuut, absolute risico's) staat in het eerste overzicht hieronder.", "", "")
}, error = function(e) c("SAMENVATTING niet gemaakt: ", conditionMessage(e), ""))
writeLines(c(paste("Artikel 2, strikt cohort -", format(Sys.time(), "%Y-%m-%d %H:%M")), "", .na_sum,
             capture.output(print(cbind(.na_jobs, status = .na_st, minuten = .na_min), row.names = FALSE)), "",
             unlist(lapply(.na_all, function(f) c(strrep("#", 110), paste("#", f), strrep("#", 110), readLines(f, warn = FALSE), "", "")))), .na_out)
cat("\n============ KLAAR ============\n"); print(cbind(.na_jobs, status = .na_st, minuten = .na_min), row.names = FALSE)
cat("\nAlle overzichten samen in:", normalizePath(.na_out), "\n")
if (interactive()) try(file.show(.na_out), silent = TRUE)
