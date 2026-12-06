# =============================================================================
# volume_sens_cohort.R  (standalone; run after run_all.R)   Paper 2, sensitivity.
# The volume-outcome analysis repeated in a stricter cohort: without patients
# who also had coronary artery bypass grafting or mitral, tricuspid or pulmonary
# valve surgery. Aortic valve surgery stays in (part of proximal aortic repair).
# The exposure is NOT changed: centre-year volume in the same group is counted in
# the full cohort, because the experience of a centre does not depend on which
# patients are analysed. Operations 2018-2024 (one-year mortality to 2023).
# For the two groups of each definition (D1 = primary, D2, D3):
#   0. How many patients are left out, and why.
#   1. Linear: OR per 10 operations/year, full versus strict cohort (CR2 by
#      centre with Satterthwaite degrees of freedom; random centre intercept).
#   2. Shape: non-linearity (restricted cubic spline, 3 knots, CR2) and the
#      segmented model (breakpoint by profile likelihood, OR per 10 below and
#      above, given the breakpoint), full versus strict cohort. No bootstrap
#      here: the interval and the test of the breakpoint are in volume.R and
#      knikpunt_check.R for the full cohort only.
# Adjustment as in volume.R: age (spline), sex, logit EuroSCORE II, previous
# cardiac surgery, year. Output: results/complete_case/volume_sens_cohort/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_sens_cohort"; options(width = 230)
log_msg("Start volume_sens_cohort")
P0 <- 2018; P1 <- max(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])
VALVES <- c(mklepchir = "mitral valve surgery", tklepchir = "tricuspid valve surgery", pklepchir = "pulmonary valve surgery")
miss <- setdiff(c(names(VALVES), "conc_cabg"), names(d0))
if (length(miss)) stop("volume_sens_cohort: variable(s) not in the data: ", paste(miss, collapse = ", "),
                       ". The strict cohort cannot be made without them; nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(x_cabg = is1(conc_cabg), x_mitral = is1(mklepchir), x_tricuspid = is1(tklepchir), x_pulmonary = is1(pklepchir))]
d0[, x_any := x_cabg | x_mitral | x_tricuspid | x_pulmonary]
d0[, x_unknown := is.na(conc_cabg) | is.na(mklepchir) | is.na(tklepchir) | is.na(pklepchir) |
     (suppressWarnings(as.numeric(as.character(mklepchir))) %in% -1) | (suppressWarnings(as.numeric(as.character(tklepchir))) %in% -1) |
     (suppressWarnings(as.numeric(as.character(pklepchir))) %in% -1)]
d0[, centrum_chr := as.character(centrum)]
rhs <- paste(c("year_c", covar_terms(COVARS_M1, specs)), collapse = " + ")
OUTS <- c(d1y = "One-year mortality", dzh = "In-hospital mortality", d30 = "30-day mortality", ftr = "Failure to rescue")
d0[, ftr := fifelse(major_compl %in% 1, dzh, NA_integer_)]
rhs_for <- function(v) if (v == "ftr") paste(rhs, "+ n_compl") else rhs
end_of <- function(v) if (v == "d1y") min(CONFIG$d1y_last_year, P1) else P1
cr2_term <- function(m, d, term) tryCatch({
  r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite"); r <- r[r$Coef == term, ]; tq <- qt(.975, r$df_Satt)
  data.table(or = exp(r$beta), lower = exp(r$beta - tq * r$SE), upper = exp(r$beta + tq * r$SE), p = r$p_Satt, df = r$df_Satt) },
  error = function(e) data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, df = NA_real_))
ci <- function(r) if (is.na(r$or)) "-" else sprintf("%.2f (%.2f-%.2f)", r$or, r$lower, r$upper)
rcs_basis <- function(x, knots) {
  k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 -
         pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("vs", seq_len(ncol(m))); m
}
seg_profile <- function(y, X, vol, ks) {
  dev <- vapply(ks, function(k) suppressWarnings(glm.fit(cbind(X, pmin(vol, k), pmax(vol - k, 0)), y, family = binomial()))$deviance, 0)
  i <- which.min(dev); c(psi = ks[i], dev = dev[i])
}

S0 <- list(); S1 <- list(); S2 <- list()
for (def in names(GROUP_DEFS)) {
  dd <- copy(d0)[, grp := group_of(d0, def)]
  vg <- dd[!is.na(grp), .(vol_group = .N), by = .(centrum_chr, year, grp)]          # exposure counted in the FULL cohort
  dd <- merge(dd, vg, by = c("centrum_chr", "year", "grp"), all.x = TRUE)[year >= P0 & year <= P1 & !is.na(grp)]
  for (gr in group_labels(def)) {
    g <- dd[grp == gr]; lab <- paste(def, gr)
    if (def == "D3" && gr == "Elective") next                                        # same patients as D2 Elective
    if (def == "D2" && gr == "Elective") lab <- "D2/D3 Elective"
    log_msg(lab, ": ", nrow(g), " patients, ", sum(g$x_any), " left out in the strict cohort")
    S0[[lab]] <- data.table(group = lab, patients_2018_2024 = nrow(g), cabg = sum(g$x_cabg), mitral = sum(g$x_mitral), tricuspid = sum(g$x_tricuspid),
                            pulmonary = sum(g$x_pulmonary), left_out_any = sum(g$x_any), pct_left_out = round(100 * mean(g$x_any), 1),
                            strict_cohort = sum(!g$x_any), one_or_more_fields_unknown_kept = sum(g$x_unknown & !g$x_any),
                            in_hospital_deaths_full = sum(g$dzh == 1, na.rm = TRUE), in_hospital_deaths_strict = sum(g[x_any == FALSE]$dzh == 1, na.rm = TRUE))
    for (v in names(OUTS)) for (coh in c("Full cohort", "Strict cohort")) {
      d <- g[year <= end_of(v) & !is.na(get(v)) & !is.na(vol_group)]
      if (coh == "Strict cohort") d <- d[x_any == FALSE]
      d <- d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum", if (v == "ftr") "n_compl"), with = FALSE])]
      ev <- sum(d[[v]] == 1); row <- data.table(group = lab, outcome = OUTS[[v]], cohort = coh, n = nrow(d), events = ev)
      if (ev < 20) { S1[[length(S1) + 1]] <- cbind(row, or_per_10 = "(fewer than 20 events)", p = NA_real_, df = NA_real_, or_per_10_random_intercept = "-", p_ri = NA_real_); next }
      d[, vol10 := vol_group / 10]
      m <- glm(as.formula(paste(v, "~ vol10 +", rhs_for(v))), binomial, d); a <- cr2_term(m, d, "vol10")
      ri <- tryCatch({ f <- fit_mixed(as.formula(paste(v, "~ vol10 +", rhs_for(v), "+ (1 | centrum)")), d, binomial())
        e <- summary(f$fit)$coefficients["vol10", ]; c(sprintf("%.2f (%.2f-%.2f)", exp(e[1]), exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2])), e[4]) },
        error = function(e) c("-", NA))
      S1[[length(S1) + 1]] <- cbind(row, or_per_10 = ci(a), p = signif(a$p, 3), df = round(a$df, 1), or_per_10_random_intercept = ri[1], p_ri = signif(as.numeric(ri[2]), 3))
      if (v == "ftr" || ev < 30) next
      # ---- shape: spline and segmented model ----
      kn <- unique(as.numeric(quantile(d$vol_group, c(.10, .50, .90)))); p_nl <- NA_real_
      if (length(kn) == 3) { B <- rcs_basis(d$vol_group, kn); d[, (colnames(B)) := as.data.table(B)]
        ms <- glm(as.formula(paste(v, "~", paste(colnames(B), collapse = " + "), "+", rhs_for(v))), binomial, d)
        p_nl <- tryCatch(clubSandwich::Wald_test(ms, constraints = clubSandwich::constrain_zero(colnames(B)[-1]),
                         vcov = clubSandwich::vcovCR(ms, cluster = d$centrum, type = "CR2"), test = "HTZ")$p_val, error = function(e) NA_real_) }
      X <- model.matrix(as.formula(paste("~", rhs_for(v))), d); y <- d[[v]]; vol <- d$vol_group
      ks <- unique(as.numeric(quantile(vol, seq(.10, .90, by = .02)))); if (length(ks) < 5) next
      s0 <- seg_profile(y, X, vol, ks); dev_lin <- suppressWarnings(glm.fit(cbind(X, vol), y, family = binomial()))$deviance
      d[, `:=`(v_below = pmin(vol, s0[["psi"]]) / 10, v_above = pmax(vol - s0[["psi"]], 0) / 10)]
      m2 <- glm(as.formula(paste(v, "~ v_below + v_above +", rhs_for(v))), binomial, d)
      S2[[length(S2) + 1]] <- cbind(row, p_nonlinear_spline = signif(p_nl, 3), breakpoint = round(s0[["psi"]], 1),
        or_per_10_below = ci(cr2_term(m2, d, "v_below")), or_per_10_above = ci(cr2_term(m2, d, "v_above")),
        deviance_gain_vs_linear = round(dev_lin - s0[["dev"]], 2), patients_below_breakpoint = sum(vol < s0[["psi"]]), events_below = sum(y[vol < s0[["psi"]]] == 1))
    }
  }
}
S0 <- rbindlist(S0); S1 <- rbindlist(S1, fill = TRUE); S2 <- rbindlist(S2, fill = TRUE)
write_out(S0, SUB, "0_patients_left_out"); write_out(S1, SUB, "1_linear_full_vs_strict"); write_out(S2, SUB, "2_shape_full_vs_strict")
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen rijen)" else capture.output(print(x, nrows = 500, row.names = FALSE))
out <- c(sprintf("Volume-outcome in the strict cohort (without CABG and without mitral, tricuspid or pulmonary valve surgery), %d-%d - %s", P0, P1, format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "==== 0. Hoeveel patienten vallen af, en waarom (een patient kan meer dan een reden hebben) ====", pr(S0), "",
  "==== 1. Lineair: OR per 10 operaties/jaar, volledig versus strikt cohort (CR2; random intercept) ====", pr(S1), "",
  "==== 2. Vorm: niet-lineariteit en segmented model, volledig versus strikt cohort ====",
  "(Intervallen van de OR's gelden GEGEVEN het geschatte knikpunt; geen bootstrap in dit script.)", pr(S2), "",
  "Volume is geteld in het volledige cohort (ongewijzigde blootstelling). Onbekende velden zijn NIET als reden voor uitsluiting gebruikt.")
f_out <- file.path(out_dir(SUB), "overzicht_volume_strikt_cohort.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
