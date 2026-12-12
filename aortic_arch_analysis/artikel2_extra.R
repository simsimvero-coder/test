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
d0[, major_p2 := any1(stroke_def, stroke_nodef, renal, gi)]
d0[, n_compl := rowSums(cbind(any1(stroke_def, stroke_nodef), renal, gi) == 1, na.rm = TRUE)]
d0[, `:=`(ftr_dzh = fifelse(major_p2 %in% 1, dzh, NA_integer_), ftr_d30 = fifelse(major_p2 %in% 1, d30, NA_integer_), ftr_d1y = fifelse(major_p2 %in% 1, d1y, NA_integer_))]
OUTS <- c(opmort = "Operative mortality", dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality",
          ftr_dzh = "Failure to rescue, in hospital", ftr_d30 = "Failure to rescue, 30 days", ftr_d1y = "Failure to rescue, one year")
rhs0 <- paste(c("year_c", covar_terms(COVARS_M1, specs)), collapse = " + ")
end_of <- function(v) if (v %in% c("d1y", "ftr_d1y")) min(CONFIG$d1y_last_year, P1) else P1
mdata <- function(g, v, p0) { d <- d0[grp == g & year >= p0 & year <= end_of(v) & !is.na(get(v))]
  d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum", if (startsWith(v, "ftr")) "n_compl"), with = FALSE])] }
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
  rhs <- if (startsWith(v, "ftr")) paste(rhs0, "+ n_compl") else rhs0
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
  rhs <- if (startsWith(v, "ftr")) paste(rhs0, "+ n_compl") else rhs0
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
  rhs <- if (startsWith(v, "ftr")) paste(rhs0, "+ n_compl") else rhs0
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
out <- c(sprintf("ARTIKEL 2, EXTRA ANALYSES (D1) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "1. OR per 10 operaties per jaar, per periode", pr(S1), "",
  "1b. Knikpunt per periode", pr(S1b), "",
  "2. Niet-acuut volume en uitkomst van acute patienten", pr(S2), "",
  "3. Gestandaardiseerde sterfte (%) bij vaste volumes, 2018-2024", pr(S3))
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_extra.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
