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
