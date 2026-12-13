# =============================================================================
# artikel2_periode.R  (standalone; run after run_all.R)   Paper 2, volume by calendar period.
# Cohort as in the main analysis of paper 2 (isolated arch operations, groups D1, centre
# volume over the same isolated operations).
#   1. Interaction volume x calendar period: OR per 10 operations per year in each period
#      and the test of the interaction (CR2 by centre); 2018-2024 in two periods
#      (2018-2020, 2021-2024) and 2013-2024 in three (2013-2016, 2017-2020, 2021-2024);
#      also volume x calendar year (continuous).
#   2. Non-acute: slope below the breakpoint by period (breakpoint of the whole period).
#   3. Fixed volume limits with the volume of the PREVIOUS year as exposure.
# Adjustment: age (spline), sex, logit EuroSCORE II, previous cardiac surgery, year.
# No bootstrap. Output: results/complete_case/volume_period/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_period"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_periode")
B_ABS <- as.integer(Sys.getenv("ARCH_ABS_BOOT", "300"))
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_periode: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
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

fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
MAIN <- c(d30 = "30-day mortality", dzh = "In-hospital mortality", d1y = "One-year mortality", ftr_d30 = "Failure to rescue, 30 days")
wald <- function(m, d, terms) tryCatch(clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(terms), vcov = clubSandwich::vcovCR(m, cluster = d$centrum, type = "CR2"), test = "HTZ")$p_val, error = function(e) NA_real_)
vp <- copy(vg)[, year := year + 1L]; setnames(vp, c("vol_acute", "vol_nonacute"), c("prev_acute", "prev_nonacute"))
d0 <- merge(d0, vp, by = c("centrum", "year"), all.x = TRUE); d0[, vol_prev := fifelse(grp == ACU, prev_acute, prev_nonacute)]; d0[is.na(vol_prev), vol_prev := 0]
T1 <- list(); T2 <- list(); T3 <- list()
for (p0 in c(2018L, PMIN)) for (g in GR) for (v in names(MAIN)) { rhs <- if (startsWith(v, "ftr")) paste(rhs0, "+ n_compl") else rhs0
  d <- mdata(g, v, p0); ev <- sum(d[[v]] == 1); if (ev < 30) next
  d[, vol10 := vol_own / 10]
  d[, per := if (p0 == 2018L) cut(year, c(2017, 2020, 2024), c("2018-2020", "2021-2024")) else cut(year, c(2012, 2016, 2020, 2024), c("2013-2016", "2017-2020", "2021-2024"))]; d[, per := droplevels(per)]
  if (nlevels(d$per) < 2) next
  # ---- 1. volume by period: one slope per period (nested), and the interaction test ----
  m1 <- glm(as.formula(paste(v, "~ per + per:vol10 +", rhs)), binomial, d); m2 <- glm(as.formula(paste(v, "~ per * vol10 +", rhs)), binomial, d)
  it <- grep("^per.*:vol10$", names(coef(m2)), value = TRUE); p_int <- wald(m2, d, it)
  m3 <- glm(as.formula(paste(v, "~ vol10 * year_c +", rhs)), binomial, d); a3 <- cr2(m3, d, "vol10:year_c")
  for (l in levels(d$per)) { a <- cr2(m1, d, paste0("per", l, ":vol10")); x <- d[per == l]
    T1[[length(T1) + 1]] <- data.table(Analyse = sprintf("%d-%d", p0, end_of(v)), Groep = g, Uitkomst = MAIN[[v]], Periode = l, n = nrow(x), Events = sum(x[[v]] == 1),
      `OR per 10 operaties (CR2)` = ci(a), P = fp(a[4]), `P interactie volume x periode` = if (l == levels(d$per)[1]) fp(p_int) else "",
      `Interactie volume x jaar: verhouding van OR per jaar` = if (l == levels(d$per)[1]) ci(a3) else "", `P ` = if (l == levels(d$per)[1]) fp(a3[4]) else "") }
  # ---- 2. slope below the breakpoint by period ----
  if (!startsWith(v, "ftr")) { X <- model.matrix(as.formula(paste("~", rhs)), d); ks <- unique(as.numeric(quantile(d$vol_own, seq(.10, .90, by = .02))))
    if (length(ks) >= 5) { psi <- seg(d[[v]], X, d$vol_own, ks)[["psi"]]; d[, `:=`(v_below = pmin(vol_own, psi), v_above = pmax(vol_own - psi, 0))]
      mb <- glm(as.formula(paste(v, "~ per + per:v_below + v_above +", rhs)), binomial, d); mi <- glm(as.formula(paste(v, "~ per * v_below + v_above +", rhs)), binomial, d)
      p_b <- wald(mi, d, grep("^per.*:v_below$", names(coef(mi)), value = TRUE))
      for (l in levels(d$per)) { x <- d[per == l & vol_own < psi]; okb <- sum(x[[v]] == 1) >= 5
        a <- if (okb) cr2(mb, d, paste0("per", l, ":v_below")) else rep(NA_real_, 5)
        T2[[length(T2) + 1]] <- data.table(Analyse = sprintf("%d-%d", p0, end_of(v)), Groep = g, Uitkomst = MAIN[[v]], Knikpunt = round(psi, 1), Periode = l,
          `Onder knikpunt: n` = nrow(x), Events = sum(x[[v]] == 1), `OR per extra operatie onder het knikpunt (CR2)` = if (is.na(a[1])) "-" else sprintf("%.2f (%.2f-%.2f)", a[1], a[2], a[3]),
          P = fp(a[4]), `P interactie helling x periode` = if (l == levels(d$per)[1]) fp(p_b) else "") } } }
  # ---- 3. fixed limits with previous-year volume ----
  if (p0 == 2018L) for (lim in c(5, 8, 10, 12, 15, 20)) { d[, low := as.integer(vol_prev < lim)]
    nb <- sum(d$low == 1); eb <- sum(d$low == 1 & d[[v]] == 1); na <- sum(d$low == 0); ea <- sum(d$low == 0 & d[[v]] == 1); if (nb < 20 || na < 20) next
    ok <- eb >= 5 && ea >= 5 && uniqueN(d[low == 1, centrum]) >= 2 && uniqueN(d[low == 0, centrum]) >= 2
    f <- as.formula(paste(v, "~ low +", rhs)); m <- if (ok) glm(f, binomial, d) else NULL
    a <- if (ok) cr2(m, d, "low") else rep(NA_real_, 5); r <- if (ok) ri(as.formula(paste(v, "~ low +", rhs, "+ (1 | centrum)")), d, "low") else rep(NA_real_, 4)
    T3[[length(T3) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], `Grens, volume voorgaand jaar` = lim, `Centra onder` = uniqueN(d[low == 1, centrum]),
      `Onder: n/N (%)` = sprintf("%d/%d (%.1f)", eb, nb, 100 * eb / nb), `Vanaf: n/N (%)` = sprintf("%d/%d (%.1f)", ea, na, 100 * ea / na),
      `OR onder versus vanaf (CR2)` = ci(a), P = fp(a[4]), `Random intercept` = ci(r), `P ` = fp(r[4])) } }
T1 <- rbindlist(T1); T2 <- rbindlist(T2); T3 <- rbindlist(T3)
for (n in c("T1", "T2", "T3")) if (nrow(get(n))) write_out(get(n), SUB, paste0("periode_", n))
pr <- function(x) if (!nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 3000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 2: VOLUME EN KALENDERPERIODE (D1, geisoleerde boogoperaties) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "1. VOLUME PER PERIODE EN INTERACTIE VOLUME x PERIODE", pr(T1), "",
  "2. HELLING ONDER HET KNIKPUNT PER PERIODE", pr(T2), "",
  "3. VASTE VOLUMEGRENZEN MET HET VOLUME VAN HET VOORGAANDE JAAR, 2018-2024", pr(T3))
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_periode.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
