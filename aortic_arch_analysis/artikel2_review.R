# =============================================================================
# artikel2_review.R  (standalone; run after run_all.R)   Paper 2.
# Additional analyses for the review of paper 2. Cohort as in the main analysis (arch
# operations without concomitant CABG or mitral, tricuspid or pulmonary valve surgery, D1,
# 2018-2024), non-acute and acute separately.
#   1. Segmented model: slopes with a centre-bootstrap interval in which the change-point is
#      estimated again in every replicate, and the Satterthwaite degrees of freedom.
#   2. Volume counted over all arch operations of the group, including those with
#      concomitant surgery; outcomes in the analysis cohort.
#   3. Long-term survival: follow-up, Cox model with robust, small-sample and centre-bootstrap
#      inference, shared frailty, test of proportional hazards, analysis from day 30.
#   4. Complications by type and mortality after each, below versus above the median volume.
#   5. Distribution of the volume per centre-year; between-centre and within-centre effect.
#   6. Adjustment for EuroSCORE II and year only.
#   7. FET or hybrid repair: 30-day mortality with numbers.
#   8. The four threshold criteria of the main analysis, read from its results.
# Adjustment unless stated: age (spline), sex, logit EuroSCORE II, previous cardiac surgery,
# year. Bootstraps: ARCH_REVIEW_BOOT (default 500). Output: results/complete_case/volume_review/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_review"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_review")
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_review: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
iso <- function(d) !(is1(d$conc_cabg) | is1(d$mklepchir) | is1(d$tklepchir) | is1(d$pklepchir))
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
cohort_all <- copy(cohort)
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


suppressMessages(library(survival))
P0 <- 2018L; NB <- as.integer(Sys.getenv("ARCH_REVIEW_BOOT", "500"))
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
c1 <- function(x) if (is.na(x[1])) "-" else sprintf("%.2f (%.2f-%.2f)", x[1], x[2], x[3])
nN <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%d/%d (%.1f)", sum(z == 1), length(z), 100 * mean(z == 1)) }
qs <- function(x) sprintf("%.1f [%.1f-%.1f]", median(x), quantile(x, .25), quantile(x, .75))
vm <- melt(vg, id.vars = c("centrum", "year"), variable.name = "vg", value.name = "N")[year >= P0 & year <= P1]
vm <- vm[, .(vol_mean = sum(N) / (P1 - P0 + 1)), by = .(centrum, grp = fifelse(vg == "vol_acute", ACU, NON))]
d0 <- merge(d0, vm, by = c("centrum", "grp"), all.x = TRUE)
cohort_all[, `:=`(grp = group_of(cohort_all, "D1"), centrum = as.character(centrum))]
va <- dcast(cohort_all[!is.na(grp), .N, by = .(centrum, year, grp)], centrum + year ~ grp, value.var = "N", fill = 0); setnames(va, c(ACU, NON), c("all_acute", "all_nonacute"))
d0 <- merge(d0, va, by = c("centrum", "year"), all.x = TRUE); d0[, vol_incl := fifelse(grp == ACU, all_acute, all_nonacute)]
if (!"stroke_any" %in% names(d0)) d0[, stroke_any := any1(stroke_def, stroke_nodef)]
d0[, fetx := fifelse(is.na(hybrid_fet), NA_integer_, as.integer(hybrid_fet))]
MORT <- c(d30 = "30-day mortality", dzh = "In-hospital mortality", d1y = "One-year mortality")
SIX <- c(MORT, ftr_d30 = "Mortality after complication, 30 days", ftr_dzh = "Mortality after complication, in hospital", ftr_d1y = "Mortality after complication, one year")
rhs_of <- function(v, base = rhs0) if (startsWith(v, "ftr")) paste(base, "+ n_compl") else base
segfit <- function(d, v, rhs, vn) { X <- model.matrix(as.formula(paste("~", rhs)), d); vol <- d[[vn]]; ks <- unique(as.numeric(quantile(vol, seq(.10, .90, by = .02)))); if (length(ks) < 5) return(NULL)
  psi <- seg(d[[v]], X, vol, ks)[["psi"]]; d[, `:=`(v_below = pmin(vol, psi), v_above = pmax(vol - psi, 0))]
  list(psi = psi, m = glm(as.formula(paste(v, "~ v_below + v_above +", rhs)), binomial, d), d = d) }
T1 <- list(); T2 <- list(); T3 <- list(); T3b <- list(); T4 <- list(); T5 <- list(); T5b <- list(); T6 <- list(); T7 <- list()
# ---- 1. segmented model: bootstrap with the change-point estimated again ----
for (g in GR) for (v in names(MORT)) { d <- mdata(g, v, P0); ev <- sum(d[[v]] == 1); if (ev < 30) next
  log_msg("1. ", g, " / ", v, " (", NB, " bootstraps)"); rhs <- rhs_of(v); s <- segfit(d, v, rhs, "vol_own"); if (is.null(s)) next
  a <- cr2(s$m, s$d, "v_below"); b <- cr2(s$m, s$d, "v_above"); cs <- split(seq_len(nrow(d)), d$centrum); X <- model.matrix(as.formula(paste("~", rhs)), d); y <- d[[v]]; vol <- d$vol_own
  bt <- t(vapply(seq_len(NB), function(i) { ii <- unlist(cs[sample(length(cs), replace = TRUE)], use.names = FALSE); ks <- unique(as.numeric(quantile(vol[ii], seq(.10, .90, by = .02))))
    if (length(ks) < 5 || sum(y[ii]) < 10) return(rep(NA_real_, 3))
    tryCatch({ k <- seg(y[ii], X[ii, , drop = FALSE], vol[ii], ks)[["psi"]]; f <- suppressWarnings(glm.fit(cbind(X[ii, , drop = FALSE], pmin(vol[ii], k), pmax(vol[ii] - k, 0)), y[ii], family = binomial()))
      cf <- f$coefficients; if (!isTRUE(f$converged) || anyNA(tail(cf, 2))) rep(NA_real_, 3) else c(k, tail(cf, 2)) }, error = function(e) rep(NA_real_, 3)) }, numeric(3)))
  ok <- !is.na(bt[, 1]); q <- function(j, tr = exp) { z <- tr(quantile(bt[ok, j], c(.025, .975))); if (z[2] > 100) sprintf("%.2f->100", z[1]) else sprintf("%.2f-%.2f", z[1], z[2]) }
  T1[[length(T1) + 1]] <- data.table(Groep = g, Uitkomst = MORT[[v]], n = nrow(d), Events = ev, Knikpunt = round(s$psi, 1), `Knikpunt 95% BI (bootstrap)` = q(1, identity),
    `OR per extra operatie onder (CR2)` = c1(a), `p CR2` = fp(a[4]), `df Satterthwaite` = round(a[5], 1), `95% BI bootstrap, knikpunt opnieuw geschat` = q(2), `Bootstraps met helling onder < 1 (%)` = round(100 * mean(bt[ok, 2] < 0), 1),
    `OR per extra operatie boven (CR2)` = c1(b), `p CR2 ` = fp(b[4]), `df Satterthwaite ` = round(b[5], 1), `95% BI bootstrap ` = q(3), `Geslaagde bootstraps` = sprintf("%d/%d", sum(ok), NB)) }
# ---- 2. volume over all arch operations including concomitant surgery; 6. EuroSCORE II and year only ----
rhs_es <- "year_c + logit_es2"
for (g in GR) for (v in c("d30", "dzh", "d1y", "ftr_d30")) { d <- mdata(g, v, P0); ev <- sum(d[[v]] == 1); if (ev < 20) next
  log_msg("2/6. ", g, " / ", v)
  for (k in list(list("Volume in de analysepopulatie, volledige correctie (hoofdanalyse)", "vol_own", rhs0), list("Volume inclusief operaties met CABG of klepchirurgie, volledige correctie", "vol_incl", rhs0),
                 list("Volume in de analysepopulatie, alleen EuroSCORE II en jaar", "vol_own", rhs_es))) { vn <- k[[2]]; rhs <- rhs_of(v, k[[3]]); d[, `:=`(vol10 = get(vn) / 10, low10 = as.integer(get(vn) < 10))]
    a <- cr2(glm(as.formula(paste(v, "~ vol10 +", rhs)), binomial, d), d, "vol10")
    ok <- sum(d$low10 == 1 & d[[v]] == 1) >= 5 && sum(d$low10 == 0 & d[[v]] == 1) >= 5
    l <- if (ok) cr2(glm(as.formula(paste(v, "~ low10 +", rhs)), binomial, d), d, "low10") else rep(NA_real_, 5)
    s <- if (v %in% names(MORT) && ev >= 30) segfit(copy(d), v, rhs, vn) else NULL; b <- if (is.null(s)) rep(NA_real_, 5) else cr2(s$m, s$d, "v_below")
    row <- data.table(Groep = g, Uitkomst = SIX[[v]], Analyse = k[[1]], n = nrow(d), Events = ev, `Mediaan volume [IQR]` = qs(d[[vn]]), `OR per 10 (95% BI)` = c1(a), p = fp(a[4]), `df` = round(a[5], 1),
      `Onder 10: n/N (%)` = nN(d[low10 == 1][[v]]), `OR < 10 versus >= 10 (95% BI)` = c1(l), `p ` = fp(l[4]), Knikpunt = if (is.null(s)) "-" else as.character(round(s$psi, 1)), `OR per extra operatie onder knikpunt (95% BI)` = c1(b), `p  ` = fp(b[4]))
    if (k[[3]] == rhs_es) T6[[length(T6) + 1]] <- row else T2[[length(T2) + 1]] <- row } }
# ---- 3. long-term survival ----
sv <- d0[year >= P0 & year <= P1 & !is.na(time_d) & !is.na(status)][, t_years := pmax(time_d, .5) / 365.25]
for (g in GR) { d <- sv[grp == g]; d <- d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum", "vol_own"), with = FALSE])]; d[, vol10 := vol_own / 10]; G <- uniqueN(d$centrum)
  log_msg("3. ", g, ": ", nrow(d), " patients, ", sum(d$status == 1), " deaths")
  rk <- survfit(Surv(t_years, 1 - status) ~ 1, d); fu <- summary(rk)$table
  T3b[[length(T3b) + 1]] <- data.table(Groep = g, n = nrow(d), Sterfgevallen = sum(d$status == 1), Gecensureerd = sum(d$status == 0), `Mediane follow-up, jaren (omgekeerde Kaplan-Meier)` = sprintf("%.1f", fu[["median"]]),
    `Langste follow-up, jaren` = sprintf("%.1f", max(d$t_years)), `Sterfgevallen binnen 30 dagen` = sum(d$status == 1 & d$time_d <= 30), `In leven op dag 30` = sum(d$time_d > 30))
  cox1 <- function(x, lab) { f <- as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs0, "+ cluster(centrum)")); m <- coxph(f, x); s <- summary(m)$coefficients["vol10", ]; b <- s[["coef"]]; se <- s[["robust se"]]
    fr <- tryCatch(summary(coxph(as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs0, "+ frailty(centrum)")), x))$coefficients["vol10", ], error = function(e) NULL)
    ph <- tryCatch(cox.zph(coxph(as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs0)), x))$table, error = function(e) NULL)
    cs <- split(seq_len(nrow(x)), x$centrum); f0 <- as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs0))
    bb <- vapply(seq_len(NB), function(i) { ii <- unlist(cs[sample(length(cs), replace = TRUE)], use.names = FALSE); tryCatch(coef(suppressWarnings(coxph(f0, x[ii])))[["vol10"]], error = function(e) NA_real_) }, 0)
    tq <- qt(.975, G - 1)
    data.table(Groep = g, Analyse = lab, n = nrow(x), Sterfgevallen = sum(x$status == 1), `HR per 10 (robuust, normaal)` = c1(exp(c(b, b - 1.96 * se, b + 1.96 * se))), p = fp(s[["Pr(>|z|)"]]),
      `HR per 10 (robuust, t met centra - 1 vrijheidsgraden)` = c1(exp(c(b, b - tq * se, b + tq * se))), `p ` = fp(2 * pt(-abs(b / se), G - 1)),
      `95% BI centrumbootstrap` = sprintf("%.2f-%.2f", exp(quantile(bb, .025, na.rm = TRUE)), exp(quantile(bb, .975, na.rm = TRUE))),
      `HR per 10, gedeelde frailty` = if (is.null(fr)) "-" else c1(exp(c(fr[1], fr[1] - 1.96 * fr[2], fr[1] + 1.96 * fr[2]))), `p  ` = if (is.null(fr)) "-" else fp(fr[length(fr)]),
      `p proportionele hazards, volume` = if (is.null(ph)) "-" else fp(ph["vol10", "p"]), `p proportionele hazards, globaal` = if (is.null(ph)) "-" else fp(ph["GLOBAL", "p"])) }
  T3[[length(T3) + 1]] <- cox1(d, "Alle patienten, vanaf de operatie")
  l <- d[time_d > 30]; l[, t_years := (time_d - 30) / 365.25]; if (sum(l$status == 1) >= 20) T3[[length(T3) + 1]] <- cox1(l, "Patienten in leven op dag 30, vanaf dag 30") }
# ---- 4. complications by type; 5. volume per centre-year; 7. FET ----
for (g in GR) { x <- d0[grp == g & year >= P0 & year <= P1]; cen <- unique(x[, .(centrum, vol_mean)]); X1 <- median(cen$vol_mean); x[, low := vol_mean < X1]
  for (k in list(c("stroke_any", "Beroerte"), c("renal", "Nierfalen"), c("gi", "Gastro-intestinale complicatie"), c("major_p2", "Ten minste een van de drie"))) { cv <- k[[1]]; y <- x[!is.na(get(cv))]
    pv <- fp(tryCatch(suppressWarnings(chisq.test(table(y$low, y[[cv]]))$p.value), error = function(e) NA_real_)); z <- y[get(cv) == 1 & !is.na(d30)]
    T4[[length(T4) + 1]] <- data.table(Groep = sprintf("%s (mediaan %.1f per jaar)", g, X1), Complicatie = k[[2]], `Onder mediaan: n/N (%)` = nN(y[low == TRUE][[cv]]), `Boven mediaan: n/N (%)` = nN(y[low == FALSE][[cv]]), `p (chi2)` = pv,
      `30-dagensterfte na complicatie, onder: n/N (%)` = nN(z[low == TRUE]$d30), `30-dagensterfte na complicatie, boven: n/N (%)` = nN(z[low == FALSE]$d30), `30-dagensterfte na complicatie, alle: n/N (%)` = nN(z$d30)) }
  cy <- vg[year >= P0 & year <= P1, .(centrum, year, v = if (g == ACU) vol_acute else vol_nonacute)]
  T5[[length(T5) + 1]] <- data.table(Groep = g, Centra = uniqueN(cy$centrum), Centrumjaren = nrow(cy), `Volume per centrumjaar: mediaan [IQR]` = qs(cy$v), `Bereik per centrumjaar` = sprintf("%d-%d", min(cy$v), max(cy$v)),
    `Gemiddeld jaarvolume per centrum: mediaan [IQR]` = qs(cen$vol_mean), `Bereik gemiddeld jaarvolume` = sprintf("%.1f-%.1f", min(cen$vol_mean), max(cen$vol_mean)),
    `Centrumjaren < 5` = sum(cy$v < 5), `Centrumjaren < 7` = sum(cy$v < 7), `Centrumjaren < 10` = sum(cy$v < 10), `Centra met ten minste een jaar < 7` = uniqueN(cy[v < 7]$centrum), `Centra met ten minste een jaar < 10` = uniqueN(cy[v < 10]$centrum),
    `Patienten in centrumjaren < 7` = sum(x$vol_own < 7), `Patienten in centrumjaren < 10` = sum(x$vol_own < 10))
  for (v in names(SIX)) { d <- mdata(g, v, P0); if (sum(d[[v]] == 1) < 20) next; d[, `:=`(between10 = vol_mean / 10, within10 = (vol_own - vol_mean) / 10)]
    m <- glm(as.formula(paste(v, "~ between10 + within10 +", rhs_of(v))), binomial, d); a <- cr2(m, d, "between10"); b <- cr2(m, d, "within10")
    T5b[[length(T5b) + 1]] <- data.table(Groep = g, Uitkomst = SIX[[v]], n = nrow(d), Events = sum(d[[v]] == 1), `Tussen centra: OR per 10 (95% BI)` = c1(a), p = fp(a[4]), df = round(a[5], 1),
      `Binnen centra: OR per 10 (95% BI)` = c1(b), `p ` = fp(b[4]), `df ` = round(b[5], 1)) }
  y <- x[!is.na(fetx) & !is.na(d30)]
  T7[[length(T7) + 1]] <- data.table(Groep = g, `FET of hybride: patienten` = sum(x$fetx == 1, na.rm = TRUE), `30-dagensterfte met FET of hybride: n/N (%)` = nN(y[fetx == 1]$d30), `30-dagensterfte zonder: n/N (%)` = nN(y[fetx == 0]$d30),
    `Centra met FET of hybride` = uniqueN(x[fetx == 1]$centrum)) }
L <- list(T1 = T1, T2 = T2, T3 = T3, T3b = T3b, T4 = T4, T5 = T5, T5b = T5b, T6 = T6, T7 = T7); L <- lapply(L, function(z) if (length(z)) rbindlist(z, fill = TRUE) else data.table())
for (k in names(L)) if (nrow(L[[k]])) write_out(L[[k]], SUB, paste0("review_", k))
# ---- 8. threshold criteria of the main analysis (read from its results; nothing is fitted again) ----
T8 <- data.table(); f8 <- file.path("results", "complete_case", "volume_isolated_D1", "thresholds_elbow_hinge_bootstrap.csv")
if (file.exists(f8)) T8 <- tryCatch({ th <- fread(f8); th <- th[outcome %in% c("d30", "dzh", "d1y") & grepl("same group", volume)]
  if (nrow(th)) th[, .(Groep = group, Uitkomst = MORT[outcome], Volumemaat = volume, n, Events = events, `Geslaagde bootstraps` = replicates_ok,
    `1. p spline, totaal (CR2)` = fp(p_overall_cr2), `2. p spline, niet-lineair (CR2)` = fp(p_nonlinear_cr2), `3a. Curve daalt monotoon` = fifelse(curve_monotone, "ja", "nee"),
    `3b. Bootstraps met monotoon dalende curve (%)` = round(100 * share_reps_monotone, 1), `Bootstraps met lagere eindwaarde dan beginwaarde (%)` = round(100 * share_reps_net_decrease, 1),
    `4. Bootstraps met knikpunt op de rand (%)` = round(100 * share_reps_hinge_at_edge, 1), `Aan alle criteria voldaan` = fifelse(threshold_supported, "ja", "nee"))] else data.table() }, error = function(e) { log_msg("8. could not read the threshold table: ", conditionMessage(e)); data.table() })
L$T8 <- T8; if (nrow(T8)) write_out(T8, SUB, "review_T8")
pr <- function(x) if (!nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 3000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 2: AANVULLENDE ANALYSES VOOR DE REVIEW (D1, %d-%d, %d bootstraps) - %s", P0, P1, NB, format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "1. SEGMENTMODEL: HELLINGEN MET BOOTSTRAPINTERVAL (KNIKPUNT TELKENS OPNIEUW GESCHAT) EN VRIJHEIDSGRADEN", pr(L$T1), "",
  "2. VOLUME GETELD OVER ALLE BOOGOPERATIES VAN DE GROEP, INCLUSIEF OPERATIES MET CABG OF KLEPCHIRURGIE", pr(L$T2), "",
  "3a. LANGETERMIJNOVERLEVING: FOLLOW-UP", pr(L$T3b), "",
  "3b. LANGETERMIJNOVERLEVING: COX-MODEL, HR PER 10 OPERATIES PER JAAR", pr(L$T3), "",
  "4. COMPLICATIES PER TYPE EN STERFTE NA ELKE COMPLICATIE, ONDER EN BOVEN DE MEDIAAN", pr(L$T4), "",
  "5a. VERDELING VAN HET VOLUME PER CENTRUMJAAR", pr(L$T5), "",
  "5b. TUSSEN-CENTRA- EN BINNEN-CENTRA-EFFECT (CR2)", pr(L$T5b), "",
  "6. CORRECTIE VOOR ALLEEN EUROSCORE II EN JAAR", pr(L$T6), "",
  "7. FET OF HYBRIDE: 30-DAGENSTERFTE", pr(L$T7), "",
  "8. DREMPELCRITERIA VAN DE HOOFDANALYSE (CENTRUMJAARVOLUME)", if (nrow(L$T8)) pr(L$T8) else sprintf("(bestand niet gevonden: %s)", f8))
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_review.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
