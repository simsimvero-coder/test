# =============================================================================
# artikel2_aanvulling.R  (standalone; run after run_all.R)   Paper 2, supplementary analyses.
# Cohort as in the main analysis of paper 2: isolated arch operations, groups D1, centre
# volume counted over the same isolated operations, 2018-2024 (one-year mortality: up to 2023).
#   1. Fixed volume limits: centres/years below versus at or above 5, 8, 10, 12, 15 and 20
#      operations per year (centre-year volume and mean annual centre volume); adjusted OR
#      with CR2 by centre, with a random centre intercept and with centre ignored.
#   2. Median odds ratio (variation between centres) without volume, with linear volume and
#      with the segmented volume terms, and the share of the centre variance explained.
#   3. Volume of the PREVIOUS year as exposure: linear OR, non-linearity, breakpoint with
#      slopes below and above, and the bootstrap test against the linear model.
#   4. Breakpoint with one centre left out at a time: breakpoint, slope below with 95% CI
#      and P (CR2), with the breakpoint re-estimated and with the breakpoint kept fixed.
# Adjustment: age (spline), sex, logit EuroSCORE II, previous cardiac surgery, year.
# Output: results/complete_case/volume_supplement/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_supplement"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_aanvulling")
B_ABS <- as.integer(Sys.getenv("ARCH_ABS_BOOT", "300"))
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_aanvulling: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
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

NBOOT <- as.integer(Sys.getenv("ARCH_NULLBOOT", "500")); P0 <- 2018L
vm <- melt(vg, id.vars = c("centrum", "year"), variable.name = "vg", value.name = "N")[year >= P0 & year <= P1]
vm <- vm[, .(vol_mean = sum(N) / (P1 - P0 + 1)), by = .(centrum, grp = fifelse(vg == "vol_acute", ACU, NON))]
d0 <- merge(d0, vm, by = c("centrum", "grp"), all.x = TRUE)
vp <- copy(vg)[, year := year + 1L]; setnames(vp, c("vol_acute", "vol_nonacute"), c("prev_acute", "prev_nonacute"))
d0 <- merge(d0, vp, by = c("centrum", "year"), all.x = TRUE)
d0[, vol_prev := fifelse(grp == ACU, prev_acute, prev_nonacute)]; d0[is.na(vol_prev), vol_prev := 0]
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
MAIN <- c(d30 = "30-day mortality", dzh = "In-hospital mortality", d1y = "One-year mortality")
segfull <- function(y, X, vol, ks) { s <- seg(y, X, vol, ks); c(s, gain = suppressWarnings(glm.fit(cbind(X, vol), y, family = binomial()))$deviance - s[["dev"]]) }
slopes <- function(d, v, vol, psi, rhs) { d <- copy(d)[, `:=`(v_below = pmin(vol, psi) / 10, v_above = pmax(vol - psi, 0) / 10)]
  m <- glm(as.formula(paste(v, "~ v_below + v_above +", rhs)), binomial, d); list(below = cr2(m, d, "v_below"), above = cr2(m, d, "v_above")) }

# ---- 1. Fixed volume limits ---------------------------------------------------------------------------
T1 <- list()
for (g in GR) for (v in c(names(MAIN), "ftr_d30")) { rhs <- if (startsWith(v, "ftr")) paste(rhs0, "+ n_compl") else rhs0
  d <- mdata(g, v, P0); if (sum(d[[v]] == 1) < 20) next
  for (vn in c("vol_own", "vol_mean")) for (lim in c(5, 8, 10, 12, 15, 20)) { d[, low := as.integer(get(vn) < lim)]
    nb <- sum(d$low == 1); eb <- sum(d$low == 1 & d[[v]] == 1); na <- sum(d$low == 0); ea <- sum(d$low == 0 & d[[v]] == 1)
    if (nb < 20 || na < 20) next
    ok <- eb >= 5 && ea >= 5 && uniqueN(d[low == 1, centrum]) >= 2 && uniqueN(d[low == 0, centrum]) >= 2
    f <- as.formula(paste(v, "~ low +", rhs)); m <- if (ok) glm(f, binomial, d) else NULL
    a <- if (ok) cr2(m, d, "low") else rep(NA_real_, 5); r <- if (ok) ri(as.formula(paste(v, "~ low +", rhs, "+ (1 | centrum)")), d, "low") else rep(NA_real_, 4); nv <- if (ok) naive(m, "low") else rep(NA_real_, 4)
    T1[[length(T1) + 1]] <- data.table(Groep = g, Uitkomst = if (v == "ftr_d30") OUTS[[v]] else MAIN[[v]], Volumemaat = if (vn == "vol_own") "Centrumjaar" else "Centrumgemiddelde 2018-2024",
      `Grens (per jaar)` = lim, `Centra onder` = uniqueN(d[low == 1, centrum]), `Onder: n/N (%)` = sprintf("%d/%d (%.1f)", eb, nb, 100 * eb / nb), `Vanaf: n/N (%)` = sprintf("%d/%d (%.1f)", ea, na, 100 * ea / na),
      `OR onder versus vanaf (CR2)` = ci(a), P = fp(a[4]), `Random intercept` = ci(r), `P ` = fp(r[4]), `Zonder centrum` = ci(nv), `P  ` = fp(nv[4])) } }
T1 <- rbindlist(T1)

# ---- 2. Median odds ratio and explained centre variance ---------------------------------------------------
mor <- function(s) exp(sqrt(2) * s * qnorm(.75))
T2 <- list()
for (g in GR) for (v in names(MAIN)) { d <- mdata(g, v, P0); if (sum(d[[v]] == 1) < 30) next
  log_msg("2. ", g, " / ", v); d[, vol10 := vol_own / 10]
  X <- model.matrix(as.formula(paste("~", rhs0)), d); ks <- unique(as.numeric(quantile(d$vol_own, seq(.10, .90, by = .02)))); psi <- seg(d[[v]], X, d$vol_own, ks)[["psi"]]
  d[, `:=`(v_below = pmin(vol_own, psi) / 10, v_above = pmax(vol_own - psi, 0) / 10)]
  sdci <- function(extra) tryCatch(profile_sd_ci(as.formula(paste(v, "~", extra, rhs0, "+ (1 | centrum)")), d), error = function(e) c(sd = NA_real_, lower = NA_real_, upper = NA_real_))
  s0 <- sdci(""); s1 <- sdci("vol10 +"); s2 <- sdci("v_below + v_above +")
  row <- function(lbl, s) data.table(Groep = g, Uitkomst = MAIN[[v]], n = nrow(d), Events = sum(d[[v]] == 1), Model = lbl, `SD centrum (logit)` = sprintf("%.3f", s[["sd"]]),
    `Mediane odds ratio (95%-BI)` = sprintf("%.2f (%.2f-%.2f)", mor(s[["sd"]]), mor(s[["lower"]]), mor(s[["upper"]])),
    `Verklaard aandeel centrumvariantie (%)` = if (lbl == "Zonder volume") "" else if (is.na(s0[["sd"]]) || s0[["sd"]] == 0) "-" else sprintf("%.1f", 100 * (s0[["sd"]]^2 - s[["sd"]]^2) / s0[["sd"]]^2))
  T2[[length(T2) + 1]] <- rbind(row("Zonder volume", s0), row("Met volume, lineair", s1), row(sprintf("Met volume, knikpunt bij %g", round(psi, 1)), s2)) }
T2 <- rbindlist(T2)

# ---- 3 and 4. Previous-year volume; leave one centre out with significance --------------------------------
T3 <- list(); T4 <- list(); T4b <- list()
for (g in GR) for (v in names(MAIN)) { d <- mdata(g, v, P0); ev <- sum(d[[v]] == 1); if (ev < 30) next
  X <- model.matrix(as.formula(paste("~", rhs0)), d); y <- d[[v]]
  for (vn in c("vol_prev", "vol_own")) { vol <- d[[vn]]; ks <- unique(as.numeric(quantile(vol, seq(.10, .90, by = .02)))); if (length(ks) < 5) next
    s0 <- segfull(y, X, vol, ks); sl <- slopes(d, v, vol, s0[["psi"]], rhs0)
    if (vn == "vol_prev") { log_msg("3. ", g, " / ", v)
      d[, vl := vol / 10]; ml <- glm(as.formula(paste(v, "~ vl +", rhs0)), binomial, d); a <- cr2(ml, d, "vl")
      kn <- unique(as.numeric(quantile(vol, c(.10, .50, .90)))); p_nl <- NA_real_
      if (length(kn) == 3) { B <- rcs_basis(vol, kn); dd <- copy(d)[, (colnames(B)) := as.data.table(B)]
        ms <- glm(as.formula(paste(v, "~", paste(colnames(B), collapse = " + "), "+", rhs0)), binomial, dd)
        p_nl <- tryCatch(clubSandwich::Wald_test(ms, constraints = clubSandwich::constrain_zero(colnames(B)[-1]), vcov = clubSandwich::vcovCR(ms, cluster = dd$centrum, type = "CR2"), test = "HTZ")$p_val, error = function(e) NA_real_) }
      pb <- tryCatch({ m0 <- lme4::glmer(as.formula(paste(v, "~ vl +", rhs0, "+ (1 | centrum)")), d, binomial, control = lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
        ys <- simulate(m0, nsim = NBOOT, re.form = NA); bg <- vapply(seq_len(NBOOT), function(i) tryCatch(segfull(as.numeric(ys[[i]]), X, vol, ks)[["gain"]], error = function(e) NA_real_), 0)
        ys0 <- simulate(ml, nsim = NBOOT); bg0 <- vapply(seq_len(NBOOT), function(i) tryCatch(segfull(as.numeric(ys0[[i]]), X, vol, ks)[["gain"]], error = function(e) NA_real_), 0)
        c((1 + sum(bg >= s0[["gain"]], na.rm = TRUE)) / (1 + sum(!is.na(bg))), (1 + sum(bg0 >= s0[["gain"]], na.rm = TRUE)) / (1 + sum(!is.na(bg0)))) }, error = function(e) c(NA_real_, NA_real_))
      T3[[length(T3) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], n = nrow(d), Events = ev, `Mediaan volume voorgaand jaar` = median(vol), `OR per 10, lineair (CR2)` = ci(a), P = fp(a[4]),
        `P niet-lineair` = fp(p_nl), Knikpunt = round(s0[["psi"]], 1), `OR per 10 onder` = ci(sl$below), `P onder` = fp(sl$below[4]), `OR per 10 boven` = ci(sl$above), `P boven` = fp(sl$above[4]),
        `Patienten onder` = sum(vol < s0[["psi"]]), `Events onder` = sum(y[vol < s0[["psi"]]] == 1), `P knikpunt (bootstrap)` = fp(pb[1]), `P zonder centrum` = fp(pb[2])) }
    if (vn == "vol_own") { log_msg("4. ", g, " / ", v); cen <- sort(unique(d$centrum))
      lo <- rbindlist(lapply(cen, function(cn) { r <- d$centrum != cn; s <- tryCatch(seg(y[r], X[r, , drop = FALSE], vol[r], ks), error = function(e) c(psi = NA_real_, dev = NA_real_))
        if (is.na(s[["psi"]])) return(NULL); a1 <- slopes(d[r], v, vol[r], s[["psi"]], rhs0)$below; a2 <- slopes(d[r], v, vol[r], s0[["psi"]], rhs0)$below
        data.table(bp = s[["psi"]], or1 = a1[1], lo1 = a1[2], hi1 = a1[3], p1 = a1[4], or2 = a2[1], lo2 = a2[2], hi2 = a2[3], p2 = a2[4]) }))
      T4[[length(T4) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], `Alle centra: knikpunt` = round(s0[["psi"]], 1), `OR per 10 onder` = ci(sl$below), P = fp(sl$below[4]), Weglatingen = nrow(lo),
        `Knikpunt, laagste-hoogste` = sprintf("%g-%g", round(min(lo$bp), 1), round(max(lo$bp), 1)),
        `Knikpunt opnieuw geschat: OR onder, laagste-hoogste` = sprintf("%.2f-%.2f", min(lo$or1), max(lo$or1)), `Hoogste P` = fp(max(lo$p1)), `Aantal met P < .05` = sprintf("%d van %d", sum(lo$p1 < .05, na.rm = TRUE), nrow(lo)),
        `Knikpunt vast: OR onder, laagste-hoogste` = sprintf("%.2f-%.2f", min(lo$or2), max(lo$or2)), `Hoogste P ` = fp(max(lo$p2)), `Aantal met P < .05 ` = sprintf("%d van %d", sum(lo$p2 < .05, na.rm = TRUE), nrow(lo)))
      lo <- lo[order(or1)]
      T4b[[length(T4b) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], Weglating = seq_len(nrow(lo)), Knikpunt = round(lo$bp, 1),
        `OR per 10 onder, knikpunt opnieuw geschat` = sprintf("%.2f (%.2f-%.2f)", lo$or1, lo$lo1, lo$hi1), P = fp(lo$p1),
        `OR per 10 onder, knikpunt vast` = sprintf("%.2f (%.2f-%.2f)", lo$or2, lo$lo2, lo$hi2), `P ` = fp(lo$p2)) } } }
T3 <- rbindlist(T3); T4 <- rbindlist(T4); T4b <- rbindlist(T4b)
for (n in c("T1", "T2", "T3", "T4", "T4b")) if (nrow(get(n))) write_out(get(n), SUB, paste0("aanvulling_", n))
pr <- function(x) if (!nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 3000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 2: AANVULLENDE ANALYSES (D1, geisoleerde boogoperaties, %d-%d) - %s", P0, P1, format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "1. VASTE VOLUMEGRENZEN: ONDER VERSUS VANAF DE GRENS", pr(T1), "",
  "2. MEDIANE ODDS RATIO EN VERKLAARD AANDEEL VAN DE CENTRUMVARIANTIE", pr(T2), "",
  "3. VOLUME VAN HET VOORGAANDE JAAR: LINEAIR, NIET-LINEARITEIT EN KNIKPUNT", pr(T3), "",
  "4a. KNIKPUNT MET TELKENS EEN CENTRUM WEGGELATEN: SAMENVATTING", pr(T4), "",
  "4b. KNIKPUNT MET TELKENS EEN CENTRUM WEGGELATEN: PER WEGLATING (GESORTEERD OP OR, ZONDER CENTRUMAANDUIDING)", pr(T4b))
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_aanvulling.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
