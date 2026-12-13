# =============================================================================
# artikel2_tabelcellen.R  (standalone; run after run_all.R)   Paper 2.
# Fills the cells that are still open in the tables of paper 2.
# Cohort as in the main analysis of paper 2 (isolated arch operations, D1, 2018-2024),
# acute and non-acute separately.
#   A. OR per 10 operations per year for six outcomes in three models: cluster-robust (CR2),
#      random intercept for centre, clustering ignored; each with 95% CI and p.
#   B. The same OR (CR2) for the alternative volume measures: centre mean, preceding year,
#      all arch operations irrespective of group.
#   C. OR below versus from 10 operations per year, without and with adjustment for extent
#      and perfusion, with p.
#   D. Operative and perfusion characteristics in centres below versus above the median
#      mean annual volume, with the unadjusted p and the p that accounts for clustering.
#   E. Table 1 with the denominator and the number of missing values for every variable.
#   F. Fixed volume limits (5 to 20 per year) with numbers below and from the limit.
#   G. Outcomes in centres below versus above the median, with numbers.
#   H. Observed mortality per volume group with Wilson interval.
#   I. Segmented model with the slopes per additional operation and their p.
#   J. Outcomes in the cohort and in the model population.
# Adjustment: age (spline), sex, logit EuroSCORE II, previous cardiac surgery, year.
# No bootstrap. Output: results/complete_case/volume_table_cells/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_table_cells"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_tabelcellen")
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_tabelcellen: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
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


P0 <- 2018L; fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
z0 <- function(x) fifelse(is.na(x), 0L, as.integer(x))
c1 <- function(x) if (is.na(x[1])) "-" else sprintf("%.2f (%.2f-%.2f)", x[1], x[2], x[3])
vm <- melt(vg, id.vars = c("centrum", "year"), variable.name = "vg", value.name = "N")[year >= P0 & year <= P1]
vm <- vm[, .(vol_mean = sum(N) / (P1 - P0 + 1)), by = .(centrum, grp = fifelse(vg == "vol_acute", ACU, NON))]
d0 <- merge(d0, vm, by = c("centrum", "grp"), all.x = TRUE)
vp <- copy(vg)[, year := year + 1L]; setnames(vp, c("vol_acute", "vol_nonacute"), c("prev_acute", "prev_nonacute"))
d0 <- merge(d0, vp, by = c("centrum", "year"), all.x = TRUE)
d0[, vol_prev := fifelse(grp == ACU, prev_acute, prev_nonacute)]; d0[is.na(vol_prev), vol_prev := 0]
d0[, vol_all := vol_acute + vol_nonacute]
d0[, `:=`(arrest = as.integer(circ_arrest_b), deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)), temp2 = temp_min / 2,
          descx = z0(desc_inv), rootx = z0(root_inv), fetx = z0(hybrid_fet))]
for (q in c("ca_min", "ecc_min", "aox_min")) if (!q %in% names(d0)) d0[, (q) := NA_real_]
d0[, `:=`(ca_dur = fifelse(circ_arrest_b == 1 & ca_min > 0, as.numeric(ca_min), NA_real_),
          cpb = fifelse(ecc_min > 0, as.numeric(ecc_min), NA_real_), clamp = fifelse(aox_min > 0, as.numeric(aox_min), NA_real_))]
SIX <- c(d30 = "30-day mortality", dzh = "In-hospital mortality", d1y = "One-year mortality",
         ftr_d30 = "Failure to rescue, 30 days", ftr_dzh = "Failure to rescue, in hospital", ftr_d1y = "Failure to rescue, one year")
VOLS <- c(vol_own = "Centrumjaar, eigen groep", vol_mean = "Centrumgemiddelde 2018-2024", vol_prev = "Voorgaand jaar", vol_all = "Alle boogoperaties in het centrumjaar")
TA <- list(); TB <- list(); TC <- list(); TD <- list()
for (g in GR) for (v in names(SIX)) { rhs <- if (startsWith(v, "ftr")) paste(rhs0, "+ n_compl") else rhs0
  d <- mdata(g, v, P0); ev <- sum(d[[v]] == 1); if (ev < 20) next
  log_msg("A/B. ", g, " / ", v)
  for (vn in names(VOLS)) { d[, vol10 := get(vn) / 10]; f <- as.formula(paste(v, "~ vol10 +", rhs)); m <- glm(f, binomial, d); a <- cr2(m, d, "vol10")
    if (vn == "vol_own") { b <- ri(as.formula(paste(v, "~ vol10 +", rhs, "+ (1 | centrum)")), d, "vol10"); cc <- naive(m, "vol10")
      TA[[length(TA) + 1]] <- data.table(Groep = g, Uitkomst = SIX[[v]], n = nrow(d), Events = ev, `CR2: OR per 10 (95% BI)` = c1(a), `p CR2` = fp(a[4]),
        `Random intercept: OR per 10 (95% BI)` = c1(b), `p RI` = fp(b[4]), `Zonder clustering: OR per 10 (95% BI)` = c1(cc), `p zonder` = fp(cc[4])) }
    TB[[length(TB) + 1]] <- data.table(Groep = g, Uitkomst = SIX[[v]], Volumemaat = VOLS[[vn]], n = nrow(d), Events = ev, `OR per 10 (95% BI), CR2` = c1(a), p = fp(a[4])) } }
for (g in GR) for (v in c("d30", "dzh")) { d <- mdata(g, v, P0); if (sum(d[[v]] == 1) < 20) next
  log_msg("C. ", g, " / ", v); d[, low10 := as.integer(vol_own < 10)]
  dt <- d[!is.na(temp_min) & !is.na(arrest)]
  SETS <- list(list("Hoofdmodel, alle patienten", d, NULL), list("Plus descendens, wortel, FET", d, c("descx", "rootx", "fetx")),
               list("Hoofdmodel, patienten met temperatuur", dt, NULL), list("Plus stilstand, temperatuur en diepe hypothermie", dt, c("arrest", "temp2", "deep")),
               list("Plus stilstand, temperatuur, diepe hypothermie, descendens, wortel, FET", dt, c("arrest", "temp2", "deep", "descx", "rootx", "fetx")))
  for (s in SETS) { x <- s[[2]]; ex <- s[[3]]; ex <- ex[vapply(ex, function(q) uniqueN(x[[q]]) > 1, logical(1))]; r <- paste(c(rhs0, ex), collapse = " + ")
    ok <- sum(x$low10 == 1 & x[[v]] == 1) >= 5 && sum(x$low10 == 0 & x[[v]] == 1) >= 5
    a <- if (ok) cr2(glm(as.formula(paste(v, "~ low10 +", r)), binomial, x), x, "low10") else rep(NA_real_, 5)
    TC[[length(TC) + 1]] <- data.table(Groep = g, Uitkomst = SIX[[v]], Model = s[[1]], n = nrow(x), Events = sum(x[[v]] == 1),
      `Onder 10: n/N (%)` = sprintf("%d/%d (%.1f)", sum(x[low10 == 1][[v]] == 1), sum(x$low10 == 1), 100 * mean(x[low10 == 1][[v]] == 1)),
      `Vanaf 10: n/N (%)` = sprintf("%d/%d (%.1f)", sum(x[low10 == 0][[v]] == 1), sum(x$low10 == 0), 100 * mean(x[low10 == 0][[v]] == 1)),
      `OR < 10 versus >= 10 (95% BI)` = c1(a), p = fp(a[4])) } }
cr2b <- function(m, x) tryCatch({ r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r[r$Coef == "low", ]$p_Satt }, error = function(e) NA_real_)
med <- function(x) if (all(is.na(x))) "-" else sprintf("%.1f [%.1f-%.1f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pct <- function(x) { x <- x[!is.na(x)]; if (!length(x)) "-" else sprintf("%d/%d (%.1f)", sum(x == 1), length(x), 100 * mean(x == 1)) }
CONT <- c(temp_min = "Nadirtemperatuur (C)", ca_dur = "Duur circulatiestilstand (min)", cpb = "CPB-duur (min)", clamp = "AoX-duur (min)")
BIN <- c(deep = "Diepe hypothermie (<=20 C)", arrest = "Circulatiestilstand", rootx = "Wortel", descx = "Descendens", fetx = "FET / hybride")
for (g in GR) { x <- d0[grp == g & year >= P0 & year <= P1]; cen <- unique(x[, .(centrum, vol_mean)]); X1 <- median(cen$vol_mean); x[, low := as.integer(vol_mean < X1)]
  log_msg("D. ", g, ": mediaan ", round(X1, 1)); if (uniqueN(x$low) < 2) next
  lab <- sprintf("%s: mediaan %.1f per jaar; %d centra onder, %d centra erboven", g, X1, uniqueN(x[low == 1]$centrum), uniqueN(x[low == 0]$centrum))
  for (v in names(BIN)) { xx <- x[!is.na(get(v))]; if (uniqueN(xx[[v]]) < 2) next
    p1 <- tryCatch(suppressWarnings(chisq.test(table(xx$low, xx[[v]]))$p.value), error = function(e) NA_real_)
    TD[[length(TD) + 1]] <- data.table(Groep = lab, Kenmerk = BIN[[v]], Onder = pct(xx[low == 1][[v]]), Boven = pct(xx[low == 0][[v]]), `p (chi2)` = fp(p1),
      `p geclusterd (CR2)` = fp(cr2b(glm(as.formula(paste(v, "~ low")), binomial, xx), xx))) }
  for (v in names(CONT)) { xx <- x[!is.na(get(v))]; if (nrow(xx) < 20 || uniqueN(xx$low) < 2) next
    p1 <- tryCatch(suppressWarnings(wilcox.test(xx[[v]] ~ xx$low)$p.value), error = function(e) NA_real_)
    TD[[length(TD) + 1]] <- data.table(Groep = lab, Kenmerk = CONT[[v]], Onder = med(xx[low == 1][[v]]), Boven = med(xx[low == 0][[v]]), `p (chi2)` = fp(p1),
      `p geclusterd (CR2)` = fp(cr2b(lm(as.formula(paste(v, "~ low")), xx), xx))) } }
TA <- rbindlist(TA); TB <- rbindlist(TB); TC <- rbindlist(TC); TD <- rbindlist(TD)
if (nrow(TD)) setnames(TD, "p (chi2)", "p (chi2 of Wilcoxon)")
write_out(TA, SUB, "tabelcellen_A"); write_out(TB, SUB, "tabelcellen_B"); write_out(TC, SUB, "tabelcellen_C"); write_out(TD, SUB, "tabelcellen_D")
wil <- function(k, n) { if (!n) return("-"); z <- qnorm(.975); p <- k / n; ce <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  sprintf("%.1f-%.1f", 100 * (ce - h), 100 * (ce + h)) }
nN <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%d/%d (%.1f)", sum(z == 1), length(z), 100 * mean(z == 1)) }
TE <- list(); TF <- list(); TG <- list(); TH <- list(); TI <- list(); TJ <- list()
# ---- E. table 1: every variable with denominator and missing values ----
if (!"stroke_any" %in% names(d0)) d0[, stroke_any := any1(stroke_def, stroke_nodef)]
x <- d0[year >= P0 & year <= P1]; x[, a := grp == ACU]
E_CONT <- c(age = "Leeftijd (jaar)", euroscore2 = "EuroSCORE II (%)", egfr = "eGFR", lvef = "LVEF (%)", temp_min = "Nadirtemperatuur (C)", ca_dur = "Duur circulatiestilstand (min)",
            cpb = "CPB-duur (min)", clamp = "AoX-duur (min)", los = "Opnameduur (dagen)")
E_BIN <- c(female = "Vrouw", prior_cs = "Eerdere hartoperatie", asc_inv = "Ascendens", root_inv = "Wortel", desc_inv = "Descendens", hybrid_fet = "FET / hybride", conc_valve = "Aortaklepchirurgie",
           deep = "Diepe hypothermie (<=20 C)", arrest = "Circulatiestilstand", d30 = "30-dagensterfte", dzh = "Ziekenhuissterfte", d1y = "Eenjaarssterfte", stroke_def = "Beroerte met restverschijnselen",
           stroke_any = "Beroerte, alle", renal = "Nierfalen", gi = "GI-complicatie", vent24 = "Beademing >24 uur", major_p2 = "Ernstige complicatie (beroerte, nierfalen of GI)",
           comp_primary = "Samengestelde uitkomst")
E_CAT <- c(urg4 = "Urgentie", path3 = "Pathologie")
row_e <- function(k, na, nn, p, y) data.table(Kenmerk = k, `Niet-acuut` = nn, Acuut = na, p = p, `Ontbreekt niet-acuut` = sum(is.na(y[x$a == FALSE])), `Ontbreekt acuut` = sum(is.na(y[x$a == TRUE])))
TE[[1]] <- data.table(Kenmerk = "Patienten", `Niet-acuut` = as.character(sum(!x$a)), Acuut = as.character(sum(x$a)), p = "", `Ontbreekt niet-acuut` = 0L, `Ontbreekt acuut` = 0L)
for (v in intersect(names(E_CONT), names(x))) { y <- as.numeric(x[[v]])
  TE[[length(TE) + 1]] <- row_e(E_CONT[[v]], med(y[x$a]), med(y[!x$a]), fp(tryCatch(wilcox.test(y ~ x$a)$p.value, error = function(e) NA_real_)), y) }
for (v in intersect(names(E_BIN), names(x))) { y <- suppressWarnings(as.integer(as.character(x[[v]]))); if (v == "d1y") y[x$year > min(CONFIG$d1y_last_year, P1)] <- NA
  TE[[length(TE) + 1]] <- row_e(paste0(E_BIN[[v]], ", n/N (%)"), nN(y[x$a]), nN(y[!x$a]), fp(tryCatch(suppressWarnings(chisq.test(table(x$a, y))$p.value), error = function(e) NA_real_)), y) }
for (v in intersect(names(E_CAT), names(x))) { y <- as.character(x[[v]]); pv <- fp(tryCatch(suppressWarnings(chisq.test(table(x$a, y))$p.value), error = function(e) NA_real_))
  TE[[length(TE) + 1]] <- row_e(E_CAT[[v]], "", "", pv, y)
  for (lv in sort(unique(y[!is.na(y)]))) TE[[length(TE) + 1]] <- data.table(Kenmerk = paste0("   ", lv, ", n (%)"), `Niet-acuut` = sprintf("%d (%.1f)", sum(y[!x$a] == lv, na.rm = TRUE), 100 * mean(y[!x$a & !is.na(y)] == lv)),
    Acuut = sprintf("%d (%.1f)", sum(y[x$a] == lv, na.rm = TRUE), 100 * mean(y[x$a & !is.na(y)] == lv)), p = "", `Ontbreekt niet-acuut` = NA_integer_, `Ontbreekt acuut` = NA_integer_) }
# ---- F. fixed limits with numbers; G. below versus above the median; H. volume groups; I. segmented model; J. complications ----
ALLV <- c(SIX, major_p2 = "Ernstige complicatie", comp_primary = "Samengestelde uitkomst"); ALLV <- ALLV[names(ALLV) %in% names(d0)]
for (g in GR) { cen <- unique(d0[grp == g & year >= P0 & year <= P1, .(centrum, vol_mean)]); X1 <- median(cen$vol_mean)
  for (v in names(ALLV)) { rhs <- if (startsWith(v, "ftr")) paste(rhs0, "+ n_compl") else rhs0
    d <- mdata(g, v, P0); ev <- sum(d[[v]] == 1); if (ev < 20) next
    log_msg("F-J. ", g, " / ", v)
    TJ[[length(TJ) + 1]] <- data.table(Groep = g, Uitkomst = ALLV[[v]], `Cohort: n/N (%)` = nN(d0[grp == g & year >= P0 & year <= end_of(v)][[v]]), `Modelpopulatie: n/N (%)` = nN(d[[v]]))
    d[, hi := as.integer(vol_mean >= X1)]
    a <- if (min(table(factor(d$hi, 0:1), factor(d[[v]], 0:1))) >= 5) cr2(glm(as.formula(paste(v, "~ hi +", rhs)), binomial, d), d, "hi") else rep(NA_real_, 5)
    TG[[length(TG) + 1]] <- data.table(Groep = g, Uitkomst = ALLV[[v]], `Mediaan (per jaar)` = round(X1, 1), `Centra onder / boven` = sprintf("%d / %d", uniqueN(d[hi == 0]$centrum), uniqueN(d[hi == 1]$centrum)),
      `Onder: n/N (%)` = nN(d[hi == 0][[v]]), `Boven: n/N (%)` = nN(d[hi == 1][[v]]), `OR boven versus onder (95% BI), CR2` = c1(a), p = fp(a[4]))
    if (v %in% c("d30", "dzh", "d1y", "ftr_d30")) for (vn in c("vol_own", "vol_mean")) for (lim in c(5, 8, 10, 12, 15, 20)) { d[, low := as.integer(get(vn) < lim)]
      ok <- sum(d$low == 1 & d[[v]] == 1) >= 5 && sum(d$low == 0 & d[[v]] == 1) >= 5
      a <- if (ok) cr2(glm(as.formula(paste(v, "~ low +", rhs)), binomial, d), d, "low") else rep(NA_real_, 5)
      TF[[length(TF) + 1]] <- data.table(Groep = g, Uitkomst = ALLV[[v]], Volumemaat = VOLS[[vn]], Grens = sprintf("< %d", lim), `Centra onder` = uniqueN(d[low == 1]$centrum),
        `Onder: n/N (%)` = nN(d[low == 1][[v]]), `Vanaf: n/N (%)` = nN(d[low == 0][[v]]), `OR onder versus vanaf (95% BI), CR2` = c1(a), p = fp(a[4])) }
    if (v %in% c("d30", "dzh")) { d[, vgroup := cut(vol_own, c(-Inf, 4, 7, 9, 14, 19, Inf), labels = c("0-4", "5-7", "8-9", "10-14", "15-19", "20+"))]
      TH[[length(TH) + 1]] <- d[, .(Groep = g, Uitkomst = ALLV[[v]], Centrumjaren = uniqueN(paste(centrum, year)), `n/N (%)` = nN(get(v)), `Wilson 95% BI` = wil(sum(get(v) == 1), .N)), keyby = .(Volumegroep = vgroup)] }
    if (v %in% c("d30", "dzh", "d1y") && ev >= 30) { X <- model.matrix(as.formula(paste("~", rhs)), d); ks <- unique(as.numeric(quantile(d$vol_own, seq(.10, .90, by = .02))))
      if (length(ks) >= 5) { psi <- seg(d[[v]], X, d$vol_own, ks)[["psi"]]; d[, `:=`(v_below = pmin(vol_own, psi), v_above = pmax(vol_own - psi, 0))]
        m <- glm(as.formula(paste(v, "~ v_below + v_above +", rhs)), binomial, d); a <- cr2(m, d, "v_below"); b <- cr2(m, d, "v_above")
        TI[[length(TI) + 1]] <- data.table(Groep = g, Uitkomst = ALLV[[v]], n = nrow(d), Events = ev, Knikpunt = round(psi, 1), `Patienten onder knikpunt` = sum(d$vol_own < psi), `Events onder knikpunt` = sum(d[vol_own < psi][[v]] == 1),
          `OR per extra operatie onder (95% BI)` = c1(a), p = fp(a[4]), `OR per extra operatie boven (95% BI)` = c1(b), `p ` = fp(b[4])) } } } }
TE <- rbindlist(TE, fill = TRUE); TF <- rbindlist(TF); TG <- rbindlist(TG); TH <- rbindlist(TH); TI <- rbindlist(TI); TJ <- rbindlist(TJ)
if (nrow(TH)) setcolorder(TH, c("Groep", "Uitkomst", "Volumegroep"))
for (k in c("E", "F", "G", "H", "I", "J")) write_out(get(paste0("T", k)), SUB, paste0("tabelcellen_", k))
pr <- function(x) if (!nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 3000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 2: OPEN CELLEN VAN DE TABELLEN (D1, geisoleerde boogoperaties, %d-%d) - %s", P0, P1, format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "A. OR PER 10 OPERATIES PER JAAR IN DRIE MODELLEN", pr(TA), "",
  "B. OR PER 10 OPERATIES PER JAAR PER VOLUMEMAAT (CR2)", pr(TB), "",
  "C. MINDER DAN 10 VERSUS 10 OF MEER OPERATIES PER JAAR, ZONDER EN MET CORRECTIE (CR2)", pr(TC), "",
  "D. KENMERKEN IN CENTRA ONDER EN BOVEN HET MEDIANE GEMIDDELDE JAARVOLUME", pr(TD), "",
  "E. TABEL 1 MET NOEMERS EN ONTBREKENDE WAARDEN", pr(TE), "",
  "F. VASTE VOLUMEGRENZEN MET AANTALLEN (CR2)", pr(TF), "",
  "G. UITKOMSTEN IN CENTRA ONDER EN BOVEN DE MEDIAAN (CR2)", pr(TG), "",
  "H. WAARGENOMEN STERFTE PER VOLUMEGROEP", pr(TH), "",
  "I. SEGMENTMODEL PER EXTRA OPERATIE (CR2)", pr(TI), "",
  "J. UITKOMSTEN IN HET COHORT EN IN DE MODELPOPULATIE", pr(TJ))
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_tabelcellen.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
