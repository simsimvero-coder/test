# =============================================================================
# artikel3_overzicht.R  (standalone; run after run_all.R)   Paper 3, overview tables.
# Perfusion strategy and outcome, each association estimated in four ways:
#   Ruw            individual patients, no adjustment, centre ignored
#   Patienten      individual patients, adjusted, centre ignored
#   Binnen centrum adjusted, centre as fixed effect (patients compared within their
#                  own centre); CR2 by centre
#   Tussen centra  the centre mean of the exposure as exposure (centres compared with
#                  each other), adjusted; CR2 by centre
# Periods 2013-2024 and 2018-2024; groups by definition D1 (acute / non-acute).
# MAIN ANALYSIS: isolated arch operations (without concomitant CABG or mitral, tricuspid
#   or pulmonary valve surgery; aortic valve surgery allowed). Adjusted for age (spline),
#   sex, logit EuroSCORE II and previous cardiac surgery.
# SENSITIVITY 1: main analysis plus year of operation.
# SENSITIVITY 2: main analysis plus type of procedure (root, descending aorta, aortic
#   valve, FET/hybrid).
# SENSITIVITY 3: main analysis plus centre-year volume in the same group.
# SENSITIVITY 4: all arch operations, including those with CABG or other valve surgery.
# Exposures: nadir temperature (per 2 C colder; <=20 C versus warmer), circulatory arrest
# (yes/no), arrest duration (per 10 min, arrest patients), bypass time and cross-clamp
# time (per 30 min).
# Outcomes: operative, in-hospital, 30-day and one-year mortality (one-year: operations to
# 2023); stroke with deficit, any stroke; renal failure; gastrointestinal complication;
# ventilation >24 h; delirium (operations from 2022); length of stay (discharged alive;
# ratio of geometric means).
# The file starts with perfusion practice per period (2013-2016, 2017-2020, 2021-2024) with a
# test for trend over the years (CR2 by centre).
# Models only with >= 20 events. Exploratory; no adjustment for multiple testing.
# Output: results/paper3_overview/overzicht_artikel3.txt
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper3_overview"; options(width = 200)
log_msg("Start artikel3_overzicht")
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir"); miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel3_overzicht: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, isolated := !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir))]
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
d0[, `:=`(grp = group_of(d0, "D1"), centrum = as.character(centrum), opmort = any1(dzh, d30))]
d0 <- d0[!is.na(grp)]
if (!"stroke_any" %in% names(d0)) d0[, stroke_any := any1(stroke_def, stroke_nodef)]
d0[, `:=`(tlow2 = -temp_min / 2, deep = fifelse(is.na(temp_min), NA_real_, as.numeric(temp_min <= 20)), arrest = as.numeric(circ_arrest_b),
          ca10 = fifelse(circ_arrest_b == 1 & ca_min > 0, ca_min / 10, NA_real_), cpb30 = fifelse(ecc_min > 0, ecc_min / 30, NA_real_),
          clamp30 = fifelse(aox_min > 0, aox_min / 30, NA_real_))]
if ("los" %in% names(d0)) d0[, log_los := fifelse(dzh == 0 & !is.na(los), log(pmax(as.numeric(los), 0.5)), NA_real_)]
if ("delirium" %in% names(d0)) d0[, delirium22 := fifelse(year >= 2022, as.integer(delirium), NA_integer_)]
EXPO <- list(tlow2 = c("Nadirtemperatuur, per 2 C kouder", "per 2 C kouder centrumgemiddelde", 1), deep = c("Diepe hypothermie (<=20 C) versus warmer", "per 10 procentpunt meer in het centrum", 10),
             arrest = c("Circulatiestilstand, ja versus nee", "per 10 procentpunt meer in het centrum", 10), ca10 = c("Duur circulatiestilstand, per 10 min", "per 10 min langer centrumgemiddelde", 1),
             cpb30 = c("ECC-duur, per 30 min", "per 30 min langer centrumgemiddelde", 1), clamp30 = c("Klemtijd, per 30 min", "per 30 min langer centrumgemiddelde", 1))
OUTS <- c(opmort = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", stroke_def = "Beroerte met restverschijnselen",
          stroke_any = "Beroerte, alle", renal = "Nierfalen", gi = "Gastro-intestinale complicatie", vent24 = "Beademing >24 uur",
          delirium22 = "Delier (operaties vanaf 2022)", log_los = "Opnameduur (ratio; levend ontslagen)")
OUTS <- OUTS[names(OUTS) %in% names(d0)]
BASE <- covar_terms(COVARS_M1, specs); PROC <- intersect(c("root_inv", "desc_inv", "conc_valve", "hybrid_fet"), names(d0))
VARIANTS <- list(list(name = "HOOFDANALYSE: geisoleerde boogoperaties; leeftijd, geslacht, EuroSCORE II, eerdere hartoperatie", iso = TRUE, adj = BASE),
                 list(name = "GEVOELIGHEIDSANALYSE 1: als hoofdanalyse, plus operatiejaar", iso = TRUE, adj = c(BASE, "year_c")),
                 list(name = "GEVOELIGHEIDSANALYSE 2: als hoofdanalyse, plus type ingreep (wortel, descendens, aortaklep, FET)", iso = TRUE, adj = c(BASE, PROC)),
                 list(name = "GEVOELIGHEIDSANALYSE 3: als hoofdanalyse, plus centrumvolume", iso = TRUE, adj = c(BASE, "vol10")),
                 list(name = "GEVOELIGHEIDSANALYSE 4: alle boogoperaties, ook met CABG of andere klepchirurgie", iso = FALSE, adj = BASE))
end_of <- function(v) if (v == "d1y") min(CONFIG$d1y_last_year, P1) else P1
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fmt <- function(b, lo, hi, p) if (is.na(b)) c("-", "-") else c(sprintf("%.2f (%.2f-%.2f)", exp(b), exp(lo), exp(hi)), fp(p))
keep <- function(t, x) t[vapply(t, function(z) { v <- all.vars(as.formula(paste("~", z))); all(v %in% names(x)) && all(vapply(v, function(q) uniqueN(x[[q]][!is.na(x[[q]])]) > 1, logical(1))) }, logical(1))]
fit <- function(f, x, term, lin, robust) tryCatch({
  m <- suppressWarnings(if (lin) lm(f, x) else glm(f, binomial, x))
  if (robust) { r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r <- r[r$Coef == term, ]; tq <- qt(.975, r$df_Satt)
    fmt(r$beta, r$beta - tq * r$SE, r$beta + tq * r$SE, r$p_Satt)
  } else { e <- summary(m)$coefficients[term, ]; fmt(e[1], e[1] - 1.96 * e[2], e[1] + 1.96 * e[2], e[4]) } }, error = function(e) c("-", "-"))

if (nzchar(Sys.getenv("ARCH_A3_ONLY"))) VARIANTS <- VARIANTS[as.integer(strsplit(Sys.getenv("ARCH_A3_ONLY"), ",")[[1]])]      # for testing: run only some analyses
RES <- list(); DESC <- list()
for (V in seq_along(VARIANTS)) { dv <- if (VARIANTS[[V]]$iso) d0[isolated == TRUE] else copy(d0); ADJ <- VARIANTS[[V]]$adj
  dv[, vol10 := .N / 10, by = .(centrum, year, grp)]
for (p0 in c(PMIN, 2018L)) for (g in group_labels("D1")) {
  dg <- dv[grp == g & year >= p0 & year <= P1]; per <- sprintf("%d-%d", p0, P1)
  log_msg("Variant ", V, " / ", per, " / ", g, ": ", nrow(dg), " patients")
  DESC[[length(DESC) + 1]] <- data.table(Analyse = V, Periode = per, Groep = g, Patienten = nrow(dg), Centra = uniqueN(dg$centrum), `Temperatuur bekend` = sum(!is.na(dg$temp_min)),
    `Nadir, mediaan [IQR]` = sprintf("%.1f [%.1f-%.1f]", median(dg$temp_min, na.rm = TRUE), quantile(dg$temp_min, .25, na.rm = TRUE), quantile(dg$temp_min, .75, na.rm = TRUE)),
    `Diepe hypothermie` = sprintf("%.1f%%", 100 * mean(dg$deep, na.rm = TRUE)), Circulatiestilstand = sprintf("%.1f%%", 100 * mean(dg$arrest, na.rm = TRUE)),
    `Duur stilstand (min)` = sprintf("%.0f", 10 * median(dg$ca10, na.rm = TRUE)), `ECC (min)` = sprintf("%.0f", 30 * median(dg$cpb30, na.rm = TRUE)),
    `Klem (min)` = sprintf("%.0f", 30 * median(dg$clamp30, na.rm = TRUE)))
  for (e in names(EXPO)) {
    de <- dg[!is.na(get(e))]; if (nrow(de) < 100) next
    de[, xbar := mean(get(e)) * as.numeric(EXPO[[e]][3]), by = centrum]
    for (v in names(OUTS)) {
      x <- de[!is.na(get(v)) & year <= end_of(v)]; lin <- v == "log_los"; ev <- if (lin) NA_integer_ else sum(x[[v]] == 1)
      row <- data.table(Analyse = V, Periode = per, Groep = g, Blootstelling = EXPO[[e]][1], Tussen = EXPO[[e]][2], Uitkomst = OUTS[[v]], n = nrow(x), Events = ev)
      if ((!lin && (ev < 20 || nrow(x) - ev < 20)) || nrow(x) < 100 || uniqueN(x[[e]]) < 2) {
        RES[[length(RES) + 1]] <- cbind(row, Ruw = "-", `P ` = "-", Patienten = "-", `P  ` = "-", `Binnen centrum` = "-", `P   ` = "-", `Tussen centra` = "-", `P    ` = "-"); next }
      adj <- keep(ADJ, x); fa <- function(t) as.formula(paste(v, "~", paste(t, collapse = " + ")))
      xc <- x[complete.cases(x[, intersect(c(all.vars(fa(c(e, adj))), "centrum"), names(x)), with = FALSE])]
      a0 <- fit(fa(e), x, e, lin, FALSE); a1 <- fit(fa(c(e, adj)), xc, e, lin, FALSE)
      a2 <- fit(fa(c(e, adj, "factor(centrum)")), xc, e, lin, TRUE); a3 <- fit(fa(c("xbar", adj)), xc, "xbar", lin, TRUE)
      RES[[length(RES) + 1]] <- cbind(row, Ruw = a0[1], `P ` = a0[2], Patienten = a1[1], `P  ` = a1[2], `Binnen centrum` = a2[1], `P   ` = a2[2], `Tussen centra` = a3[1], `P    ` = a3[2])
    }
  }
} }
RES <- rbindlist(RES); DESC <- rbindlist(DESC)
# ---- Perfusion practice per period (isolated arch operations), with a test for trend over the years ----
dp <- d0[isolated == TRUE & year >= PMIN & year <= P1]
dp[, periode := cut(year, c(2012, 2016, 2020, 2024), c("2013-2016", "2017-2020", "2021-2024"))]
dp[, `:=`(temp_known = as.numeric(!is.na(temp_min)), warm28 = fifelse(is.na(temp_min), NA_real_, as.numeric(temp_min > 28)), ca_dur = ca10 * 10, cpb = cpb30 * 30, clamp = clamp30 * 30,
          ca40 = fifelse(is.na(ca10), NA_real_, as.numeric(ca10 >= 4)))]
PC <- c(temp_min = "Nadirtemperatuur (C)", ca_dur = "Duur circulatiestilstand (min)", cpb = "ECC-duur (min)", clamp = "Klemtijd (min)")
PB <- c(temp_known = "Temperatuur geregistreerd", deep = "Diepe hypothermie (<=20 C)", warm28 = "Nadir >28 C", arrest = "Circulatiestilstand", ca40 = "Stilstand >=40 min", hybrid_fet = "FET / hybride")
PB <- PB[names(PB) %in% names(dp)]
trend <- function(v, x, lin) tryCatch({ if (uniqueN(x[[v]]) < 2) return(c("-", "-")); m <- suppressWarnings(if (lin) lm(as.formula(paste(v, "~ year")), x) else glm(as.formula(paste(v, "~ year")), binomial, x))
  r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r <- r[r$Coef == "year", ]; tq <- qt(.975, r$df_Satt)
  c(if (lin) sprintf("%+.2f (%+.2f tot %+.2f)", r$beta, r$beta - tq * r$SE, r$beta + tq * r$SE) else sprintf("OR %.2f (%.2f-%.2f)", exp(r$beta), exp(r$beta - tq * r$SE), exp(r$beta + tq * r$SE)), fp(r$p_Satt)) },
  error = function(e) c("-", "-"))
PER <- rbindlist(lapply(group_labels("D1"), function(g) { x <- dp[grp == g]
  rbind(data.table(Groep = g, Kenmerk = "Patienten", `2013-2024` = as.character(nrow(x)), t(setNames(as.character(table(x$periode)), levels(x$periode))), `Per jaar` = "", P = ""),
    rbindlist(lapply(names(PC), function(v) { xx <- x[!is.na(get(v))]; tr <- trend(v, xx, TRUE)
      data.table(Groep = g, Kenmerk = PC[[v]], `2013-2024` = sprintf("%.1f [%.1f-%.1f]", median(xx[[v]]), quantile(xx[[v]], .25), quantile(xx[[v]], .75)),
                 t(sapply(levels(x$periode), function(l) { z <- xx[periode == l][[v]]; if (!length(z)) "-" else sprintf("%.1f [%.1f-%.1f]", median(z), quantile(z, .25), quantile(z, .75)) })), `Per jaar` = tr[1], P = tr[2]) })),
    rbindlist(lapply(names(PB), function(v) { xx <- x[!is.na(get(v))]; tr <- trend(v, xx, FALSE)
      data.table(Groep = g, Kenmerk = PB[[v]], `2013-2024` = sprintf("%d/%d (%.1f)", sum(xx[[v]] == 1), nrow(xx), 100 * mean(xx[[v]] == 1)),
                 t(sapply(levels(x$periode), function(l) { z <- xx[periode == l][[v]]; if (!length(z)) "-" else sprintf("%d/%d (%.1f)", sum(z == 1), length(z), 100 * mean(z == 1)) })), `Per jaar` = tr[1], P = tr[2]) }))) }))
write_out(PER, SUB, "practice_by_period")
# ---- Variation between centres (centres with >= 10 patients; lowest, median and highest centre value) ----
VAR <- rbindlist(lapply(group_labels("D1"), function(g) { x <- dp[grp == g]
  rbind(rbindlist(lapply(names(PC), function(v) { z <- x[!is.na(get(v)), .(n = .N, val = as.numeric(median(get(v)))), by = centrum][n >= 10]
      pv <- tryCatch(kruskal.test(x[!is.na(get(v))][[v]], factor(x[!is.na(get(v))]$centrum))$p.value, error = function(e) NA_real_)
      data.table(Groep = g, Kenmerk = paste(PC[[v]], "- mediaan per centrum"), Centra = nrow(z), Laagste = sprintf("%.1f", min(z$val)), Mediaan = sprintf("%.1f", median(z$val)), Hoogste = sprintf("%.1f", max(z$val)), `P verschil tussen centra` = fp(pv)) })),
    rbindlist(lapply(setdiff(names(PB), "temp_known"), function(v) { z <- x[!is.na(get(v)), .(n = .N, val = 100 * mean(get(v))), by = centrum][n >= 10]
      pv <- tryCatch(suppressWarnings(chisq.test(table(x[!is.na(get(v))]$centrum, x[!is.na(get(v))][[v]]))$p.value), error = function(e) NA_real_)
      data.table(Groep = g, Kenmerk = paste(PB[[v]], "- % per centrum"), Centra = nrow(z), Laagste = sprintf("%.0f%%", min(z$val)), Mediaan = sprintf("%.0f%%", median(z$val)), Hoogste = sprintf("%.0f%%", max(z$val)), `P verschil tussen centra` = fp(pv)) }))) }))
write_out(VAR, SUB, "variation_between_centres")
# ---- Crude outcomes by temperature category and by duration of circulatory arrest ----
CO <- c(opmort = "Operatieve sterfte", d1y = "Eenjaarssterfte", stroke_def = "Beroerte met restverschijnselen", renal = "Nierfalen", gi = "GI-complicatie", vent24 = "Beademing >24 uur")
CO <- CO[names(CO) %in% names(dp)]
dp[, tcat := cut(temp_min, c(-Inf, 20, 24, 28, Inf), c("<=20 C", "20.1-24 C", "24.1-28 C", ">28 C"))]
dp[, acat := fifelse(arrest == 0, "Geen stilstand", as.character(cut(ca_dur, c(0, 19.999, 29.999, 39.999, 59.999, Inf), c("<20 min", "20-29 min", "30-39 min", "40-59 min", ">=60 min"))))]
dp[, acat := factor(acat, c("Geen stilstand", "<20 min", "20-29 min", "30-39 min", "40-59 min", ">=60 min"))]
dp[, tk := factor(fifelse(is.na(temp_min), "Temperatuur niet geregistreerd", "Temperatuur geregistreerd"))]
cell <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%d/%d (%.1f)", sum(z == 1), length(z), 100 * mean(z == 1)) }
crude <- function(by) rbindlist(lapply(group_labels("D1"), function(g) { x <- dp[grp == g & !is.na(get(by))]; if (!nrow(x)) return(NULL)
  r <- x[, c(.(n = .N), lapply(names(CO), function(v) cell(get(v)[year <= end_of(v)]))), by = by][order(get(by))]
  setnames(r, c("Categorie", "n", unname(CO))); r[, Categorie := as.character(Categorie)][, n := as.character(n)]
  pr_ <- as.data.table(c(list(Categorie = "P (chi2)", n = ""), setNames(lapply(names(CO), function(v) { xx <- x[!is.na(get(v)) & year <= end_of(v)]
    fp(tryCatch(suppressWarnings(chisq.test(table(droplevels(factor(xx[[by]])), xx[[v]]))$p.value), error = function(e) NA_real_)) }), unname(CO))))
  cbind(Groep = g, rbind(r, pr_)) }))
CR_T <- crude("tcat"); CR_A <- crude("acat")
write_out(CR_T, SUB, "crude_outcomes_by_temperature"); write_out(CR_A, SUB, "crude_outcomes_by_arrest_duration")
# ---- Patients with and without a recorded temperature ----
TK <- rbindlist(lapply(group_labels("D1"), function(g) { x <- dp[grp == g]
  r <- x[, .(n = .N, Leeftijd = sprintf("%.0f [%.0f-%.0f]", median(age, na.rm = TRUE), quantile(age, .25, na.rm = TRUE), quantile(age, .75, na.rm = TRUE)),
             `EuroSCORE II` = sprintf("%.1f [%.1f-%.1f]", median(euroscore2, na.rm = TRUE), quantile(euroscore2, .25, na.rm = TRUE), quantile(euroscore2, .75, na.rm = TRUE)),
             Circulatiestilstand = cell(arrest), `Operatieve sterfte` = cell(opmort), Eenjaarssterfte = cell(d1y[year <= end_of("d1y")]),
             `2013-2016` = sum(periode == "2013-2016"), `2017-2020` = sum(periode == "2017-2020"), `2021-2024` = sum(periode == "2021-2024")), by = .(Temperatuur = tk)][order(Temperatuur)]
  pw <- function(v) fp(tryCatch(wilcox.test(x[[v]] ~ x$tk)$p.value, error = function(e) NA_real_))
  pq <- function(y, sub = rep(TRUE, nrow(x))) if (uniqueN(x$tk[sub]) < 2) "-" else fp(tryCatch(suppressWarnings(chisq.test(table(x$tk[sub], y[sub]))$p.value), error = function(e) NA_real_))
  r[, Temperatuur := as.character(Temperatuur)][, n := as.character(n)]
  pr_ <- data.table(Temperatuur = "P", n = "", Leeftijd = pw("age"), `EuroSCORE II` = pw("euroscore2"), Circulatiestilstand = pq(x$arrest), `Operatieve sterfte` = pq(x$opmort),
                    Eenjaarssterfte = pq(x$d1y, x$year <= end_of("d1y")), `2013-2016` = pq(as.character(x$periode)), `2017-2020` = "", `2021-2024` = "")
  cbind(Groep = g, rbind(r[, `:=`(`2013-2016` = as.character(`2013-2016`), `2017-2020` = as.character(`2017-2020`), `2021-2024` = as.character(`2021-2024`))], pr_)) }))
write_out(TK, SUB, "temperature_recorded_or_not")
# ---- Curves: case-mix standardised mortality (%) against nadir temperature and against arrest duration ----
# Restricted cubic spline (3 knots); adjusted for age, sex, logit EuroSCORE II and previous cardiac surgery; once with the centre
# ignored and once within centres (centre fixed effect). 95% interval from a bootstrap of centres (ARCH_CURVE_BOOT, default 200).
B_CURVE <- as.integer(Sys.getenv("ARCH_CURVE_BOOT", "200")); set.seed(CONFIG$seed)
rcs_basis <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("cs", seq_len(ncol(m))); m }
std_curve <- function(x, v, xv, kn, at, fe) { B <- rcs_basis(x[[xv]], kn); x <- copy(x)[, (colnames(B)) := as.data.table(B)]
  rhs <- c(colnames(B), keep(BASE, x), if (fe && uniqueN(x$centrum) > 1) "factor(centrum)")
  m <- suppressWarnings(glm(as.formula(paste(v, "~", paste(rhs, collapse = " + "))), binomial, x))
  vapply(at, function(a) { nd <- copy(x); Bn <- rcs_basis(rep(a, nrow(nd)), kn); nd[, (colnames(Bn)) := as.data.table(Bn)]; mean(predict(m, nd, type = "response")) }, 0) }
CM <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte"); CM <- CM[names(CM) %in% names(dp)]
CX <- list(temp_min = list("Nadirtemperatuur (C)", seq(16, 32, 2)), ca_dur = list("Duur circulatiestilstand (min)", seq(10, 80, 10)))
CUR <- list(); CURP <- list()
for (g in group_labels("D1")) for (xv in names(CX)) for (v in names(CM)) {
  x <- dp[grp == g & !is.na(get(xv)) & !is.na(get(v)) & year <= end_of(v)]
  x <- x[complete.cases(x[, intersect(c(all.vars(as.formula(paste("~", paste(BASE, collapse = " + ")))), "centrum"), names(x)), with = FALSE])]
  if (sum(x[[v]] == 1) < 30) next
  kn <- unique(as.numeric(quantile(x[[xv]], c(.10, .50, .90)))); if (length(kn) < 3) next
  at <- CX[[xv]][[2]]; at <- at[at >= quantile(x[[xv]], .05) & at <= quantile(x[[xv]], .95)]; if (length(at) < 2) next
  log_msg("Curve: ", g, " / ", xv, " / ", v, " (", B_CURVE, " bootstrap replicates)")
  idx <- split(seq_len(nrow(x)), x$centrum)
  for (fe in c(FALSE, TRUE)) { est <- tryCatch(std_curve(x, v, xv, kn, at, fe), error = function(e) rep(NA_real_, length(at)))
    pp <- tryCatch({ Bx <- rcs_basis(x[[xv]], kn); xm <- copy(x)[, (colnames(Bx)) := as.data.table(Bx)]
      mm <- suppressWarnings(glm(as.formula(paste(v, "~", paste(c(colnames(Bx), keep(BASE, xm), if (fe) "factor(centrum)"), collapse = " + "))), binomial, xm))
      Vm <- clubSandwich::vcovCR(mm, cluster = xm$centrum, type = "CR2")
      c(clubSandwich::Wald_test(mm, constraints = clubSandwich::constrain_zero(colnames(Bx)), vcov = Vm, test = "HTZ")$p_val,
        clubSandwich::Wald_test(mm, constraints = clubSandwich::constrain_zero(colnames(Bx)[-1]), vcov = Vm, test = "HTZ")$p_val) }, error = function(e) c(NA_real_, NA_real_))
    CURP[[length(CURP) + 1]] <- data.table(Groep = g, Blootstelling = CX[[xv]][[1]], Uitkomst = CM[[v]], Analyse = if (fe) "Binnen centrum" else "Patienten (centrum genegeerd)",
      n = nrow(x), Events = sum(x[[v]] == 1), `P verband` = fp(pp[1]), `P niet-lineair` = fp(pp[2]))
    bs <- t(vapply(seq_len(B_CURVE), function(i) { rows <- unlist(idx[sample(names(idx), length(idx), replace = TRUE)], use.names = FALSE); xb <- x[rows]
      tryCatch(std_curve(xb, v, xv, kn, at, fe), error = function(e) rep(NA_real_, length(at))) }, numeric(length(at))))
    CUR[[length(CUR) + 1]] <- data.table(Groep = g, Blootstelling = CX[[xv]][[1]], Uitkomst = CM[[v]], Analyse = if (fe) "Binnen centrum" else "Patienten (centrum genegeerd)",
      n = nrow(x), Events = sum(x[[v]] == 1), Waarde = at, `Sterfte %` = sprintf("%.1f", 100 * est),
      `95%-interval` = sprintf("%.1f-%.1f", 100 * apply(bs, 2, quantile, .025, na.rm = TRUE), 100 * apply(bs, 2, quantile, .975, na.rm = TRUE))) }
}
CUR <- rbindlist(CUR); if (nrow(CUR)) write_out(CUR, SUB, "curves_standardised_mortality")
CURP <- rbindlist(CURP); if (nrow(CURP)) write_out(CURP, SUB, "curves_p_values")
CURW <- if (nrow(CUR)) dcast(CUR[, .(Groep, Blootstelling, Analyse, Waarde, Uitkomst, cel = paste0(`Sterfte %`, " (", `95%-interval`, ")"))],
                             Groep + Blootstelling + Analyse + Waarde ~ Uitkomst, value.var = "cel")[, c("Groep", "Blootstelling", "Analyse", "Waarde", intersect(unname(CM), unique(CUR$Uitkomst))), with = FALSE] else NULL
write_out(RES, SUB, "associations_four_ways"); write_out(DESC, SUB, "description")
pr <- function(x) capture.output(print(x, nrows = 500, row.names = FALSE, class = FALSE))
out <- c(sprintf("ARTIKEL 3: PERFUSIE EN UITKOMST (D1) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
         "A. PERFUSIEPRAKTIJK 2013-2024 EN PER PERIODE (geisoleerde boogoperaties; trend per jaar, CR2)", pr(PER), "",
         "B. VARIATIE TUSSEN CENTRA, 2013-2024", pr(VAR), "",
         "C. RUWE UITKOMSTEN PER TEMPERATUURCATEGORIE, 2013-2024: n/N (%)", pr(CR_T), "",
         "D. RUWE UITKOMSTEN PER DUUR VAN DE CIRCULATIESTILSTAND, 2013-2024: n/N (%)", pr(CR_A), "",
         "E. PATIENTEN MET EN ZONDER GEREGISTREERDE TEMPERATUUR, 2013-2024", pr(TK), "",
         "F. CURVES: GESTANDAARDISEERDE STERFTE % (95%-INTERVAL) NAAR TEMPERATUUR EN DUUR VAN DE STILSTAND, 2013-2024", if (is.null(CURW)) "(geen rijen)" else pr(CURW), "",
         "G. CURVES: P-WAARDEN (CR2; verband = enig verband met de sterfte; niet-lineair = afwijking van een rechte lijn)", if (nrow(CURP)) pr(CURP) else "(geen rijen)", "")
for (V in seq_along(VARIANTS)) {
  out <- c(out, strrep("=", 120), VARIANTS[[V]]$name, strrep("=", 120), "", "0. Beschrijving", pr(DESC[Analyse == V, !"Analyse"]), "")
  for (per in unique(RES$Periode)) for (g in unique(RES$Groep)) {
    out <- c(out, strrep("#", 40), sprintf("%s  -  %s", toupper(g), per), strrep("#", 40), "")
    for (b in unique(RES$Blootstelling)) { t <- RES[Analyse == V & Periode == per & Groep == g & Blootstelling == b]; if (!nrow(t)) next
      out <- c(out, sprintf("%s   (tussen centra: %s)", b, t$Tussen[1]), pr(t[, !c("Analyse", "Periode", "Groep", "Blootstelling", "Tussen")]), "") }
  }
}
f_out <- file.path(out_dir(SUB), "overzicht_artikel3.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
