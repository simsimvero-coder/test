# =============================================================================
# artikel3_alles.R - ONE file: paper 3 (perfusion strategy and outcome), main settings:
# isolated arch operations (without concomitant CABG or mitral, tricuspid or pulmonary
# valve surgery; aortic valve allowed), groups D1, adjustment for age, sex, logit
# EuroSCORE II and previous cardiac surgery. It contains five scripts, writes them into
# the project folder (an existing, different version is first copied to the folder
# oude_scripts_<date>), runs each in a fresh R process and puts the overviews together
# in artikel3_resultaten.txt.
#   1. artikel3_overzicht.R    practice per period, variation between centres, crude
#                              outcomes, and each association four ways (crude, patients,
#                              within centre, between centres); four sensitivity analyses
#   2. temp_arrest.R           four strategies: circulatory arrest yes/no x cold/warm
#   3. temp_binnen_centrum.R   who is operated colder than usual in the own centre, and
#                              what remains after stepwise adjustment
#   4. temperatuur_uitkomst.R  temperature categories, smooth curve, long-term survival
#   5. artikel3_vervolg.R      patients without arrest, late deaths, warm and stroke, arrest
#                              duration by temperature, complete centre-years, subgroups,
#                              combined distal organ outcome, broader adjustment
# Needs: the v36 project folder in which run_v36.R has been run (data/derived exists).
# Use in RGui:   source(file.choose())   and choose this file.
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
cat("==== Artikel 3: perfusie en uitkomst, geisoleerde boogoperaties ====\nProjectmap:", getwd(), "\n")
Sys.setenv(ARCH_A3 = "1", ARCH_METHODS = "complete_case", ARCH_MISSING = "complete_case", ARCH_VOLUME_BOOT = Sys.getenv("ARCH_VOLUME_BOOT", "500"))
.na_flag <- function(n) { v <- exists(n, envir = globalenv()) && isTRUE(get(n, envir = globalenv())); if (exists(n, envir = globalenv())) rm(list = n, envir = globalenv()); v }
.na_snel <- .na_flag("SNEL"); .na_fresh <- .na_flag("OPNIEUW")
.na_code <- list()
.na_code[["artikel3_overzicht.R"]] <- r"-----(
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
)-----"
.na_code[["temp_arrest.R"]] <- r"-----(
# =============================================================================
# temp_arrest.R  (standalone; run after run_all.R)   Paper 3, exploratory.
# Nadir temperature and outcome in patients WITH and WITHOUT circulatory arrest.
# The main temperature models pool both; the arrest-duration analyses leave out
# patients without arrest. This script looks at them explicitly.
# For all patients and for the two groups of each definition (D1, D2, D3):
#   0. Who are the patients without circulatory arrest? Number per period and per
#      centre, case mix, procedure, perfusion times; and a check of the registration
#      (arrest = no but an arrest duration recorded).
#   A. Four strategies: arrest no/yes x nadir temperature above / at or below a cut-off
#      (24 C and 28 C): numbers, crude outcomes, CPB and cross-clamp time.
#      A = arrest + colder, B = arrest + warmer, C = no arrest + colder, D = no arrest + warmer.
#   B. Colder (<=24 vs >24 C) within no arrest and within arrest, with the
#      interaction test. Adjusted for age (spline), sex, logit EuroSCORE II, previous
#      cardiac surgery and year (acute presentation in "All"); CR2 by centre. Also
#      with centre as fixed effect. Only when there are >= 20 events in total and
#      >= 8 events in the patients without arrest; otherwise descriptive only.
#   C. Temperature per 2 C lower within patients without arrest (reduced adjustment:
#      age, sex, logit EuroSCORE II), when >= 20 events.
#   D. CPB time per 2 C lower nadir temperature (minutes), within no arrest and
#      within arrest, adjusted for case mix and procedure; CR2.
# All of this is exploratory and observational. Without arrest, patients are few and
# may have had a different operation. Output: results/complete_case/temp_arrest/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) setwd(dirname(file.choose()))
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(splines) })
# Paper 3 main settings (ARCH_A3=1): isolated arch operations (without concomitant CABG or mitral, tricuspid or pulmonary
# valve surgery; aortic valve surgery allowed) and adjustment for age, sex, logit EuroSCORE II and previous cardiac surgery only.
A3 <- identical(Sys.getenv("ARCH_A3", "0"), "1")
a3_isolated <- function(d) { miss <- setdiff(c("conc_cabg", "mklepchir", "tklepchir", "pklepchir"), names(d))
  if (length(miss)) stop("ARCH_A3: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
  is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
  d[!(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir))] }
YEAR <- if (A3) NULL else "year_c"
SUB <- if (A3) "temp_arrest_isolated" else "temp_arrest"; options(width = 230)
log_msg("Start temp_arrest")
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])[!is.na(acute)]
if (A3) d0 <- a3_isolated(d0)
d0[, centrum := as.character(centrum)]
CUTS <- c(24, 28)          # two splits: <=24 vs >24 C, and <=28 vs >28 C (mild hypothermia / normothermia)
d0[, `:=`(arrest = as.integer(circ_arrest_b), tlow2 = -temp_min / 2,
          cpb = fifelse(ecc_min > 0, ecc_min, NA_real_), period = cut(year, c(2012, 2016, 2020, 2024), c("2013-2016", "2017-2020", "2021-2024")))]
d0[, noarrest := 1L - arrest]
OUTS <- c(dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality", stroke_def = "Stroke with deficit",
          renal = "Renal failure", gi = "GI complication", vent24 = "Ventilation >24 h", major_compl = "Major complication",
          comp_primary = "Primary composite")
OUTS <- OUTS[names(OUTS) %in% names(d0)]
end_of <- function(v) if (v == "d1y") CONFIG$d1y_last_year else max(CONFIG$study_years)
med <- function(x) if (all(is.na(x))) NA_character_ else sprintf("%.0f [%.0f-%.0f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pc <- function(x) { x <- x[!is.na(x)]; if (!length(x)) NA_character_ else sprintf("%d/%d (%.1f)", sum(x == 1), length(x), 100 * mean(x == 1)) }
keep <- function(t, d) t[vapply(t, function(x) { v <- all.vars(as.formula(paste("~", x)))
  all(v %in% names(d)) && all(vapply(v, function(z) uniqueN(d[[z]][!is.na(d[[z]])]) > 1, logical(1))) }, logical(1))]
cc <- function(d, f) d[complete.cases(d[, intersect(c(all.vars(f), "centrum"), names(d)), with = FALSE])]
cr2 <- function(f, d, term) tryCatch({ m <- suppressWarnings(glm(f, binomial, d))
  ct <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite"); ct <- ct[ct$Coef == term, ]; tq <- qt(.975, ct$df_Satt)
  data.table(or = exp(ct$beta), lower = exp(ct$beta - tq * ct$SE), upper = exp(ct$beta + tq * ct$SE), p = ct$p_Satt, df = ct$df_Satt) },
  error = function(e) data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, df = NA_real_))
ci <- function(r) ifelse(is.na(r$or), "-", sprintf("%.2f (%.2f-%.2f)", r$or, r$lower, r$upper))

GR <- list(All = d0)
for (def in names(GROUP_DEFS)) { gg <- group_of(d0, def); for (l in group_labels(def)) GR[[paste(def, l)]] <- d0[gg %in% l] }
if ("D3 Elective" %in% names(GR)) { GR[["D2/D3 Elective"]] <- GR[["D3 Elective"]]; GR[["D2 Elective"]] <- NULL; GR[["D3 Elective"]] <- NULL }   # same group

S0 <- list(); S0c <- list(); A <- list(); B <- list(); C <- list(); D <- list(); A2 <- list(); A3 <- list(); A3n <- list()
KOUD_ONDER <- as.numeric(Sys.getenv("ARCH_KOUD", "20")); WARM_BOVEN <- as.numeric(Sys.getenv("ARCH_WARM", "28"))     # cold: nadir <= 20 C; warm: nadir > 28 C
T3LAB <- c(sprintf("koud (<=%g C)", KOUD_ONDER), sprintf("midden (>%g-%g C)", KOUD_ONDER, WARM_BOVEN), sprintf("warm (>%g C)", WARM_BOVEN))
S6LAB <- c(paste("Stilstand,", T3LAB), paste("Geen stilstand,", T3LAB))
for (g in names(GR)) {
  d <- GR[[g]][!is.na(arrest)]
  log_msg(g, ": ", nrow(d), " patients, ", sum(d$arrest == 0), " without arrest")
  # ---- 0. who are the patients without arrest ----
  S0[[g]] <- rbindlist(lapply(list("No arrest" = d[arrest == 0], "Arrest" = d[arrest == 1]), function(x) data.table(
    n = nrow(x), temperature_recorded = sum(!is.na(x$temp_min)), arrest_duration_recorded_above_0 = sum(x$ca_min > 0, na.rm = TRUE),
    p_2013_2016 = sum(x$period == "2013-2016"), p_2017_2020 = sum(x$period == "2017-2020"), p_2021_2024 = sum(x$period == "2021-2024"),
    age = med(x$age), euroscore2 = med(x$euroscore2), acute = pc(x$acute), previous_cardiac_surgery = pc(x$prior_cs),
    root = pc(x$root_inv), descending = pc(x$desc_inv), fet_hybrid = pc(x$hybrid_fet), valve = pc(x$conc_valve), cabg = pc(x$conc_cabg),
    nadir_temp = med(x$temp_min), cpb_min = med(x$cpb), clamp_min = med(x$aox_min), in_hospital_mortality = pc(x$dzh))), idcol = "arrest")[, group := g]
  pcn <- d[, .(n = .N, no_arrest = sum(arrest == 0)), by = centrum][, pct := 100 * no_arrest / n]
  S0c[[g]] <- data.table(group = g, centres = nrow(pcn), centres_with_5_or_more_without_arrest = sum(pcn$no_arrest >= 5),
                         pct_without_arrest_min = min(pcn$pct), pct_median = median(pcn$pct), pct_max = max(pcn$pct),
                         share_of_no_arrest_in_largest_3_centres = 100 * sum(sort(pcn$no_arrest, decreasing = TRUE)[1:3]) / sum(pcn$no_arrest))
  for (cut in CUTS) {
  d[, cold := fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= cut))]
  d[, g4 := factor(fcase(arrest == 0 & cold == 0, sprintf("D No arrest, >%d C", cut), arrest == 0 & cold == 1, sprintf("C No arrest, <=%d C", cut),
                         arrest == 1 & cold == 0, sprintf("B Arrest, >%d C", cut), arrest == 1 & cold == 1, sprintf("A Arrest, <=%d C", cut)))]
  dt <- d[!is.na(g4)]
  for (v in names(OUTS)) {
    x <- dt[!is.na(get(v)) & year <= end_of(v)]
    # ---- A. four groups ----
    A[[length(A) + 1]] <- x[, .(group = g, cut = cut, outcome = v, n = .N, events = sum(get(v) == 1), pct = 100 * mean(get(v) == 1),
                                cpb_median = as.numeric(median(cpb, na.rm = TRUE)), clamp_median = as.numeric(median(aox_min, na.rm = TRUE))), by = g4][order(g4)]
    # ---- A2. four strategies against each other: adjusted OR versus A (arrest + colder), CR2; overall test of the four groups ----
    if (sum(x[[v]] == 1) >= 20 && uniqueN(x$g4) >= 2) {
      adj2 <- keep(c(YEAR, covar_terms(COVARS_M1, specs), if (g == "All") "acute"), x)
      x[, s4 := factor(substr(as.character(g4), 1, 1), c("A", "B", "C", "D"))]; x[, s4 := droplevels(s4)]
      f4 <- as.formula(paste(v, "~ s4 +", paste(adj2, collapse = " + "))); x4 <- cc(x, f4)
      ev4 <- x4[, .(n = .N, ev = sum(get(v) == 1)), by = s4]
      p_all <- if (any(ev4$ev < 5)) NA_real_ else tryCatch({ m4 <- suppressWarnings(glm(f4, binomial, x4)); cf <- grep("^s4", names(coef(m4)), value = TRUE)
        clubSandwich::Wald_test(m4, constraints = clubSandwich::constrain_zero(cf), vcov = clubSandwich::vcovCR(m4, cluster = x4$centrum, type = "CR2"), test = "HTZ")$p_val }, error = function(e) NA_real_)
      for (lv in setdiff(levels(x4$s4), "A")) { e <- ev4[s4 == lv]; r <- if ("A" %in% levels(x4$s4) && nrow(e) && e$ev >= 5 && ev4[s4 == "A", ev] >= 5) cr2(f4, x4, paste0("s4", lv)) else data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, df = NA_real_)
        A2[[length(A2) + 1]] <- data.table(group = g, cut = cut, outcome = OUTS[[v]], strategy = levels(dt$g4)[substr(levels(dt$g4), 1, 1) == lv][1], n = e$n, events = e$ev,
          or_vs_A_arrest_colder = ci(r), p = signif(r$p, 3), p_four_groups = signif(p_all, 3)) }
    }
    # ---- B. cold within no arrest / within arrest, interaction ----
    ev_no <- sum(x[arrest == 0][[v]] == 1)
    if (sum(x[[v]] == 1) >= 20 && ev_no >= 8 && uniqueN(x[arrest == 0, cold]) == 2) for (set in c("case mix", "case mix + centre")) {
      adj <- keep(c(YEAR, covar_terms(COVARS_M1, specs), if (g == "All") "acute"), x); if (set != "case mix") adj <- c(adj, "factor(centrum)")
      f1 <- as.formula(paste(v, "~ cold * arrest +", paste(adj, collapse = " + ")))          # 'cold' = effect without arrest
      f2 <- as.formula(paste(v, "~ cold * noarrest +", paste(adj, collapse = " + ")))        # 'cold' = effect with arrest
      xx <- cc(x, f1); r1 <- cr2(f1, xx, "cold"); r2 <- cr2(f2, xx, "cold"); ri <- cr2(f1, xx, "cold:arrest")
      B[[length(B) + 1]] <- data.table(group = g, cut = cut, outcome = v, adjustment = set, n = nrow(xx), events = sum(xx[[v]] == 1),
        n_no_arrest = sum(xx$arrest == 0), events_no_arrest = sum(xx[arrest == 0][[v]] == 1),
        or_cold_no_arrest = ci(r1), df_no_arrest = round(r1$df, 1), or_cold_arrest = ci(r2), ratio_of_or = ci(ri), p_interaction = signif(ri$p, 3))
    }
    # ---- C. continuous temperature within no arrest ----
    xn <- x[arrest == 0 & !is.na(temp_min)]
    if (cut == CUTS[1] && sum(xn[[v]] == 1) >= 20) { f <- as.formula(paste(v, "~ tlow2 +", paste(keep(covar_terms(COVARS_REDUCED, specs), xn), collapse = " + ")))
      xx <- cc(xn, f); r <- cr2(f, xx, "tlow2")
      C[[length(C) + 1]] <- data.table(group = g, outcome = v, n = nrow(xx), events = sum(xx[[v]] == 1), centres = uniqueN(xx$centrum),
                                       or_per_2C_lower = ci(r), p = signif(r$p, 3), df = round(r$df, 1)) }
  }
  }
  # ---- A3. Strategies with cold = nadir at or below KOUD_ONDER and warm = nadir above WARM_BOVEN (the rest = middle) ----
  d[, t3 := fcase(temp_min <= KOUD_ONDER, 1L, temp_min > WARM_BOVEN, 3L, !is.na(temp_min), 2L)]
  d[, s6 := factor(fifelse(is.na(t3), NA_integer_, (1L - arrest) * 3L + t3), 1:6, S6LAB)]
  A3n[[g]] <- data.table(group = g, kenmerk = c(sprintf("Nadir precies %g C", KOUD_ONDER), sprintf("Nadir precies %g C", WARM_BOVEN), "Temperatuur niet geregistreerd"),
                         n = c(sum(d$temp_min == KOUD_ONDER, na.rm = TRUE), sum(d$temp_min == WARM_BOVEN, na.rm = TRUE), sum(is.na(d$temp_min))))
  for (v in names(OUTS)) { x <- d[!is.na(s6) & !is.na(get(v)) & year <= end_of(v)]; if (!nrow(x)) next
    adj3 <- keep(c(YEAR, covar_terms(COVARS_M1, specs), if (g == "All") "acute"), x); x[, s6 := droplevels(s6)]
    f6 <- as.formula(paste(v, "~ s6 +", paste(adj3, collapse = " + "))); x6 <- cc(x, f6); ev6 <- x6[, .(ev = sum(get(v) == 1)), by = s6]
    ok <- sum(x6[[v]] == 1) >= 20 && S6LAB[1] %in% levels(x6$s6) && nrow(ev6[s6 == S6LAB[1]]) && ev6[s6 == S6LAB[1], ev] >= 5
    p_all <- if (!ok || any(ev6$ev < 5)) NA_real_ else tryCatch({ m6 <- suppressWarnings(glm(f6, binomial, x6)); cf <- grep("^s6", names(coef(m6)), value = TRUE)
      clubSandwich::Wald_test(m6, constraints = clubSandwich::constrain_zero(cf), vcov = clubSandwich::vcovCR(m6, cluster = x6$centrum, type = "CR2"), test = "HTZ")$p_val }, error = function(e) NA_real_)
    for (lv in levels(x$s6)) { e <- ev6[s6 == lv]
      r <- if (lv == S6LAB[1]) NULL else if (ok && nrow(e) && e$ev >= 5) cr2(f6, x6, paste0("s6", lv)) else data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, df = NA_real_)
      A3[[length(A3) + 1]] <- data.table(group = g, uitkomst = OUTS[[v]], strategie = lv, `n/N (%)` = pc(x[s6 == lv][[v]]),
        `OR t.o.v. stilstand + koud` = if (is.null(r)) "referentie" else ci(r), P = if (is.null(r)) NA_real_ else signif(r$p, 3), `P alle strategieen` = signif(p_all, 3)) }
  }
  # ---- D. CPB time per 2 C lower ----
  for (a in 0:1) { x <- d[arrest == a & !is.na(cpb) & !is.na(temp_min)]; if (nrow(x) < 50) next
    adj <- keep(c(YEAR, covar_terms(COVARS_M1, specs), if (g == "All") "acute", "root_inv", "desc_inv", "conc_valve", "conc_cabg", "hybrid_fet"), x)
    f <- as.formula(paste("cpb ~ tlow2 +", paste(adj, collapse = " + "))); xx <- cc(x, f)
    r <- tryCatch({ ct <- clubSandwich::coef_test(lm(f, xx), vcov = "CR2", cluster = xx$centrum, test = "Satterthwaite"); ct <- ct[ct$Coef == "tlow2", ]
      tq <- qt(.975, ct$df_Satt); sprintf("%.1f (%.1f to %.1f); P=%.3f", ct$beta, ct$beta - tq * ct$SE, ct$beta + tq * ct$SE, ct$p_Satt) }, error = function(e) "-")
    D[[length(D) + 1]] <- data.table(group = g, arrest = c("No arrest", "Arrest")[a + 1], n = nrow(xx), cpb_minutes_per_2C_lower = r) }
}
A2 <- rbindlist(A2, fill = TRUE); A3 <- rbindlist(A3, fill = TRUE); A3n <- rbindlist(A3n); if (nrow(A3)) write_out(A3, SUB, "A3_strategies_cold_below_warm_above"); S0 <- rbindlist(S0); S0c <- rbindlist(S0c); A <- rbindlist(A); B <- rbindlist(B); C <- rbindlist(C); D <- rbindlist(D)
write_out(S0, SUB, "0_patients_without_arrest"); write_out(S0c, SUB, "0b_no_arrest_per_centre"); write_out(A, SUB, "A_four_groups")
if (nrow(A2)) write_out(A2, SUB, "A2_four_groups_adjusted"); write_out(B, SUB, "B_cold_by_arrest_interaction"); write_out(C, SUB, "C_temperature_within_no_arrest"); write_out(D, SUB, "D_cpb_time_by_temperature")
A[, cell := sprintf("%.1f%% (%d/%d)", pct, events, n)]
f3 <- function(x) { x <- copy(x); num <- names(x)[vapply(x, is.double, logical(1))]; if (length(num)) x[, (num) := lapply(.SD, signif, 3), .SDcols = num]; x[] }
pr <- function(x) if (is.null(x) || !nrow(x)) "(te weinig patienten of events)" else capture.output(print(x, nrows = 500, row.names = FALSE))
out <- c(sprintf("Temperature and outcome with and without circulatory arrest (exploratory) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "")
for (g in names(GR)) {
  t0 <- S0[group == g]; tt <- data.table(variable = setdiff(names(t0), c("arrest", "group")))
  for (a in t0$arrest) tt[, (a) := unlist(lapply(variable, function(vn) as.character(t0[arrest == a][[vn]])))]
  out <- c(out, sprintf("######################## %s ########################", toupper(g)), "",
    "==== 0. Patienten zonder en met circulatoire arrest ====", pr(tt), pr(f3(S0c[group == g, !"group"])), "",
    sprintf("==== STRATEGIEEN: stilstand ja/nee x koud (<=%g C) / midden / warm (>%g C); ruwe uitkomst en gecorrigeerde OR t.o.v. stilstand + koud (CR2) ====", KOUD_ONDER, WARM_BOVEN),
    pr(if (nrow(A3)) A3[group == g, !"group"] else NULL), pr(A3n[group == g, !"group"]), "",
    unlist(lapply(CUTS, function(ct) c(sprintf("==== A. Vier strategieen bij grens %d C: ruwe uitkomst, n/N ====", ct),
      pr(dcast(A[group == g & cut == ct], g4 ~ outcome, value.var = "cell")),
      pr(unique(A[group == g & cut == ct & outcome == "dzh", .(g4, cpb_median = round(cpb_median), clamp_median = round(clamp_median))])), ""))),
    "==== A2. Vier strategieen onderling: gecorrigeerde OR ten opzichte van A (stilstand + kouder); P per strategie en P voor de vier groepen samen (CR2) ====",
    pr(if (nrow(A2)) A2[group == g, !"group"] else NULL), "",
    "==== B. Kouder (onder vs boven de grens) zonder arrest en met arrest; interactietoets (CR2) ====", pr(B[group == g, !"group"]), "",
    "==== C. Temperatuur per 2 C kouder, alleen patienten zonder arrest ====", pr(C[group == g, !"group"]), "",
    "==== D. Bypasstijd (minuten) per 2 C lagere nadirtemperatuur ====", pr(D[group == g, !"group"]), "")
}
f_out <- file.path(out_dir(SUB), "overzicht_temp_arrest.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
)-----"
.na_code[["temp_binnen_centrum.R"]] <- r"-----(
# =============================================================================
# temp_binnen_centrum.R  (standalone; run after run_all.R)   Paper 3, exploratory.
# Why do patients who are operated colder than usual in their own centre do worse?
# Exposure: nadir temperature relative to the mean of the patient's own centre
# (within the analysed group). All models contain centre as fixed effect, so the
# temperature coefficient is a pure within-centre comparison.
# For all patients and for the two groups of each definition (D1, D2, D3):
#   A. Characteristics of patients operated >= 2 C colder than their centre mean,
#      within 2 C, and >= 2 C warmer: circulatory arrest and its duration,
#      cross-clamp time, bypass time, FET, descending aorta, root, EuroSCORE II,
#      age, previous cardiac surgery, acute presentation.
#   B. The same as a regression per 2 C colder within the centre (centre fixed
#      effect and year; CR2 by centre): minutes for the times, odds ratios for the
#      procedures, ratio for EuroSCORE II.
#   C. Within-centre temperature and outcome, separately in patients WITHOUT and
#      WITH circulatory arrest: OR per 2 C colder, adjusted for age, sex and
#      EuroSCORE II (reduced set) and centre; then also for procedure; then also
#      for bypass time. Only when >= 20 events. The number of centres that carry
#      information (both events and non-events, and variation in temperature) is
#      reported.
#   D. All patients with a recorded temperature: how much of the within-centre
#      association remains after stepwise adjustment for case mix, procedure,
#      arrest (yes/no and duration), cross-clamp time and bypass time. The times
#      may lie on the causal path from cooling to outcome (cooling and rewarming
#      take time), so the last steps are a description, not a corrected effect.
# Observational: residual confounding remains possible in every step.
# Output: results/temp_within_centre/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {            # started with source(file.choose()): go to the folder of this file
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(splines) })
# Paper 3 main settings (ARCH_A3=1): isolated arch operations (without concomitant CABG or mitral, tricuspid or pulmonary
# valve surgery; aortic valve surgery allowed) and adjustment for age, sex, logit EuroSCORE II and previous cardiac surgery only.
A3 <- identical(Sys.getenv("ARCH_A3", "0"), "1")
a3_isolated <- function(d) { miss <- setdiff(c("conc_cabg", "mklepchir", "tklepchir", "pklepchir"), names(d))
  if (length(miss)) stop("ARCH_A3: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
  is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
  d[!(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir))] }
YEAR <- if (A3) NULL else "year_c"
SUB <- if (A3) "temp_within_centre_isolated" else "temp_within_centre"; options(width = 230)
log_msg("Start temp_binnen_centrum")
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])[!is.na(acute) & !is.na(temp_min)]
if (A3) d0 <- a3_isolated(d0)
d0[, centrum := as.character(centrum)]
d0[, `:=`(arrest = as.integer(circ_arrest_b), tlow2 = -temp_min / 2, cpb = fifelse(ecc_min > 0, ecc_min, NA_real_),
          clamp = fifelse(aox_min > 0, aox_min, NA_real_), ca_dur = fifelse(circ_arrest_b == 1 & ca_min > 0, ca_min, NA_real_))]
d0[, `:=`(cpb30 = cpb / 30, clamp30 = clamp / 30, ca10 = fifelse(arrest == 0, 0, ca_min / 10), log_es2 = log(pmax(euroscore2, 0.1)))]
OUTS <- c(d1y = "One-year mortality", dzh = "In-hospital mortality", d30 = "30-day mortality", renal = "Renal failure",
          vent24 = "Ventilation >24 h", stroke_def = "Stroke with deficit", major_compl = "Major complication", comp_primary = "Primary composite")
OUTS <- OUTS[names(OUTS) %in% names(d0)]
PROC <- intersect(c("root_inv", "desc_inv", "conc_valve", "conc_cabg", "hybrid_fet"), names(d0))
end_of <- function(v) if (v == "d1y") CONFIG$d1y_last_year else max(CONFIG$study_years)
med <- function(x) if (all(is.na(x))) NA_character_ else sprintf("%.0f [%.0f-%.0f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
med1 <- function(x) if (all(is.na(x))) NA_character_ else sprintf("%.1f [%.1f-%.1f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pc <- function(x) { x <- x[!is.na(x)]; if (!length(x)) NA_character_ else sprintf("%d/%d (%.1f)", sum(x == 1), length(x), 100 * mean(x == 1)) }
keep <- function(t, d) t[vapply(t, function(x) { v <- all.vars(as.formula(paste("~", x)))
  all(v %in% names(d)) && all(vapply(v, function(z) uniqueN(d[[z]][!is.na(d[[z]])]) > 1, logical(1))) }, logical(1))]
cc <- function(d, f) d[complete.cases(d[, intersect(c(all.vars(f), "centrum"), names(d)), with = FALSE])]
# coefficient of 'term' with CR2 standard error and Satterthwaite degrees of freedom
cr2 <- function(f, d, term, fam = "binomial") tryCatch({
  m <- suppressWarnings(if (fam == "binomial") glm(f, binomial, d) else lm(f, d))
  ct <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite"); ct <- ct[ct$Coef == term, ]; tq <- qt(.975, ct$df_Satt)
  data.table(est = ct$beta, lower = ct$beta - tq * ct$SE, upper = ct$beta + tq * ct$SE, p = ct$p_Satt, df = ct$df_Satt) },
  error = function(e) data.table(est = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, df = NA_real_))
ci <- function(r, ex = TRUE, dig = 2) { if (is.na(r$est)) return("-"); v <- c(r$est, r$lower, r$upper); if (ex) v <- exp(v)
  sprintf(paste0("%.", dig, "f (%.", dig, "f to %.", dig, "f)"), v[1], v[2], v[3]) }
# centres that carry information for a within-centre comparison
informative <- function(d, v) { z <- d[, .(ev = sum(get(v) == 1), ne = sum(get(v) == 0), sdt = sd(temp_min)), by = centrum]
  sum(z$ev > 0 & z$ne > 0 & !is.na(z$sdt) & z$sdt > 0) }

GR <- list(All = d0)
for (def in names(GROUP_DEFS)) { gg <- group_of(d0, def); for (l in group_labels(def)) GR[[paste(def, l)]] <- d0[gg %in% l] }
if ("D3 Elective" %in% names(GR)) { GR[["D2/D3 Elective"]] <- GR[["D3 Elective"]]; GR[["D2 Elective"]] <- NULL; GR[["D3 Elective"]] <- NULL }   # same group

A <- list(); B <- list(); C <- list(); D <- list()
for (g in names(GR)) {
  d <- copy(GR[[g]])
  d[, centre_mean := mean(temp_min), by = centrum][, dev := temp_min - centre_mean]
  d[, devcat := factor(fcase(dev <= -2, "1. >=2 C colder than centre mean", dev >= 2, "3. >=2 C warmer than centre mean", default = "2. within 2 C"))]
  log_msg(g, ": ", nrow(d), " patients with temperature, ", uniqueN(d$centrum), " centres")
  # ---- A. characteristics by deviation from the centre mean ----
  A[[g]] <- d[, .(n = .N, nadir_temp = med1(temp_min), deviation_from_centre_mean = med1(dev),
                  circulatory_arrest = pc(arrest), arrest_duration_min = med(ca_dur), clamp_min = med(clamp), cpb_min = med(cpb),
                  fet_hybrid = if ("hybrid_fet" %in% names(d)) pc(hybrid_fet) else NA_character_,
                  descending = if ("desc_inv" %in% names(d)) pc(desc_inv) else NA_character_,
                  root = if ("root_inv" %in% names(d)) pc(root_inv) else NA_character_,
                  euroscore2 = med1(euroscore2), age = med(age), previous_cardiac_surgery = pc(prior_cs), acute = pc(acute),
                  in_hospital_mortality = pc(dzh)), by = devcat][order(devcat)][, group := g]
  # ---- B. per 2 C colder within the centre ----
  cont <- c(ca_dur = "Arrest duration, minutes (patients with arrest)", clamp = "Cross-clamp time, minutes", cpb = "Bypass time, minutes",
            log_es2 = "EuroSCORE II, ratio", age = "Age, years")
  bin <- c(arrest = "Circulatory arrest", hybrid_fet = "FET / hybrid", desc_inv = "Descending aorta", root_inv = "Root",
           prior_cs = "Previous cardiac surgery", if (g == "All") c(acute = "Acute presentation"))
  for (v in names(cont)) { x <- d[!is.na(get(v))]; if (nrow(x) < 50) next
    f <- as.formula(paste(v, "~", paste(c("tlow2", YEAR, "factor(centrum)"), collapse = " + "))); r <- cr2(f, x, "tlow2", "gaussian")
    B[[length(B) + 1]] <- data.table(group = g, characteristic = cont[[v]], n = nrow(x), measure = if (v == "log_es2") "ratio" else "difference",
                                     per_2C_colder_within_centre = ci(r, ex = v == "log_es2", dig = if (v == "log_es2") 2 else 1), p = signif(r$p, 3), df = round(r$df, 1)) }
  for (v in names(bin)) { if (!v %in% names(d)) next; x <- d[!is.na(get(v))]; if (min(table(factor(x[[v]], 0:1))) < 10) next
    f <- as.formula(paste(v, "~", paste(c("tlow2", YEAR, "factor(centrum)"), collapse = " + "))); r <- cr2(f, x, "tlow2")
    B[[length(B) + 1]] <- data.table(group = g, characteristic = bin[[v]], n = nrow(x), measure = "odds ratio",
                                     per_2C_colder_within_centre = ci(r), p = signif(r$p, 3), df = round(r$df, 1)) }
  # ---- C. within-centre temperature and outcome, without and with arrest ----
  base <- keep(covar_terms(COVARS_REDUCED, specs), d)
  for (v in names(OUTS)) for (a in 0:1) {
    x <- d[arrest == a & !is.na(get(v)) & year <= end_of(v)]
    if (sum(x[[v]] == 1) < 20) { C[[length(C) + 1]] <- data.table(group = g, outcome = OUTS[[v]], arrest = c("No arrest", "Arrest")[a + 1],
      n = nrow(x), events = sum(x[[v]] == 1), informative_centres = NA_integer_, adjustment = "(fewer than 20 events: no model)",
      or_per_2C_colder = "-", p = NA_real_, df = NA_real_); next }
    sets <- list("1 age, sex, EuroSCORE II + centre" = c(base, "factor(centrum)"),
                 "2 + procedure" = c(base, "factor(centrum)", keep(PROC, x)),
                 "3 + bypass time" = c(base, "factor(centrum)", keep(PROC, x), "cpb30"))
    for (s in names(sets)) { f <- as.formula(paste(v, "~ tlow2 +", paste(sets[[s]], collapse = " + "))); xx <- cc(x, f); r <- cr2(f, xx, "tlow2")
      C[[length(C) + 1]] <- data.table(group = g, outcome = OUTS[[v]], arrest = c("No arrest", "Arrest")[a + 1], n = nrow(xx), events = sum(xx[[v]] == 1),
        informative_centres = informative(xx, v), adjustment = s, or_per_2C_colder = ci(r), p = signif(r$p, 3), df = round(r$df, 1)) }
  }
  # ---- D. stepwise: what remains of the within-centre association ----
  m1 <- keep(c(YEAR, covar_terms(COVARS_M1, specs), if (g == "All") "acute"), d)
  for (v in names(OUTS)) {
    x <- d[!is.na(get(v)) & year <= end_of(v) & !is.na(arrest)]; if (sum(x[[v]] == 1) < 20) next
    steps <- list("0 centre only" = "factor(centrum)", "1 + case mix" = c("factor(centrum)", m1), "2 + procedure" = c("factor(centrum)", m1, keep(PROC, x)),
                  "3 + arrest and its duration" = c("factor(centrum)", m1, keep(PROC, x), "arrest", "ca10"),
                  "4 + cross-clamp time" = c("factor(centrum)", m1, keep(PROC, x), "arrest", "ca10", "clamp30"),
                  "5 + bypass time" = c("factor(centrum)", m1, keep(PROC, x), "arrest", "ca10", "clamp30", "cpb30"))
    full <- as.formula(paste(v, "~ tlow2 +", paste(steps[[length(steps)]], collapse = " + ")))
    for (same in c(FALSE, TRUE)) { xs <- if (same) cc(x, full) else x          # also in the patients with all times recorded
      for (s in names(steps)) { f <- as.formula(paste(v, "~ tlow2 +", paste(steps[[s]], collapse = " + "))); xx <- cc(xs, f); r <- cr2(f, xx, "tlow2")
        D[[length(D) + 1]] <- data.table(group = g, outcome = OUTS[[v]], patients = if (same) "same patients (all times recorded)" else "all available",
          step = s, n = nrow(xx), events = sum(xx[[v]] == 1), or_per_2C_colder = ci(r), p = signif(r$p, 3), df = round(r$df, 1)) } }
  }
}
A <- rbindlist(A); B <- rbindlist(B); C <- rbindlist(C); D <- rbindlist(D)
write_out(A, SUB, "A_characteristics_by_deviation"); write_out(B, SUB, "B_per_2C_colder_within_centre")
write_out(C, SUB, "C_outcome_without_and_with_arrest"); write_out(D, SUB, "D_stepwise_adjustment")
pr <- function(x) if (is.null(x) || !nrow(x)) "(te weinig patienten of events)" else capture.output(print(x, nrows = 500, row.names = FALSE))
out <- c(sprintf("Colder than usual within the own centre: who are these patients, and outcome without circulatory arrest (exploratory) - %s",
                 format(Sys.time(), "%Y-%m-%d %H:%M")), "")
for (g in names(GR)) {
  t0 <- A[group == g]; tt <- data.table(variable = setdiff(names(t0), c("devcat", "group")))
  for (a in as.character(t0$devcat)) tt[, (a) := unlist(lapply(variable, function(vn) as.character(t0[devcat == a][[vn]])))]
  out <- c(out, sprintf("######################## %s ########################", toupper(g)), "",
    "==== A. Kenmerken naar afwijking van het centrumgemiddelde (nadirtemperatuur) ====", pr(tt), "",
    "==== B. Per 2 C kouder dan in het eigen centrum gebruikelijk (centrum als vast effect, jaar; CR2) ====", pr(B[group == g, !"group"]), "",
    "==== C. Binnen-centrum: OR per 2 C kouder, ZONDER en MET circulatoire arrest ====", pr(C[group == g, !"group"]), "",
    "==== D. Wat blijft over van het binnen-centrumverband na stapsgewijze correctie (alle patienten met temperatuur) ====", pr(D[group == g, !"group"]), "")
}
f_out <- file.path(out_dir(SUB), "overzicht_temp_binnen_centrum.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
)-----"
.na_code[["temperatuur_uitkomst.R"]] <- r"-----(
# =============================================================================
# temperatuur_uitkomst.R  (one file; run after run_all.R has created data/derived)
# Paper 3: nadir temperature (and circulatory arrest) in relation to outcome.
# Acute and elective surgery are different diseases and are analysed separately
# throughout. The groups follow ARCH_GROUPDEF (see GROUP_DEFS in R/functions.R):
#   D1 acute = urgentie 30/40 or dissection code; non-acute = rest (paper 1);
#   D2 acute = urgentie 30/40 (dissection or aneurysm); elective = urgentie 10, no dissection code;
#   D3 acute = urgentie 30/40 and dissection code;      elective = urgentie 10, no dissection code.
# Output: results/<method>/temperature_outcome_<definition>/.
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
#   E. EXPLORATORY, hypothesis-generating only (the exclusion restriction cannot be
#      verified: centre temperature policy goes with other centre practices).
#      Centre preference as instrument: mean nadir temperature of the centre in the
#      previous year (same group). First-stage strength, reduced form, and 2SLS
#      risk difference per 2 C lower (centre bootstrap).
#   F. Policy over time: centre median temperature per period; three-level
#      decomposition (centre mean / centre-year deviation / patient deviation).
#   G. Does temperature and arrest practice explain outcome variation between
#      centres (median odds ratio before and after)?
#   H. Acute dissection, years with cerebral perfusion recorded: section B
#      additionally adjusted for type of cerebral perfusion.
#   (Chronic dissection and infection are excluded from the study; no subgroup analyses, v36.)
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
# Paper 3 main settings (ARCH_A3=1): isolated arch operations (without concomitant CABG or mitral, tricuspid or pulmonary
# valve surgery; aortic valve surgery allowed) and adjustment for age, sex, logit EuroSCORE II and previous cardiac surgery only.
A3 <- identical(Sys.getenv("ARCH_A3", "0"), "1")
a3_isolated <- function(d) { miss <- setdiff(c("conc_cabg", "mklepchir", "tklepchir", "pklepchir"), names(d))
  if (length(miss)) stop("ARCH_A3: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
  is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
  d[!(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir))] }
YEAR <- if (A3) NULL else "year_c"
VOL <- if (A3) NULL else "vol10"; VOLB <- if (A3) NULL else "volb10"
SUB <- paste0("temperature_outcome_", group_def(), if (A3) "_isolated" else "")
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
if (A3) co <- a3_isolated(co)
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
base_terms <- function(d) if (A3) keep_terms(covar_terms(COVARS_M1, specs), d) else keep_terms(c("year_c", covar_terms(COVARS_M1, specs), "salvage", "acute_dissection",
                                       "root_inv", "desc_inv", "conc_valve", "conc_cabg", "hybrid_fet"), d)
cc_rows <- function(d, f) d[complete.cases(d[, intersect(all.vars(f), names(d)), with = FALSE])]
fm <- function(v, rhs) as.formula(paste(v, "~", paste(rhs, collapse = " + ")), env = globalenv())
cr2 <- function(m, d, pat) {
  ct <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite")
  ct <- ct[grepl(pat, ct$Coef), ]; tq <- qt(.975, ct$df_Satt)
  data.table(term = ct$Coef, or = exp(ct$beta), lower = exp(ct$beta - tq * ct$SE), upper = exp(ct$beta + tq * ct$SE), p = ct$p_Satt,
             df_satterthwaite = ct$df_Satt)
}
# Centres that carry a contrast between a temperature category and the reference: at least 5 patients in each
informative <- function(d, lev) vapply(lev, function(l)
  d[, sum(temp4 == l) >= 5 & sum(temp4 == TCAT[1]) >= 5, by = centrum][, sum(V1)], 0L)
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
  f1 <- fm(v, c("temp4", base_terms(d), VOL, "factor(centrum)")); d1 <- cc_rows(d, f1)
  r <- safe(cr2(suppressWarnings(glm(f1, binomial, d1)), d1, "^temp4"), paste("B M1", g, v))
  if (!is.null(r)) B[[length(B) + 1]] <- cbind(group = g, outcome = v, from = from, model = "1. centre fixed + volume (CR2)", n = nrow(d1), events = sum(d1[[v]] == 1), r,
                                               centres = uniqueN(d1$centrum), centres_informative = informative(d1, sub("^temp4", "", r$term)))
  if (from == 2013) {
    f2 <- fm(v, c("temp4", base_terms(d), VOLB, "(1 | centrum)")); d2 <- cc_rows(d, f2)
    r <- safe({ m <- lme4::glmer(f2, d2, binomial, control = lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
                cf <- summary(m)$coefficients; k <- grep("^temp4", rownames(cf), value = TRUE)
                data.table(term = k, or = exp(cf[k, 1]), lower = exp(cf[k, 1] - 1.96 * cf[k, 2]), upper = exp(cf[k, 1] + 1.96 * cf[k, 2]), p = cf[k, 4]) },
              paste("B M2", g, v))
    if (!is.null(r)) B[[length(B) + 1]] <- cbind(group = g, outcome = v, from = from, model = "2. random intercept + volume", n = nrow(d2), events = sum(d2[[v]] == 1), r)
  }
}
B <- rbindlist(B, fill = TRUE); B[, contrast := paste(sub("^temp4", "", term), "vs high-moderate")]
B[, p_bh := p.adjust(p, "BH"), by = .(group, from, model)]
write_out(B, SUB, "B_temperature_category_outcome")
# Long-term survival
BC <- rbindlist(lapply(names(G), function(g) safe({
  d <- G[[g]][!is.na(time_d) & !is.na(status) & !is.na(temp4)][, t_years := pmax(time_d, .5) / 365.25]
  f <- as.formula(paste("Surv(t_years, status) ~", paste(c("temp4", base_terms(d), VOL, "strata(centrum)"), collapse = " + ")))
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
  f <- fm(v, c(bn, base_terms(d), VOL, "factor(centrum)")); dd <- cc_rows(d, f)
  r <- safe({
    m <- suppressWarnings(glm(f, binomial, dd)); ml <- suppressWarnings(glm(fm(v, c("tlow2", base_terms(dd), VOL, "factor(centrum)")), binomial, dd))
    V <- clubSandwich::vcovCR(m, cluster = dd$centrum, type = "CR2")
    w_all <- clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(bn), vcov = V, test = "HTZ")
    w_nl  <- clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(bn[-1]), vcov = V, test = "HTZ")
    lin <- cr2(ml, dd, "^tlow2$")
    C1[[length(C1) + 1]] <- data.table(group = g, outcome = v, n = nrow(dd), events = sum(dd[[v]] == 1), knots = paste(round(kn, 1), collapse = "/"),
      or_per_2C_lower = lin$or, lower = lin$lower, upper = lin$upper, p_linear = lin$p,
      p_any_effect_spline = w_all$p_val, p_nonlinear = w_nl$p_val, aic_linear = AIC(ml), aic_spline = AIC(m))
    cf <- coef(m)[bn]; Vb <- as.matrix(V)[bn, bn]; b0 <- rcs_basis(TREF, kn)
    C2[[length(C2) + 1]] <- rbindlist(lapply(TGRID, function(t) { k <- drop(rcs_basis(t, kn) - b0); e <- sum(k * cf); se <- sqrt(drop(t(k) %*% Vb %*% k))
      # Satterthwaite degrees of freedom of this contrast (single-constraint HTZ test), as for the categorical models
      Vm <- as.matrix(V); Cm <- matrix(0, 1, nrow(Vm), dimnames = list(NULL, rownames(Vm))); Cm[1, bn] <- k
      dfc <- tryCatch(clubSandwich::Wald_test(m, constraints = Cm, vcov = V, test = "HTZ")$df_denom, error = function(e) NA_real_)
      if (is.na(dfc) || !is.finite(dfc)) dfc <- uniqueN(dd$centrum) - 1
      tq <- qt(.975, dfc)
      data.table(group = g, outcome = v, temperature = t, reference = TREF, or = exp(e), lower = exp(e - tq * se), upper = exp(e + tq * se),
                 df_satterthwaite = dfc) }))
    # standardised risk curve from the SAME model as the odds ratios (centre fixed effect + volume), v36;
    # band: whole centres resampled
    if (v %in% c("dzh", "d1y", "stroke_def", "renal")) {
      Xb <- model.matrix(fm(v, c(base_terms(dd), VOL, "factor(centrum)"))[-2], dd); y <- dd[[v]]; tt <- dd$temp_min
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
  f <- fm(v, c("ca10:tstr", "tstr", base_terms(d), VOL, "factor(centrum)")); dd <- cc_rows(d, f)
  r <- safe({ m <- suppressWarnings(glm(f, binomial, dd)); a <- cr2(m, dd, "ca10")
    fi <- fm(v, c("ca10", "ca10:tstr", "tstr", base_terms(dd), VOL, "factor(centrum)")); mi <- suppressWarnings(glm(fi, binomial, dd))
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
    W <- c(base_terms(d), VOLB); f1 <- as.formula(paste("tlow2 ~", paste(c("zlow2", W), collapse = " + ")), env = globalenv())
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
  f <- fm(v, c("t_centre", "t_centre_year", "t_patient", base_terms(d), VOLB)); dd <- cc_rows(d, f)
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
      f <- fm(v, c("temp4", if (adj == "with") "sacp_group", base_terms(d), VOLB)); dd <- cc_rows(d, f)
      r <- safe(cr2(suppressWarnings(glm(f, binomial, dd)), dd, "^temp4"), paste("H", v, adj))
      if (!is.null(r)) H[[length(H) + 1]] <- cbind(outcome = v, cerebral_perfusion_in_model = adj, n = nrow(dd), events = sum(dd[[v]] == 1), r)
    }
  }
}
H <- rbindlist(H); if (nrow(H)) { H[, contrast := paste(sub("^temp4", "", term), "vs high-moderate")]; write_out(H, SUB, "H_acute_dissection_with_cerebral_perfusion") }

# ---- Figure: standardised risk by nadir temperature --------------------------------------------------------
if (nrow(CURVE)) {
  cv <- copy(CURVE)[, outcome := factor(outcome, levels = names(OUTS), labels = OUTS)]
  p <- ggplot(cv, aes(temperature, risk_pct)) + geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#B5DAC6", alpha = .6) +
    geom_line(colour = "#1B5E4B", linewidth = .9) + facet_grid(outcome ~ group, scales = "free_y") +
    labs(x = "Nadir temperature (°C)", y = "Case-mix-standardised risk (%)",
         caption = "Restricted cubic spline (3 knots); adjusted for case mix, procedure, centre (fixed effect) and centre volume; band: centre bootstrap.") +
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
  "==== A. Praktijk per groep en periode ====", pr(f3(A)), "",
  "==== A2. Ruwe uitkomst (%) per temperatuurcategorie ====",
  pr(dcast(A2[, .(group, temp4, outcome, cell = sprintf("%.1f (%d/%d)", pct, events, n))], group + temp4 ~ outcome, value.var = "cell")), "")
for (g in names(G)) out <- c(out, sprintf("######################## %s ########################", toupper(g)), "",
  sprintf("==== %s B1. Temperatuurcategorie -> uitkomst, HOOFDMODEL (centrum vast%s, CR2), 2013-2024 ====", g, if (A3) "" else " + volume"), wideB(g, "1. centre fixed + volume (CR2)", 2013), "",
  sprintf("==== %s B1b. Hoofdmodel: Satterthwaite-vrijheidsgraden en aantal informatieve centra (>= 5 patienten in de categorie en >= 5 in de referentie) ====", g),
  pr(B[group == g & from == 2013 & grepl("^1\\.", model), .(outcome, contrast, n, events, OR = ci(or, lower, upper, p), p = signif(p, 3),
       df_satterthwaite = round(df_satterthwaite, 1), centres, centres_informative)]), "",
  sprintf("==== %s B2. Zelfde, random intercept centrum ====", g), wideB(g, "2. random intercept + volume", 2013), "",
  sprintf("==== %s B3. Hoofdmodel, alleen vanaf 2018 ====", g), wideB(g, "1. centre fixed + volume (CR2)", 2018), "",
  sprintf("==== %s B4. Lange-termijnoverleving (Cox, HR) ====", g), pr(f3(BC[group == g, !"group"])), "",
  sprintf("==== %s C1. Temperatuur continu: OR per 2 C kouder, toets op enig effect en op niet-lineariteit ====", g), pr(f3(C1[group == g, !"group"])), "",
  sprintf("==== %s C2. OR ten opzichte van 25 C (spline; 95%%-BI met Satterthwaite-vrijheidsgraden, CR2) ====", g),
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
  pr(if (nrow(H)) H[, .(outcome, cerebral_perfusion_in_model, contrast, n, events, OR = ci(or, lower, upper, p), p = signif(p, 3))] else NULL))
f_out <- file.path(out_dir(SUB), "overzicht_temperatuur_uitkomst.txt")
writeLines(out, f_out)
cat("\n\n============ KLAAR ============\nOverzicht:", normalizePath(f_out), "\n")
log_msg("Done. Overview in ", f_out)
)-----"
.na_code[["artikel3_vervolg.R"]] <- r"-----(
# =============================================================================
# artikel3_vervolg.R  (standalone; run after run_all.R)   Paper 3, additional analyses.
# Isolated arch operations (ARCH_A3=1), groups of ARCH_GROUPDEF (default D1), adjustment
# for age, sex, logit EuroSCORE II and previous cardiac surgery; CR2 by centre.
#   1. Patients without circulatory arrest: characteristics, timing of death, and the
#      comparison arrest yes/no with and without the deaths within 2 days.
#   2. Deaths between day 30 and one year in patients alive at 30 days, by temperature.
#   3. Warm (nadir > 28 C) and stroke: leave-one-centre-out, and by arrest duration.
#   4. Arrest duration and outcome by temperature (interaction), with standardised risks.
#   5. Temperature analyses restricted to centre-years with at least 90% of temperatures recorded.
#   6. Arrest duration and outcome in subgroups (age, kidney function, previous cardiac
#      surgery, distal extent), with interaction tests.
#   7. Combined distal organ outcome (renal failure or gastro-intestinal complication).
#   8. Broader adjustment as in the literature: main covariates plus kidney function, left
#      ventricular function, urgency, pathology, endocarditis and type of procedure.
# Output: results/paper3_followup/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) setwd(dirname(file.choose()))
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(splines) })
SUB <- "paper3_followup"; options(width = 250)
NB <- as.integer(Sys.getenv("ARCH_CURVE_BOOT", "200")); set.seed(20261212)
log_msg("Start artikel3_vervolg")
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])[!is.na(acute)]
miss <- setdiff(c("conc_cabg", "mklepchir", "tklepchir", "pklepchir"), names(d0))
if (length(miss)) stop("Variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0 <- d0[!(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir))]
d0[, centrum := as.character(centrum)]
d0[, `:=`(arrest = as.integer(circ_arrest_b), tlow2 = -temp_min / 2, deep = as.integer(temp_min <= 20), warm = as.integer(temp_min > 28),
          cpb = fifelse(ecc_min > 0, ecc_min, NA_real_), ca10 = fifelse(ca_min > 0, ca_min / 10, NA_real_),
          period = cut(year, c(2012, 2016, 2020, 2024), c("2013-2016", "2017-2020", "2021-2024")))]
d0[, cpb30 := cpb / 30]
if (!"stroke_all" %in% names(d0) && "stroke_any" %in% names(d0)) d0[, stroke_all := stroke_any]
if (all(c("renal", "gi") %in% names(d0))) d0[, distal := fifelse(renal == 1 | gi == 1, 1L, fifelse(is.na(renal) | is.na(gi), NA_integer_, 0L))]
if (all(c("d30", "d1y") %in% names(d0))) d0[, late := fifelse(d30 == 0 & !is.na(d1y), as.integer(d1y == 1), NA_integer_)]
if ("time_d" %in% names(d0) && "status" %in% names(d0)) d0[, dead2 := as.integer(!is.na(time_d) & !is.na(status) & status == 1 & time_d <= 2)]
LAB <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", late = "Sterfte dag 31 tot 1 jaar (levend op dag 30)",
         stroke_def = "Beroerte met restverschijnselen", stroke_all = "Beroerte, alle", renal = "Nierfalen", gi = "Gastro-intestinale complicatie",
         distal = "Nierfalen of GI-complicatie", vent24 = "Beademing >24 uur")
LAB <- LAB[names(LAB) %in% names(d0)]
end_of <- function(v) if (v %in% c("d1y", "late")) CONFIG$d1y_last_year else max(CONFIG$study_years)
BASE <- covar_terms(COVARS_M1, specs)
WIDE <- unique(c(setdiff(covar_terms(intersect(COVARS_EXTENDED, names(d0)), specs), BASE), intersect(c("root_inv", "desc_inv", "conc_valve", "hybrid_fet"), names(d0))))
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
med <- function(x) if (all(is.na(x))) "-" else sprintf("%.0f [%.0f-%.0f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pc <- function(x) { x <- x[!is.na(x)]; if (!length(x)) "-" else sprintf("%d/%d (%.1f)", sum(x == 1), length(x), 100 * mean(x == 1)) }
keep <- function(t, x) t[vapply(t, function(z) { v <- all.vars(as.formula(paste("~", z))); all(v %in% names(x)) && all(vapply(v, function(q) uniqueN(x[[q]][!is.na(x[[q]])]) > 1, logical(1))) }, logical(1))]
cc <- function(x, f) x[complete.cases(x[, intersect(c(all.vars(f), "centrum"), names(x)), with = FALSE])]
NAR <- list(or = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
cr2 <- function(f, x, term) tryCatch({ m <- suppressWarnings(glm(f, binomial, x))
  r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r <- r[r$Coef == term, ]; tq <- qt(.975, r$df_Satt)
  list(or = exp(r$beta), lo = exp(r$beta - tq * r$SE), hi = exp(r$beta + tq * r$SE), p = r$p_Satt) }, error = function(e) NAR)
ci <- function(r) if (is.null(r) || is.na(r$or)) "-" else sprintf("%.2f (%.2f-%.2f)", r$or, r$lo, r$hi)
# one exposure, one outcome: patients (centre ignored in the model, CR2) and within centre (centre as fixed effect, CR2)
two <- function(x, v, expo, extra = NULL, minev = 20) { x <- x[!is.na(get(v)) & year <= end_of(v) & !is.na(get(expo))]
  adj <- keep(c(BASE, extra), x); f <- as.formula(paste(v, "~", expo, "+", paste(adj, collapse = " + "))); x <- cc(x, f); ev <- sum(x[[v]] == 1)
  if (ev < minev || uniqueN(x[[expo]]) < 2) return(data.table(n = nrow(x), Events = ev, Patienten = "-", P = "-", `Binnen centrum` = "-", `P ` = "-"))
  a <- cr2(f, x, expo); b <- cr2(update(f, . ~ . + factor(centrum)), x, expo)
  data.table(n = nrow(x), Events = ev, Patienten = ci(a), P = fp(a$p), `Binnen centrum` = ci(b), `P ` = fp(b$p)) }
ptest <- function(a, b, cont) tryCatch(if (cont) wilcox.test(a, b)$p.value else { t <- table(c(rep(0, length(a)), rep(1, length(b))), c(a, b))
  if (min(dim(t)) < 2) NA_real_ else suppressWarnings(if (min(chisq.test(t)$expected) < 5) fisher.test(t)$p.value else chisq.test(t)$p.value) }, error = function(e) NA_real_)
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 3000, row.names = FALSE, justify = "left"))

gg <- group_of(d0, group_def()); GR <- list(); for (l in group_labels(group_def())) GR[[l]] <- d0[gg %in% l]
R1 <- list(); R1b <- list(); R1c <- list(); R2 <- list(); R2b <- list(); R3 <- list(); R3b <- list(); R3c <- list(); R4 <- list(); R4b <- list(); R4c <- list()
R5 <- list(); R5n <- list(); R6 <- list(); R7 <- list(); R8 <- list()
for (g in names(GR)) { d <- GR[[g]]; log_msg(g, ": ", nrow(d), " patients")
  # ---- 1. patients without circulatory arrest ----
  a <- d[arrest == 0]; b <- d[arrest == 1]
  row <- function(lbl, v, cont) if (!v %in% names(d)) NULL else data.table(Groep = g, Kenmerk = lbl, `Geen stilstand` = if (cont) med(a[[v]]) else pc(a[[v]]),
    Stilstand = if (cont) med(b[[v]]) else pc(b[[v]]), P = fp(ptest(a[[v]][!is.na(a[[v]])], b[[v]][!is.na(b[[v]])], cont)))
  a[, `:=`(temp_rec = as.integer(!is.na(temp_min)), clamp0 = as.integer(is.na(aox_min) | aox_min == 0))]; b[, `:=`(temp_rec = as.integer(!is.na(temp_min)), clamp0 = as.integer(is.na(aox_min) | aox_min == 0))]
  R1[[g]] <- rbind(data.table(Groep = g, Kenmerk = "Patienten", `Geen stilstand` = as.character(nrow(a)), Stilstand = as.character(nrow(b)), P = ""),
    row("Leeftijd", "age", TRUE), row("EuroSCORE II", "euroscore2", TRUE), row("Eerdere hartoperatie", "prior_cs", FALSE),
    row("Aortawortel", "root_inv", FALSE), row("Aorta descendens", "desc_inv", FALSE), row("FET / hybride", "hybrid_fet", FALSE), row("Aortaklep", "conc_valve", FALSE),
    row("Temperatuur geregistreerd", "temp_rec", FALSE), row("Nadirtemperatuur (C)", "temp_min", TRUE), row("Nadir > 28 C", "warm", FALSE),
    row("ECC-duur (min)", "cpb", TRUE), row("Klemtijd (min)", "aox_min", TRUE), row("Klemtijd 0 of niet geregistreerd", "clamp0", FALSE),
    row("Overleden binnen 2 dagen", "dead2", FALSE), row("Ziekenhuissterfte", "dzh", FALSE), row("30-dagensterfte", "d30", FALSE), row("Eenjaarssterfte", "d1y", FALSE),
    row("Beroerte met restverschijnselen", "stroke_def", FALSE), row("Nierfalen", "renal", FALSE), row("Beademing >24 uur", "vent24", FALSE),
    data.table(Groep = g, Kenmerk = paste("Periode", levels(d$period)),
      `Geen stilstand` = as.character(as.integer(table(a$period))), Stilstand = as.character(as.integer(table(b$period))), P = ""))
  pcn <- d[!is.na(arrest), .(n = .N, no = sum(arrest == 0)), by = centrum][, pct := 100 * no / n]
  R1b[[g]] <- data.table(Groep = g, Centra = nrow(pcn), `Centra met >= 5 zonder stilstand` = sum(pcn$no >= 5), `% zonder stilstand, laagste` = round(min(pcn$pct), 1),
                         Mediaan = round(median(pcn$pct), 1), Hoogste = round(max(pcn$pct), 1))
  for (v in intersect(c("dzh", "d30", "d1y"), names(LAB))) { d[, noarr := 1L - arrest]
    r1 <- two(d, v, "noarr"); r2 <- if ("dead2" %in% names(d)) two(d[dead2 == 0], v, "noarr") else NULL; r3 <- two(d, v, "noarr", extra = c("cpb30", "root_inv", "desc_inv", "hybrid_fet"))
    R1c[[length(R1c) + 1]] <- rbind(cbind(Groep = g, Uitkomst = LAB[[v]], Analyse = "Geen stilstand versus stilstand", r1),
      if (!is.null(r2)) cbind(Groep = g, Uitkomst = LAB[[v]], Analyse = "Zonder overledenen binnen 2 dagen", r2),
      cbind(Groep = g, Uitkomst = LAB[[v]], Analyse = "Plus ECC-duur en type ingreep", r3)) }
  # ---- 2. late deaths in 30-day survivors ----
  if ("late" %in% names(d)) { dt <- d[!is.na(temp_min)]
    for (e in list(c("deep", "Diepe hypothermie (<=20 C) versus warmer"), c("tlow2", "Nadirtemperatuur, per 2 C kouder"), c("warm", "Nadir > 28 C versus kouder")))
      for (v in c("d30", "late", "d1y")) R2[[length(R2) + 1]] <- cbind(Groep = g, Blootstelling = e[2], Uitkomst = LAB[[v]], two(dt, v, e[1]))
    x <- dt[!is.na(late) & year <= end_of("late")]; x[, cat := fcase(temp_min <= 20, "<=20 C", temp_min <= 24, "20.1-24 C", temp_min <= 28, "24.1-28 C", default = ">28 C")]
    R2b[[g]] <- x[, .(Groep = g, `Levend op dag 30` = .N, `Overleden dag 31 tot 1 jaar` = sum(late == 1), `%` = round(100 * mean(late == 1), 1)), by = .(Categorie = factor(cat, c("<=20 C", "20.1-24 C", "24.1-28 C", ">28 C")))][order(Categorie)]
    R2b[[g]]$`P (chi2)` <- c(fp(tryCatch(suppressWarnings(chisq.test(table(x$cat, x$late))$p.value), error = function(e) NA_real_)), rep("", nrow(R2b[[g]]) - 1)) }
  # ---- 3. warm and stroke: leave one centre out, and by arrest duration ----
  for (v in intersect(c("stroke_def", "stroke_all"), names(LAB))) { x <- d[!is.na(temp_min) & !is.na(get(v))]
    f <- as.formula(paste(v, "~ warm +", paste(keep(BASE, x), collapse = " + "))); x <- cc(x, f)
    if (sum(x[[v]] == 1) >= 20 && sum(x$warm == 1 & x[[v]] == 1) >= 5) { full <- cr2(f, x, "warm"); wc <- x[warm == 1, .N, by = centrum]
      loo <- rbindlist(lapply(unique(x$centrum), function(cn) { r <- cr2(f, x[centrum != cn], "warm"); data.table(or = r$or, lo = r$lo, p = r$p, nw = sum(x$centrum == cn & x$warm == 1)) }))
      R3[[length(R3) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], n = nrow(x), Events = sum(x[[v]] == 1), `Nadir > 28 C` = sum(x$warm == 1), `Centra met >= 5 warm` = sum(wc$N >= 5),
        `Grootste centrum, % van warm` = round(100 * max(wc$N) / sum(wc$N)), `OR warm versus kouder` = ci(full), P = fp(full$p),
        `Laagste OR` = sprintf("%.2f", min(loo$or, na.rm = TRUE)), `Hoogste OR` = sprintf("%.2f", max(loo$or, na.rm = TRUE)),
        `P < .05` = sprintf("%d van %d", sum(loo$p < .05, na.rm = TRUE), nrow(loo)), `OR zonder grootste centrum` = sprintf("%.2f", loo[which.max(nw), or]))
      xa <- x[arrest == 1 & !is.na(ca10)]; xa[, lang := as.integer(ca10 >= 4)]
      R3b[[length(R3b) + 1]] <- xa[, .(Groep = g, Uitkomst = LAB[[v]], n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1)),
        by = .(Temperatuur = ifelse(warm == 1, "> 28 C", "<= 28 C"), Stilstand = ifelse(lang == 1, ">= 40 min", "< 40 min"))][order(Temperatuur, Stilstand)]
      fi <- as.formula(paste(v, "~ warm * ca10 +", paste(keep(BASE, xa), collapse = " + "))); ri <- if (sum(xa$warm == 1 & xa[[v]] == 1) >= 5) cr2(fi, cc(xa, fi), "warm:ca10") else NAR
      R3c[[length(R3c) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], `Verhouding van OR per 10 min stilstand, warm versus kouder` = ci(ri), `P interactie` = fp(ri$p)) } }
  # ---- 4. arrest duration by temperature ----
  xa0 <- d[arrest == 1 & !is.na(ca10) & !is.na(temp_min)]; xa0[, `:=`(warmer = 1L - deep, t25 = (temp_min - 25) / 2)]
  for (v in intersect(c("dzh", "d30", "d1y", "stroke_def", "renal", "gi", "distal", "vent24"), names(LAB))) { x <- xa0[!is.na(get(v)) & year <= end_of(v)]
    for (an in c("Patienten", "Binnen centrum")) { adj <- c(keep(BASE, x), if (an == "Binnen centrum") "factor(centrum)")
      f1 <- as.formula(paste(v, "~ ca10 * deep +", paste(adj, collapse = " + "))); f2 <- as.formula(paste(v, "~ ca10 * warmer +", paste(adj, collapse = " + ")))
      f3 <- as.formula(paste(v, "~ ca10 * t25 +", paste(adj, collapse = " + "))); xx <- cc(x, f1); ev <- sum(xx[[v]] == 1); evd <- sum(xx$deep == 1 & xx[[v]] == 1)
      ok <- ev >= 20 && evd >= 8 && (ev - evd) >= 8
      rw <- if (ok) cr2(f1, xx, "ca10") else NAR; rd <- if (ok) cr2(f2, xx, "ca10") else NAR; ri <- if (ok) cr2(f1, xx, "ca10:deep") else NAR; rc <- if (ev >= 20) cr2(f3, xx, "ca10:t25") else NAR
      R4[[length(R4) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], Analyse = an, n = nrow(xx), Events = ev, `Events <=20 C` = evd,
        `OR per 10 min, nadir <=20 C` = ci(rd), `OR per 10 min, nadir >20 C` = ci(rw), `Verhouding` = ci(ri), `P interactie` = fp(ri$p),
        `Verhouding per 2 C warmer (continu)` = ci(rc), `P interactie continu` = fp(rc$p)) }
    if (v %in% c("dzh", "d1y", "renal", "distal")) { f1 <- as.formula(paste(v, "~ ca10 * deep +", paste(keep(BASE, x), collapse = " + "))); xx <- cc(x, f1)
      if (sum(xx[[v]] == 1) >= 20 && sum(xx$deep == 1 & xx[[v]] == 1) >= 8) { at <- c(2, 3, 4, 5, 6, 7, 8)
        std <- function(z) tryCatch({ m <- suppressWarnings(glm(f1, binomial, z)); unlist(lapply(c(1, 0), function(k) vapply(at, function(a) mean(predict(m, copy(xx)[, `:=`(ca10 = a, deep = k)], type = "response")), 0))) }, error = function(e) rep(NA_real_, 2 * length(at)))
        est <- std(xx); cn <- unique(xx$centrum); bs <- if (NB > 0) t(replicate(NB, std(rbindlist(lapply(sample(cn, replace = TRUE), function(k) xx[centrum == k]))))) else NULL
        lo <- if (is.null(bs)) NA else apply(bs, 2, quantile, .025, na.rm = TRUE); hi <- if (is.null(bs)) NA else apply(bs, 2, quantile, .975, na.rm = TRUE)
        R4b[[length(R4b) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], Temperatuur = rep(c("Nadir <=20 C", "Nadir >20 C"), each = length(at)), `Duur stilstand (min)` = rep(at * 10, 2),
          `Gestandaardiseerd risico % (95%-interval)` = sprintf("%.1f (%.1f-%.1f)", 100 * est, 100 * lo, 100 * hi)) } }
    x[, band := cut(ca10 * 10, c(0, 30, 40, 60, Inf), c("<30", "30-39", "40-59", ">=60"), right = FALSE)]
    R4c[[length(R4c) + 1]] <- dcast(x[, .(cel = sprintf("%d/%d (%.1f)", sum(get(v) == 1), .N, 100 * mean(get(v) == 1))), by = .(Temperatuur = ifelse(deep == 1, "Nadir <=20 C", "Nadir >20 C"), band)],
      Temperatuur ~ band, value.var = "cel")[, `:=`(Groep = g, Uitkomst = LAB[[v]])][, c("Groep", "Uitkomst", "Temperatuur", intersect(c("<30", "30-39", "40-59", ">=60"), levels(x$band))), with = FALSE] }
  # ---- 5. centre-years with at least 90% of temperatures recorded ----
  cy <- d[, .(n = .N, rec = mean(!is.na(temp_min))), by = .(centrum, year)]; d <- merge(d, cy[, .(centrum, year, cy_ok = as.integer(n >= 5 & rec >= .9))], by = c("centrum", "year"))
  R5n[[g]] <- data.table(Groep = g, Patienten = nrow(d), `Met temperatuur` = sum(!is.na(d$temp_min)), `Centrumjaren` = nrow(cy), `Centrumjaren >= 90% geregistreerd` = sum(cy$n >= 5 & cy$rec >= .9),
                         `Patienten daarin` = sum(d$cy_ok == 1), `Centra daarin` = uniqueN(d[cy_ok == 1, centrum]))
  for (e in list(c("deep", "Diepe hypothermie (<=20 C) versus warmer"), c("tlow2", "Nadirtemperatuur, per 2 C kouder"), c("warm", "Nadir > 28 C versus kouder")))
    for (v in intersect(c("dzh", "d30", "d1y", "stroke_def", "renal", "distal"), names(LAB))) {
      r1 <- two(d[!is.na(temp_min)], v, e[1]); r2 <- two(d[cy_ok == 1 & !is.na(temp_min)], v, e[1])
      R5[[length(R5) + 1]] <- data.table(Groep = g, Blootstelling = e[2], Uitkomst = LAB[[v]], `n alle` = r1$n, `Alle: patienten` = r1$Patienten, P = r1$P, `Alle: binnen centrum` = r1$`Binnen centrum`, `P ` = r1$`P `,
        `n >=90%` = r2$n, `>=90%: patienten` = r2$Patienten, `P  ` = r2$P, `>=90%: binnen centrum` = r2$`Binnen centrum`, `P   ` = r2$`P `) }
  # ---- 6. arrest duration in subgroups ----
  xs <- d[arrest == 1 & !is.na(ca10)]
  xs[, s_age := as.integer(age >= 70)]; if ("egfr" %in% names(xs)) xs[, s_egfr := as.integer(egfr < 60)]; xs[, s_redo := as.integer(prior_cs == 1)]
  xs[, s_dist := as.integer((!is.na(desc_inv) & desc_inv == 1) | (!is.na(hybrid_fet) & hybrid_fet == 1))]; xs[, s_deep := deep]
  SG <- list(s_age = c("Leeftijd >= 70 jaar", "Leeftijd < 70 jaar"), s_egfr = c("eGFR < 60", "eGFR >= 60"), s_redo = c("Eerdere hartoperatie", "Geen eerdere hartoperatie"),
             s_dist = c("Descendens of FET", "Geen descendens of FET"))
  for (s in intersect(names(SG), names(xs))) for (v in intersect(c("d30", "d1y", "renal", "distal", "stroke_def"), names(LAB))) { x <- xs[!is.na(get(v)) & year <= end_of(v) & !is.na(get(s))]; x[, sub1 := get(s)]; x[, sub0 := 1L - sub1]
    adj <- c(keep(BASE, x), "factor(centrum)"); f1 <- as.formula(paste(v, "~ ca10 * sub1 +", paste(adj, collapse = " + "))); f0 <- as.formula(paste(v, "~ ca10 * sub0 +", paste(adj, collapse = " + ")))
    xx <- cc(x, f1); e1 <- sum(xx$sub1 == 1 & xx[[v]] == 1); e0 <- sum(xx$sub1 == 0 & xx[[v]] == 1); ok <- e1 >= 8 && e0 >= 8 && (e1 + e0) >= 20
    r0 <- if (ok) cr2(f1, xx, "ca10") else NAR; r1 <- if (ok) cr2(f0, xx, "ca10") else NAR; ri <- if (ok) cr2(f1, xx, "ca10:sub1") else NAR
    R6[[length(R6) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], Subgroep = SG[[s]][1], `n / events` = sprintf("%d / %d", sum(xx$sub1 == 1), e1), `OR per 10 min stilstand` = ci(r1),
      `Tegenover` = SG[[s]][2], `n / events ` = sprintf("%d / %d", sum(xx$sub1 == 0), e0), `OR per 10 min stilstand ` = ci(r0), `P interactie` = fp(ri$p)) }
  # ---- 7. combined distal organ outcome ----
  if ("distal" %in% names(d)) for (e in list(c("deep", "Diepe hypothermie (<=20 C) versus warmer"), c("tlow2", "Nadirtemperatuur, per 2 C kouder"), c("arrest", "Circulatiestilstand, ja versus nee"),
                                              c("ca10", "Duur circulatiestilstand, per 10 min"), c("cpb30", "ECC-duur, per 30 min")))
    for (v in c("renal", "gi", "distal")) R7[[length(R7) + 1]] <- cbind(Groep = g, Blootstelling = e[2], Uitkomst = LAB[[v]], two(d, v, e[1]))
  # ---- 8. broader adjustment ----
  for (e in list(c("deep", "Diepe hypothermie (<=20 C) versus warmer"), c("tlow2", "Nadirtemperatuur, per 2 C kouder"), c("warm", "Nadir > 28 C versus kouder"),
                 c("arrest", "Circulatiestilstand, ja versus nee"), c("ca10", "Duur circulatiestilstand, per 10 min"), c("cpb30", "ECC-duur, per 30 min")))
    for (v in intersect(c("dzh", "d30", "d1y", "stroke_def", "renal", "distal"), names(LAB))) { r1 <- two(d, v, e[1]); r2 <- two(d, v, e[1], extra = WIDE)
      R8[[length(R8) + 1]] <- data.table(Groep = g, Blootstelling = e[2], Uitkomst = LAB[[v]], `n hoofd` = r1$n, `Hoofd: patienten` = r1$Patienten, P = r1$P, `Hoofd: binnen centrum` = r1$`Binnen centrum`, `P ` = r1$`P `,
        `n breed` = r2$n, `Breed: patienten` = r2$Patienten, `P  ` = r2$P, `Breed: binnen centrum` = r2$`Binnen centrum`, `P   ` = r2$`P `) }
}
bind <- function(l) rbindlist(l, fill = TRUE)
T <- list(R1 = bind(R1), R1b = bind(R1b), R1c = bind(R1c), R2 = bind(R2), R2b = bind(R2b), R3 = bind(R3), R3b = bind(R3b), R3c = bind(R3c), R4 = bind(R4), R4b = bind(R4b), R4c = bind(R4c),
          R5n = bind(R5n), R5 = bind(R5), R6 = bind(R6), R7 = bind(R7), R8 = bind(R8))
for (n in names(T)) if (nrow(T[[n]])) write_out(T[[n]], SUB, paste0("vervolg_", n))
out <- c(sprintf("ARTIKEL 3: AANVULLENDE ANALYSES (%s, geisoleerde boogoperaties) - %s", group_def(), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "1a. PATIENTEN ZONDER EN MET CIRCULATIESTILSTAND", pr(T$R1), "",
  "1b. AANDEEL ZONDER STILSTAND PER CENTRUM", pr(T$R1b), "",
  "1c. GEEN STILSTAND VERSUS STILSTAND: GECORRIGEERDE OR (CR2)", pr(T$R1c), "",
  "2a. STERFTE TOT DAG 30, VAN DAG 31 TOT 1 JAAR, EN TOT 1 JAAR NAAR TEMPERATUUR: GECORRIGEERDE OR (CR2)", pr(T$R2), "",
  "2b. STERFTE VAN DAG 31 TOT 1 JAAR PER TEMPERATUURCATEGORIE (PATIENTEN LEVEND OP DAG 30)", pr(T$R2b), "",
  "3a. NADIR > 28 C EN BEROERTE: WEGLATEN VAN EEN CENTRUM PER KEER", pr(T$R3), "",
  "3b. BEROERTE NAAR TEMPERATUUR EN DUUR VAN DE STILSTAND (PATIENTEN MET STILSTAND)", pr(T$R3b), "",
  "3c. NADIR > 28 C EN DUUR VAN DE STILSTAND: INTERACTIE", pr(T$R3c), "",
  "4a. DUUR VAN DE STILSTAND EN UITKOMST NAAR TEMPERATUUR: OR PER 10 MIN EN INTERACTIE (CR2)", pr(T$R4), "",
  "4b. CURVES: GESTANDAARDISEERD RISICO NAAR DUUR VAN DE STILSTAND, NADIR <=20 C EN >20 C", pr(T$R4b), "",
  "4c. RUWE UITKOMST n/N (%) NAAR DUUR VAN DE STILSTAND (MIN) EN TEMPERATUUR", pr(T$R4c), "",
  "5a. CENTRUMJAREN MET MINSTENS 90% VAN DE TEMPERATUREN GEREGISTREERD", pr(T$R5n), "",
  "5b. TEMPERATUUR EN UITKOMST: ALLE PATIENTEN MET TEMPERATUUR EN ALLEEN DIE CENTRUMJAREN (CR2)", pr(T$R5), "",
  "6. DUUR VAN DE STILSTAND IN SUBGROEPEN: OR PER 10 MIN BINNEN CENTRUM EN INTERACTIE (CR2)", pr(T$R6), "",
  "7. NIERFALEN, GASTRO-INTESTINALE COMPLICATIE EN DE COMBINATIE: GECORRIGEERDE OR (CR2)", pr(T$R7), "",
  sprintf("8. BREDERE CORRECTIE: HOOFDMODEL PLUS %s (CR2)", paste(unique(unlist(lapply(WIDE, function(z) all.vars(as.formula(paste("~", z)))))), collapse = ", ")), pr(T$R8))
f_out <- file.path(out_dir(SUB), "overzicht_vervolg.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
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
.na_jobs <- data.frame(script = c("artikel3_overzicht.R", "temp_arrest.R", "temp_binnen_centrum.R", "temperatuur_uitkomst.R", "artikel3_vervolg.R"), def = "D1", stringsAsFactors = FALSE)
dir.create(file.path("results", "logs"), recursive = TRUE, showWarnings = FALSE)
.na_md5 <- unname(tools::md5sum(file.path("data", "derived", "cohort.rds")))
.na_st <- character(nrow(.na_jobs)); .na_min <- numeric(nrow(.na_jobs))
for (.i in seq_len(nrow(.na_jobs))) {
  .s <- .na_jobs$script[.i]; .d <- .na_jobs$def[.i]; .tag <- paste0(sub("\\.R$", "", .s), "_", .d)
  .done <- file.path("results", "logs", paste0("artikel3_done_", .tag, ".txt")); .lg <- file.path("results", "logs", paste0("artikel3_", .tag, ".log"))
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
.na_pat <- "(paper3_overview|paper3_followup|temp_arrest_isolated|temp_within_centre_isolated|temperature_outcome_D1_isolated)[/\\\\]overzicht.*\\.txt$"
.na_all <- list.files("results", pattern = "^overzicht.*\\.txt$", recursive = TRUE, full.names = TRUE)
.na_all <- sort(.na_all[grepl(.na_pat, .na_all)])
.na_all <- .na_all[order(!grepl("paper3_overview", .na_all), !grepl("temp_arrest", .na_all), !grepl("temp_within", .na_all))]
.na_out <- "artikel3_resultaten.txt"
writeLines(c(paste("Artikel 3, geisoleerde boogoperaties -", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
             capture.output(print(cbind(.na_jobs, status = .na_st, minuten = .na_min), row.names = FALSE)), "",
             unlist(lapply(.na_all, function(f) c(strrep("#", 110), paste("#", f), strrep("#", 110), readLines(f, warn = FALSE), "", "")))), .na_out)
cat("\n============ KLAAR ============\n"); print(cbind(.na_jobs, status = .na_st, minuten = .na_min), row.names = FALSE)
cat("\nAlle overzichten samen in:", normalizePath(.na_out), "\n")
if (interactive()) try(file.show(.na_out), silent = TRUE)
