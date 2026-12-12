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
