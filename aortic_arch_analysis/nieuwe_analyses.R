# =============================================================================
# nieuwe_analyses.R - ONE file with all analyses added or changed after the review of v36.
# It contains five scripts, writes them into the project folder (an existing, different
# version is first copied to the folder oude_scripts_<date>), runs each in a fresh R
# process, and puts all overviews together in alle_nieuwe_resultaten.txt.
#   temp_arrest.R            temperature and outcome with and without circulatory arrest;
#                            four strategies at 24 and 28 C                      (once)
#   temperatuur_sec.R        perfusion and outcome: crude / adjusted / plus centre  (once)
#   knikpunt_check.R         volume breakpoint: leave-one-centre-out, permutation,
#                            bootstrap under the linear null model               (once)
#   temperatuur_uitkomst.R   temperature and outcome, main model           (D1, D2, D3)
#   volume.R                 volume and outcome                            (D1, D2, D3)
# Needs: the v36 project folder in which run_v36.R has been run (data/derived exists).
# Use in RGui:   source(file.choose())   and choose this file.
#   SNEL <- TRUE     before sourcing: skip volume.R (the slow one)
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
cat("==== Nieuwe analyses na review v36 ====\nProjectmap:", getwd(), "\n")
Sys.setenv(ARCH_STRICT = "0", ARCH_METHODS = "complete_case", ARCH_MISSING = "complete_case", ARCH_VOLUME_BOOT = Sys.getenv("ARCH_VOLUME_BOOT", "500"))
.na_flag <- function(n) { v <- exists(n, envir = globalenv()) && isTRUE(get(n, envir = globalenv())); if (exists(n, envir = globalenv())) rm(list = n, envir = globalenv()); v }
.na_snel <- .na_flag("SNEL"); .na_fresh <- .na_flag("OPNIEUW")
.na_code <- list()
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
KOUD_ONDER <- as.numeric(Sys.getenv("ARCH_KOUD", "20")); WARM_BOVEN <- as.numeric(Sys.getenv("ARCH_WARM", "27"))     # cold: nadir < 20 C; warm: nadir > 27 C
T3LAB <- c(sprintf("koud (<%g C)", KOUD_ONDER), sprintf("midden (%g-%g C)", KOUD_ONDER, WARM_BOVEN), sprintf("warm (>%g C)", WARM_BOVEN))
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
      p_all <- tryCatch({ m4 <- suppressWarnings(glm(f4, binomial, x4)); cf <- grep("^s4", names(coef(m4)), value = TRUE)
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
  # ---- A3. Strategies with cold = nadir below KOUD_ONDER and warm = nadir above WARM_BOVEN (the rest = middle) ----
  d[, t3 := fcase(temp_min < KOUD_ONDER, 1L, temp_min > WARM_BOVEN, 3L, !is.na(temp_min), 2L)]
  d[, s6 := factor(fifelse(is.na(t3), NA_integer_, (1L - arrest) * 3L + t3), 1:6, S6LAB)]
  A3n[[g]] <- data.table(group = g, kenmerk = c(sprintf("Nadir precies %g C", KOUD_ONDER), sprintf("Nadir precies %g C", WARM_BOVEN), "Temperatuur niet geregistreerd"),
                         n = c(sum(d$temp_min == KOUD_ONDER, na.rm = TRUE), sum(d$temp_min == WARM_BOVEN, na.rm = TRUE), sum(is.na(d$temp_min))))
  for (v in names(OUTS)) { x <- d[!is.na(s6) & !is.na(get(v)) & year <= end_of(v)]; if (!nrow(x)) next
    adj3 <- keep(c(YEAR, covar_terms(COVARS_M1, specs), if (g == "All") "acute"), x); x[, s6 := droplevels(s6)]
    f6 <- as.formula(paste(v, "~ s6 +", paste(adj3, collapse = " + "))); x6 <- cc(x, f6); ev6 <- x6[, .(ev = sum(get(v) == 1)), by = s6]
    ok <- sum(x6[[v]] == 1) >= 20 && S6LAB[1] %in% levels(x6$s6) && nrow(ev6[s6 == S6LAB[1]]) && ev6[s6 == S6LAB[1], ev] >= 5
    p_all <- if (!ok) NA_real_ else tryCatch({ m6 <- suppressWarnings(glm(f6, binomial, x6)); cf <- grep("^s6", names(coef(m6)), value = TRUE)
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
    sprintf("==== STRATEGIEEN: stilstand ja/nee x koud (<%g C) / midden / warm (>%g C); ruwe uitkomst en gecorrigeerde OR t.o.v. stilstand + koud (CR2) ====", KOUD_ONDER, WARM_BOVEN),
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
.na_code[["temperatuur_sec.R"]] <- r"-----(
# =============================================================================
# temperatuur_sec.R  (standalone; run after run_all.R)
# All patients, all centres together: perfusion strategy and outcome, three analyses:
#   1 crude; 2 adjusted for age (spline), sex, logit EuroSCORE II and previous cardiac
#   surgery; 3 as 2 plus centre as fixed effect (comparison within centres).
# No correction for procedure, volume or calendar year.
# Confidence intervals use CR2 standard errors clustered by centre (this changes the
# interval, not the odds ratio). Three columns per estimate:
#   crude, all patients with the exposure and outcome recorded;
#   crude, in the same patients as the adjusted model (to separate selection from adjustment);
#   adjusted.
# Also for the acute and non-acute group (definition D1) separately.
# Output: results/complete_case/temperature_outcome_sec/overzicht_temperatuur_sec.txt
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) setwd(dirname(file.choose()))
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(splines) })
SUB <- "temperature_outcome_sec"
options(width = 250)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])[!is.na(acute)]
d0[, centrum := as.character(centrum)]
TC <- c("High-moderate (24.1-28)", "Deep (<=20)", "Low-moderate (20.1-24)", "Mild/normothermia (>28)")
d0[, `:=`(temp4 = factor(fcase(temp_min <= 20, TC[2], temp_min <= 24, TC[3], temp_min <= 28, TC[1], temp_min > 28, TC[4]), TC),
          tlow2 = -temp_min / 2, deep = as.integer(temp_min <= 20), arrest = as.integer(circ_arrest_b),
          ca10 = fifelse(circ_arrest_b %in% 1 & ca_min > 0, ca_min / 10, NA_real_),
          cpb30 = fifelse(ecc_min > 0, ecc_min / 30, NA_real_), aox30 = aox_min / 30)]
OUTS <- c(dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality", stroke_def = "Stroke with deficit",
          renal = "Renal failure", comp_primary = "Primary composite", major_compl = "Major complication")
OUTS <- OUTS[names(OUTS) %in% names(d0)]
EXPO <- list(temp4 = c("temp4Deep (<=20)" = "Deep (<=20 C) vs 24.1-28 C", "temp4Low-moderate (20.1-24)" = "Low-moderate (20.1-24 C) vs 24.1-28 C",
                       "temp4Mild/normothermia (>28)" = "Mild/normothermia (>28 C) vs 24.1-28 C"),
             tlow2 = c(tlow2 = "Nadir temperature, per 2 C lower"), deep = c(deep = "Deep hypothermia (<=20 C), yes vs no"),
             arrest = c(arrest = "Circulatory arrest, yes vs no"), ca10 = c(ca10 = "Arrest duration, per 10 min"),
             cpb30 = c(cpb30 = "CPB time, per 30 min"), aox30 = c(aox30 = "Cross-clamp time, per 30 min"))
ADJ <- covar_terms(COVARS_M1, specs)                       # age (spline), sex, logit EuroSCORE II, previous cardiac surgery
adjv <- unique(unlist(lapply(ADJ, function(x) all.vars(as.formula(paste("~", x))))))
end_of <- function(v) if (v == "d1y") CONFIG$d1y_last_year else max(CONFIG$study_years)
fit <- function(f, d, ex) tryCatch({
  m <- suppressWarnings(glm(f, binomial, d))
  ct <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite"); ct <- ct[ct$Coef %in% names(EXPO[[ex]]), ]
  tq <- qt(.975, ct$df_Satt)
  data.table(term = ct$Coef, cell = paste0(sprintf("%.2f (%.2f-%.2f)", exp(ct$beta), exp(ct$beta - tq * ct$SE), exp(ct$beta + tq * ct$SE)),
                                           fifelse(ct$p_Satt < .05, "*", "")), p = ct$p_Satt, df = ct$df_Satt)
}, error = function(e) NULL)
rows <- list(); crude <- list(); crude_a <- list()
d0[, arrest_cat := fcase(circ_arrest_b %in% 0, "No arrest", is.na(ca10), NA_character_, ca10 < 2, "Arrest <20 min", ca10 < 3, "Arrest 20-29 min",
                         ca10 < 4, "Arrest 30-39 min", ca10 < 6, "Arrest 40-59 min", default = "Arrest >=60 min")]
AC <- c("No arrest", "Arrest <20 min", "Arrest 20-29 min", "Arrest 30-39 min", "Arrest 40-59 min", "Arrest >=60 min")
GR <- list("All patients" = d0, "Acute (D1)" = d0[acute == 1], "Non-acute (D1)" = d0[acute == 0])
for (g in names(GR)) for (v in names(OUTS)) {
  d <- GR[[g]][!is.na(get(v)) & year <= end_of(v)]
  crude[[length(crude) + 1]] <- d[!is.na(temp4), .(group = g, outcome = v, n = .N, events = sum(get(v) == 1), pct = 100 * mean(get(v) == 1)), by = temp4]
  crude_a[[length(crude_a) + 1]] <- rbind(
    d[!is.na(arrest), .(group = g, outcome = v, n = .N, events = sum(get(v) == 1), pct = 100 * mean(get(v) == 1)), by = .(cat = fifelse(arrest == 1, "Arrest (all)", "No arrest"))][cat == "Arrest (all)"],
    d[!is.na(arrest_cat), .(group = g, outcome = v, n = .N, events = sum(get(v) == 1), pct = 100 * mean(get(v) == 1)), by = .(cat = arrest_cat)])
  for (ex in names(EXPO)) {
    da <- d[!is.na(get(ex))]; ds <- da[complete.cases(da[, ..adjv])]
    if (sum(ds[[v]] == 1) < 20) next
    a <- fit(as.formula(paste(v, "~", ex)), da, ex); b <- fit(as.formula(paste(v, "~", ex)), ds, ex)
    k <- fit(as.formula(paste(v, "~", ex, "+", paste(ADJ, collapse = " + "))), ds, ex)
    k2 <- fit(as.formula(paste(v, "~", ex, "+", paste(ADJ, collapse = " + "), "+ factor(centrum)")), ds, ex)
    if (is.null(a) || is.null(b) || is.null(k)) next
    if (is.null(k2)) k2 <- data.table(cell = rep(NA_character_, nrow(k)), p = NA_real_, df = NA_real_)
    # centres that carry the within-centre comparison: >= 5 patients on each side of the contrast (all centres for continuous exposures)
    inf <- if (ex == "temp4") vapply(sub("^temp4", "", a$term), function(l) ds[, sum(temp4 == l) >= 5 & sum(temp4 == TC[1]) >= 5, by = centrum][, sum(V1)], 0L) else
           if (ex %in% c("deep", "arrest")) ds[, sum(get(ex) == 1) >= 5 & sum(get(ex) == 0) >= 5, by = centrum][, sum(V1)] else uniqueN(ds$centrum)
    rows[[length(rows) + 1]] <- data.table(group = g, outcome = v, contrast = EXPO[[ex]][a$term], n_crude = nrow(da), events_crude = sum(da[[v]] == 1),
      crude = a$cell, n_adjusted = nrow(ds), events_adjusted = sum(ds[[v]] == 1), crude_same_patients = b$cell, adjusted = k$cell, p_adjusted = signif(k$p, 3),
      adjusted_plus_centre = k2$cell, p_plus_centre = signif(k2$p, 3),
      df_crude = round(a$df, 1), df_adjusted = round(k$df, 1), df_plus_centre = round(k2$df, 1), centres_informative = inf)
  }
}
R <- rbindlist(rows); CR <- rbindlist(crude); CA <- rbindlist(crude_a)
CA[, cell := sprintf("%.1f%% (%d/%d)", pct, events, n)]; write_out(CA, SUB, "crude_outcome_by_arrest")
write_out(R, SUB, "crude_and_adjusted"); write_out(CR, SUB, "crude_outcome_by_temperature")
CR[, cell := sprintf("%.1f%% (%d/%d)", pct, events, n)]
out <- c(sprintf("Perfusion strategy and outcome, all centres together - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "OR (95%-BI, CR2 per centrum); * P < .05. Drie analyses:",
  "  1 sec: geen correctie (alle patienten, en in dezelfde patienten als analyse 2 en 3);",
  "  2 gecorrigeerd: leeftijd (spline), geslacht, logit EuroSCORE II, eerdere hartchirurgie;",
  "  3 gecorrigeerd plus centrum: als 2, met centrum als vast effect (vergelijking binnen centra).",
  "Geen correctie voor procedure, volume of jaar.", "")
for (g in names(GR)) {
  out <- c(out, sprintf("######################## %s ########################", toupper(g)), "",
    "==== 1. Ruwe uitkomst per temperatuurcategorie ====",
    capture.output(print(dcast(CR[group == g], temp4 ~ outcome, value.var = "cell")[match(TC[c(2, 3, 1, 4)], temp4)], row.names = FALSE)), "",
    "==== 1b. Ruwe uitkomst naar circulatoire arrest en arrestduur ====",
    capture.output(print(dcast(CA[group == g], cat ~ outcome, value.var = "cell")[match(c(AC[1], "Arrest (all)", AC[-1]), cat)], row.names = FALSE)), "")
  for (v in names(OUTS)) { x <- R[group == g & outcome == v]; if (!nrow(x)) next
    out <- c(out, sprintf("==== 2. %s ====", OUTS[[v]]),
      capture.output(print(x[, .(contrast, n_crude, events_crude, "1_sec" = crude, n_adjusted, events_adjusted, "1_sec_zelfde_patienten" = crude_same_patients,
                                 "2_gecorrigeerd" = adjusted, p2 = p_adjusted, "3_gecorrigeerd_plus_centrum" = adjusted_plus_centre, p3 = p_plus_centre)], row.names = FALSE)), "") }
  out <- c(out, "==== 3. Satterthwaite-vrijheidsgraden per analyse en aantal informatieve centra (analyse 3) ====",
    capture.output(print(R[group == g & outcome %in% c("d1y", "dzh"), .(outcome, contrast, df_1_sec = df_crude, df_2 = df_adjusted, df_3 = df_plus_centre,
                           centres_informative)], row.names = FALSE)), "")
}
f_out <- file.path(out_dir(SUB), "overzicht_temperatuur_sec.txt")
writeLines(out, f_out); cat(out, sep = "\n")
cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
)-----"
.na_code[["knikpunt_check.R"]] <- r"-----(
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
  "",
  "==== A. Knikpunt en hellingen met telkens een centrum weggelaten ====", capture.output(print(f3(A), row.names = FALSE)), "",
  "==== B. Permutatietoets op centrumniveau (nulhypothese: GEEN volume-effect; volumegeschiedenis tussen centra verwisseld) ====",
  capture.output(print(f3(B), row.names = FALSE)), "",
  "==== C. Bootstrap onder het LINEAIRE nulmodel (nulhypothese: lineair volume-effect, geen verandering in helling); random intercept per centrum ====",
  if (nrow(C)) capture.output(print(f3(C), row.names = FALSE)) else "(geen resultaten)")
writeLines(out, file.path(out_dir(SUB), "overzicht_knikpunt.txt")); cat(out, sep = "\n"); cat("\nKLAAR\n")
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
  "OR (95%-BI); * P < .05 (ongecorrigeerd). Referentie temperatuur: high-moderate (24.1-28 C).",
  "PRIMAIRE UITKOMST artikel 3: eenjaarssterfte (d1y); primaire analyse: temperatuurcategorie en temperatuur continu, hoofdmodel (B1, C).",
  "Overige uitkomsten zijn secundair. Secties D-G zijn verkennend; sectie E (instrument) is alleen hypothesevormend.", "",
  "==== A. Praktijk per groep en periode ====", pr(f3(A)), "",
  "==== A2. Ruwe uitkomst (%) per temperatuurcategorie ====",
  pr(dcast(A2[, .(group, temp4, outcome, cell = sprintf("%.1f (%d/%d)", pct, events, n))], group + temp4 ~ outcome, value.var = "cell")), "")
for (g in names(G)) out <- c(out, sprintf("######################## %s ########################", toupper(g)), "",
  sprintf("==== %s B1. Temperatuurcategorie -> uitkomst, HOOFDMODEL (centrum vast + volume, CR2), 2013-2024 ====", g), wideB(g, "1. centre fixed + volume (CR2)", 2013), "",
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
.na_code[["volume.R"]] <- r"-----(
# =============================================================================
# volume.R  (standalone; not part of run_all.R)
# Run from the project folder after the main pipeline has created data/derived:
#   source("volume.R")
# Paper 2: volume-outcome relation for open aortic arch surgery, 2018-2024
# (period with complete classification and registration). Same analysis cohort as
# paper 1. Groups follow ARCH_GROUPDEF (D1, D2 or D3; see GROUP_DEFS in R/functions.R);
# output goes to results/<method>/volume_<definition>/. Earlier description (D-strict):
#   Acute    = urgentie 30 (emergency) or 40 (salvage), or acute dissection (code 20)
#              in any aortic segment (identical to the acute group of paper 1);
#   Elective = urgentie 10 (elective) without a dissection code (20) in any segment.
#              Chronic dissection (30) and infection (40) are already excluded from the
#              cohort. Urgent operations (urgentie 20) and operations with unknown
#              urgency belong to neither group and are left out of the group analyses;
#              their number is reported (section 0).
#   (superseded by ARCH_GROUPDEF.)
#
# Methods follow the volume-outcome literature (Kawczynski et al., Eur Heart J 2023;
# Heuts et al., Eur Respir J 2025; Govers et al., EJCTS 2026):
#   1. Volume per centre: (a) centre-year volume in the same group (primary,
#      patient-level exposure), (b) centre mean annual volume 2018-2024 (centre
#      characteristic, used for tertiles and as sensitivity), (c) total centre
#      volume (all arch operations), (d) previous-year volume.
#   2. Descriptive: outcomes by volume tertile of centres; adjusted OR/HR per tertile.
#   3. Linear: OR per 10 operations/year, CR2 cluster-robust (Satterthwaite) and
#      random-intercept sensitivity; within/between-centre decomposition (Mundlak).
#   4. Non-linearity: restricted cubic splines with 3 (primary) and 4 knots;
#      CR2 Wald tests of any volume effect and of non-linearity; AIC vs linear.
#      Davies test (as in segmented::davies.test, written out; no package needed) for a change in slope (breakpoint) of the
#      volume term in the adjusted logistic model; it treats patients as independent,
#      so it is a sensitivity check next to the cluster-robust spline tests.
#      Segmented (piecewise linear) model with one breakpoint (4c): breakpoint by
#      profile likelihood with a centre-bootstrap interval, slopes below and above
#      with CR2. Written out here; the package 'segmented' is not needed.
#      Leave-one-centre-out for the linear association (3b).
#   5. Threshold: (a) elbow method on the case-mix-standardised risk curve (point of
#      maximum distance to the chord, as in Kawczynski/Heuts), (b) hinge model
#      (risk falls linearly up to k, flat above), both with 95% intervals from a
#      centre-level cluster bootstrap (whole centres resampled). A threshold is only
#      labelled "supported" if the overall volume effect is significant, the curve
#      decreases, and the bootstrap places it away from the edge of the data.
#   6. Absolute difference in standardised risk between about 10 operations/year and the
#      threshold (percentage points; descriptive, not a causal number needed to treat).
#   Outcomes: in-hospital (primary), 30-day and one-year mortality, primary composite,
#   major complication, failure to rescue (adjusted for number of complications).
#   7. Long-term survival: Cox models (robust SE by centre; gamma frailty
#      sensitivity), linear, spline and tertiles.
#   8. Practice by threshold: centres below versus at/above the volume threshold X
#      (centre mean annual volume in the same group) compared on perfusion practice
#      (nadir temperature, deep hypothermia, circulatory arrest and its duration, CPB
#      and cross-clamp time), procedure, case mix and outcomes. X = the supported elbow
#      threshold for in-hospital mortality; if none is supported, the median centre
#      volume is used and flagged. Override with Sys.setenv(ARCH_VOLUME_THRESHOLD = "x")
#      (one value) or "acute,elective" (two values). Patient-level tests (Wilcoxon/chi-square)
#      and centre-adjusted regressions with CR2 standard errors (15 centres).
# Adjustment throughout: age (spline), sex, logit EuroSCORE II, previous cardiac
# surgery, calendar year. 15 centres: all centre-level inference is limited.
# Output: results/volume/*.csv, figures, and overzicht_volume.txt (summary also shown in the console)
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(survival); library(ggplot2) })
start_log("volume")
log_msg("Missing-data method: ", method_label())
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
# Volume is counted over the same isolated arch operations as the analysis (investigators, 7 December 2026).
# ARCH_VOL_ALL=1 counts volume over all arch operations in the group, including those with CABG or other valve surgery.
VOL_ISO <- STRICT && !identical(Sys.getenv("ARCH_VOL_ALL", "0"), "1")
SUB <- paste0(if (VOL_ISO) "volume_isolated_" else if (STRICT) "volume_strict_" else "volume_", group_def())
P0 <- 2018; P1 <- max(CONFIG$study_years)
B_BOOT <- as.integer(Sys.getenv("ARCH_VOLUME_BOOT", "500"))
set.seed(CONFIG$seed)

cohort <- load_derived("cohort.rds")
surg   <- load_derived("surgical_cohort.rds")
specs  <- load_derived("specs.rds")
d0     <- copy(analysis_datasets()[[1]])
GROUPS <- GROUP_DEFS[[group_def()]]
GRPS   <- group_labels()
grp_of <- function(d) group_of(d)
cohort <- copy(cohort)[, grp := grp_of(cohort)]
cohort_vol <- if (VOL_ISO) cohort[!strict_flag(cohort)] else cohort          # operations that count towards centre volume
if (VOL_ISO && all(c("conc_cabg", "mklepchir", "tklepchir", "pklepchir") %in% names(surg))) surg <- surg[!strict_flag(surg)]
d0[, grp := grp_of(d0)]
EXCL <- NULL
if (STRICT) {
  d0[, x_left_out := strict_flag(d0)]
  EXCL <- d0[year >= 2018 & year <= max(CONFIG$study_years), .(patients = .N, left_out = sum(x_left_out), pct_left_out = round(100 * mean(x_left_out), 1),
             analysed = sum(!x_left_out)), by = .(group = fifelse(is.na(grp), "Neither group", grp))][order(group)]
  log_msg("Strict cohort: ", sum(d0$x_left_out), " of ", nrow(d0), " patients left out (CABG or mitral/tricuspid/pulmonary valve surgery)")
  d0 <- d0[x_left_out == FALSE]
}
log_msg("Groups (", GROUPS, "): ", paste(names(table(cohort$grp, useNA = "ifany")), table(cohort$grp, useNA = "ifany"), sep = " = ", collapse = "; "))
rhs    <- paste(c("year_c", covar_terms(COVARS_M1, specs)), collapse = " + ")
# Paper 2 definitions (investigators, 6 December 2026). Operative mortality: death during the index admission or
# within 30 days of surgery. Major complication: stroke with or without residual deficit, gastrointestinal
# complication or renal failure. Failure to rescue: operative mortality among patients with a major complication.
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
d0[, opmort := any1(dzh, d30)]
d0[, major_compl := any1(stroke_def, stroke_nodef, renal, gi)]
d0[, n_compl := rowSums(cbind(any1(stroke_def, stroke_nodef), renal, gi) == 1, na.rm = TRUE)]
d0[, ftr := fifelse(major_compl %in% 1, opmort, NA_integer_)]
d0[, `:=`(ftr_dzh = fifelse(major_compl %in% 1, dzh, NA_integer_), ftr_d30 = fifelse(major_compl %in% 1, d30, NA_integer_),
          ftr_d1y = fifelse(major_compl %in% 1, d1y, NA_integer_))]      # failure to rescue per mortality definition
N_OPMORT_NA <- sum(is.na(d0$opmort) & d0$year >= 2018)
log_msg("Operative mortality: ", sum(d0$opmort == 1, na.rm = TRUE), " deaths; not determinable in ", N_OPMORT_NA, " patients from 2018 (left out of that analysis)")
PRIMARY <- "opmort"    # primary outcome of paper 2 (statistical_analysis_plan_paper2_3.md)
OUTS   <- c(opmort = "Operative mortality (in hospital or within 30 days)", d1y = "One-year mortality",
            ftr = "Failure to rescue (operative death after major complication)",
            ftr_dzh = "Failure to rescue (in-hospital death after major complication)", ftr_d30 = "Failure to rescue (30-day death after major complication)",
            ftr_d1y = "Failure to rescue (one-year death after major complication)",
            dzh = "In-hospital mortality", d30 = "30-day mortality", comp_primary = "Primary composite", major_compl = "Major complication")
OUTS   <- OUTS[names(OUTS) %in% names(d0)]
rhs_for <- function(v) if (startsWith(v, "ftr")) paste(rhs, "+ n_compl") else rhs
end_of <- function(v) if (v %in% c("d1y", "ftr_d1y")) min(CONFIG$d1y_last_year, P1) else P1
safe   <- function(expr, what) tryCatch(expr, error = function(e) { log_msg("  skipped (", what, "): ", conditionMessage(e)); NULL })

# ---- 1. Volume measures --------------------------------------------------------------------
d0[, centrum_chr := as.character(centrum)]
vg <- cohort_vol[!is.na(grp), .N, by = .(centrum_chr = as.character(centrum), year, grp)]
vt <- surg[, .(vol_total = .N), by = .(centrum_chr = as.character(centrum), year)]
vp <- copy(vg)[, year := year + 1L][, .(centrum_chr, year, grp, vol_prev = N)]
d0 <- merge(d0, vg[, .(centrum_chr, year, grp, vol_group = N)], by = c("centrum_chr", "year", "grp"), all.x = TRUE)
d0 <- merge(d0, vt, by = c("centrum_chr", "year"), all.x = TRUE)
d0 <- merge(d0, vp, by = c("centrum_chr", "year", "grp"), all.x = TRUE)
d0[is.na(vol_prev), vol_prev := 0]
cm <- vg[year >= P0 & year <= P1, .(vol_mean = sum(N) / (P1 - P0 + 1)), by = .(centrum_chr, grp)]
d0 <- merge(d0, cm, by = c("centrum_chr", "grp"), all.x = TRUE)
d0 <- d0[year >= P0 & year <= P1]
write_out(cm[order(grp, -vol_mean)], SUB, "centre_mean_annual_volume")
G0 <- cohort[year >= P0 & year <= P1, .(n = .N), by = .(grp = fifelse(is.na(grp), "Neither group", grp),
             paper1_group = as.character(urgency2), urgentie, dissection_code = seg_ad %in% TRUE)][order(grp, paper1_group, urgentie)]
write_out(G0, SUB, "group_definition_counts")
if (!is.null(EXCL)) write_out(EXCL, SUB, "strict_cohort_exclusions")

VOLS <- c(vol_group = "Centre-year volume, same group", vol_mean = "Centre mean annual volume 2018-2024",
          vol_total = "Centre-year volume, all arch surgery", vol_prev = "Previous-year volume, same group")

model_data <- function(gr, v) {
  d <- d0[grp == gr & year <= end_of(v) & !is.na(get(v))]
  d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum", if (startsWith(v, "ftr")) "n_compl"), with = FALSE])]
}
cr2_term <- function(m, d, term) {
  r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite")
  r <- r[r$Coef == term, ]
  data.table(or = exp(r$beta), lower = exp(r$beta - qt(.975, r$df_Satt) * r$SE),
             upper = exp(r$beta + qt(.975, r$df_Satt) * r$SE), p = r$p_Satt, df = r$df_Satt)
}
rcs_basis <- function(x, knots) {
  k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 -
         pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("vs", seq_len(ncol(m))); m
}
knots_for <- function(x, nk) unique(as.numeric(quantile(x, if (nk == 3) c(.10, .50, .90) else c(.05, .35, .65, .95))))
add_basis <- function(d, x, kn) { B <- rcs_basis(x, kn); d[, (colnames(B)) := as.data.table(B)]; colnames(B) }
elbow <- function(x, y) {                       # maximum distance to the chord (Kneedle)
  xs <- (x - min(x)) / diff(range(x)); ys <- (y - min(y)) / max(diff(range(y)), 1e-12)
  chord <- ys[1] + (ys[length(ys)] - ys[1]) * xs
  x[which.max(abs(chord - ys))]
}

# ---- 2. Descriptive: tertiles of centres -----------------------------------------------------
tert <- cm[, .(centrum_chr, vol_mean, tertile = cut(rank(vol_mean, ties.method = "first"), 3, labels = c("T1 (low)", "T2", "T3 (high)"))),
           by = grp]
d0 <- merge(d0, tert[, .(centrum_chr, grp, tertile)], by = c("centrum_chr", "grp"), all.x = TRUE)
write_out(tert[, .(centres = .N, vol_min = min(vol_mean), vol_max = max(vol_mean)), by = .(grp, tertile)][order(grp, tertile)],
          SUB, "tertile_definitions")
tert_rows <- list()
for (gr in GRPS) for (v in names(OUTS)) {
  d <- model_data(gr, v); if (sum(d[[v]] == 1) < 20) next
  crude <- d[, .(n = .N, events = sum(get(v) == 1), pct = 100 * mean(get(v) == 1)), by = tertile][order(tertile)]
  d[, tert_num := as.integer(tertile) - 1L]
  m <- glm(as.formula(paste(v, "~ tertile +", rhs_for(v))), binomial, d)
  t2 <- safe(cr2_term(m, d, "tertileT2"), "T2"); t3 <- safe(cr2_term(m, d, "tertileT3 (high)"), "T3")
  mt <- glm(as.formula(paste(v, "~ tert_num +", rhs_for(v))), binomial, d); tr <- safe(cr2_term(mt, d, "tert_num"), "trend")
  tert_rows[[length(tert_rows) + 1]] <- cbind(group = gr, outcome = v, crude,
    or_vs_T1 = c(1, t2$or, t3$or), lower = c(NA, t2$lower, t3$lower), upper = c(NA, t2$upper, t3$upper), p = c(NA, t2$p, t3$p),
    or_per_tertile = tr$or, or_per_tertile_lower = tr$lower, or_per_tertile_upper = tr$upper, p_trend = tr$p)
}
write_out(rbindlist(tert_rows, fill = TRUE), SUB, "outcomes_by_volume_tertile")

# ---- 3-4. Linear, spline, within/between ----------------------------------------------------------
lin <- list(); spl <- list(); curves <- list(); wb <- list()
for (gr in GRPS) for (v in names(OUTS)) for (vv in names(VOLS)) {
  d <- model_data(gr, v); ev <- sum(d[[v]] == 1)
  if (ev < 20) { log_msg("  ", gr, "/", v, ": too few events (", ev, ")"); next }
  log_msg(gr, " / ", v, " / ", vv)
  d[, vol := get(vv)]; d[, vol10 := vol / 10]
  lab <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], n = nrow(d), events = ev,
                    vol_p10 = quantile(d$vol, .1), vol_median = median(d$vol), vol_p90 = quantile(d$vol, .9))
  m_lin <- glm(as.formula(paste(v, "~ vol10 +", rhs_for(v))), binomial, d)
  a <- cr2_term(m_lin, d, "vol10")
  nv <- summary(m_lin)$coefficients["vol10", ]                 # sensitivity: centre ignored (patients treated as independent)
  ri <- safe({ f <- fit_mixed(as.formula(paste(v, "~ vol10 +", rhs_for(v), "+ (1 | centrum)")), d, binomial())
               e <- summary(f$fit)$coefficients["vol10", ]; c(exp(e[1]), exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2]), e[4]) }, "random intercept")
  if (is.null(ri)) ri <- rep(NA_real_, 4)
  lin[[length(lin) + 1]] <- cbind(lab, or_per_10 = a$or, lower = a$lower, upper = a$upper, p_cr2 = a$p, df_satterthwaite = a$df,
                                  or_per_10_ri = ri[1], ri_lower = ri[2], ri_upper = ri[3], ri_p = ri[4],
                                  naive_lower = exp(nv[1] - 1.96 * nv[2]), naive_upper = exp(nv[1] + 1.96 * nv[2]), p_naive_centre_ignored = nv[4], aic_linear = AIC(m_lin))
  for (nk in c(3, 4)) {
    kn <- knots_for(d$vol, nk); if (length(kn) < nk) next
    bn <- add_basis(d, d$vol, kn)
    m_s <- glm(as.formula(paste(v, "~", paste(bn, collapse = " + "), "+", rhs_for(v))), binomial, d)
    V <- clubSandwich::vcovCR(m_s, cluster = d$centrum, type = "CR2")
    w_all <- clubSandwich::Wald_test(m_s, constraints = clubSandwich::constrain_zero(bn), vcov = V, test = "HTZ")
    w_nl  <- clubSandwich::Wald_test(m_s, constraints = clubSandwich::constrain_zero(bn[-1]), vcov = V, test = "HTZ")
    lr_nl <- deviance(m_lin) - deviance(m_s)
    spl[[length(spl) + 1]] <- cbind(lab, knots = nk, knot_values = paste(round(kn, 1), collapse = "/"),
      p_overall_cr2 = w_all$p_val, p_nonlinear_cr2 = w_nl$p_val,
      p_nonlinear_lr = pchisq(lr_nl, nk - 2, lower.tail = FALSE), aic_spline = AIC(m_s), aic_linear = AIC(m_lin))
    if (nk == 3 && vv %in% c("vol_group", "vol_mean")) {
      grid <- seq(quantile(d$vol, .05), quantile(d$vol, .95), length.out = 40)
      std <- vapply(grid, function(g) { nd <- copy(d); add_basis(nd, rep(g, nrow(nd)), kn); mean(predict(m_s, nd, type = "response")) }, 0)
      curves[[length(curves) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], vol = grid, std_risk = std)
    }
  }
  if (vv == "vol_group") {                                  # Mundlak: between (centre mean) vs within (yearly deviation)
    d[, `:=`(vb10 = vol_mean / 10, vw10 = (vol_group - vol_mean) / 10)]
    m_wb <- glm(as.formula(paste(v, "~ vb10 + vw10 +", rhs_for(v))), binomial, d)
    b <- cr2_term(m_wb, d, "vb10"); w <- cr2_term(m_wb, d, "vw10")
    wb[[length(wb) + 1]] <- cbind(lab[, .(group, outcome, n, events)],
      or_between = b$or, between_lower = b$lower, between_upper = b$upper, p_between = b$p,
      or_within = w$or, within_lower = w$lower, within_upper = w$upper, p_within = w$p)
  }
}
write_out(rbindlist(lin), SUB, "linear_models")
write_out(rbindlist(spl), SUB, "spline_tests")
write_out(rbindlist(wb), SUB, "within_between_centre")
CV <- rbindlist(curves); write_out(CV, SUB, "standardised_risk_curves")

# ---- 4b. Davies test for a breakpoint in the volume slope ---------------------------------------------
# Davies test (Davies 1987, Biometrika 74:33-43), identical to segmented::davies.test
# (Muggeo; default type = "lrt", two-sided), written out so that no extra package is
# needed: k candidate breakpoints psi between the 2nd lowest and 2nd highest volume;
# for each psi the model is refitted with an extra slope term pmax(vol - psi, 0) and
# s(psi) = sign(coefficient) * sqrt(deviance reduction); M = max |s|, V = sum |diff(s)|;
# p = min(1, 2 * (1 - pnorm(M) + V * exp(-M^2 / 2) / sqrt(8 * pi))).
davies_glm <- function(fit_lin, d, k = 10) {
  x <- d$vol; sx <- sort(x); ps <- seq(sx[2], sx[length(sx) - 1], length.out = k)
  s <- vapply(ps, function(psi) {
    d$vol_psi <- pmax(x - psi, 0)
    m <- suppressWarnings(update(fit_lin, . ~ . + vol_psi, data = d))
    b <- coef(m)[["vol_psi"]]
    if (is.na(b)) NA_real_ else sign(b) * sqrt(max(0, deviance(fit_lin) - deviance(m))) }, 0)
  ok <- !is.na(s); if (sum(ok) < 3) return(NULL)
  ss <- s[ok]; M <- max(abs(ss)); V <- sum(abs(diff(ss)))
  list(statistic = ps[ok][which.max(abs(ss))], p.value = min(1, 2 * (pnorm(M, lower.tail = FALSE) + V * exp(-M^2 / 2) / sqrt(8 * pi))))
}
dav <- list()
for (gr in GRPS) for (v in names(OUTS)) for (vv in c("vol_group", "vol_mean")) {
  d <- model_data(gr, v); ev <- sum(d[[v]] == 1); if (ev < 20) next
  d[, vol := get(vv)]
  nv <- uniqueN(d$vol); if (nv < 5) next
  m <- glm(as.formula(paste(v, "~ vol +", rhs_for(v))), binomial, d)
  r <- safe(davies_glm(m, d, k = min(10L, nv - 2L)), paste("Davies", gr, v, vv))
  if (is.null(r)) next
  dav[[length(dav) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], n = nrow(d), events = ev,
    distinct_volumes = nv, best_breakpoint = unname(r$statistic), p_davies = r$p.value)
}
DV <- rbindlist(dav); if (nrow(DV)) write_out(DV, SUB, "davies_test_breakpoint")

# ---- 3b. Leave-one-centre-out: does one centre carry the linear association? ---------------------------
loco <- list()
for (gr in GRPS) for (v in intersect(c("opmort", "d1y", "dzh", "d30"), names(OUTS))) {
  d <- model_data(gr, v); if (sum(d[[v]] == 1) < 30) next
  d[, vol10 := vol_group / 10]; f <- as.formula(paste(v, "~ vol10 +", rhs_for(v)))
  full <- cr2_term(glm(f, binomial, d), d, "vol10")
  r <- rbindlist(lapply(unique(as.character(d$centrum)), function(cn) { dd <- d[as.character(centrum) != cn]
    tryCatch(cr2_term(glm(f, binomial, dd), dd, "vol10"), error = function(e) NULL) }))
  loco[[length(loco) + 1]] <- data.table(group = gr, outcome = v, centres = uniqueN(d$centrum),
    or_all_centres = full$or, lower = full$lower, upper = full$upper, p = full$p,
    or_min_when_one_centre_left_out = min(r$or), or_max = max(r$or), p_min = min(r$p), p_max = max(r$p),
    n_significant = sum(r$p < .05), n_or_below_1 = sum(r$or < 1), fits = nrow(r))
}
LOCO <- rbindlist(loco); if (nrow(LOCO)) write_out(LOCO, SUB, "leave_one_centre_out")

# ---- 4c. Segmented (piecewise linear) model: one breakpoint in the volume slope --------------------------
# logit(risk) = b1 * min(vol, psi) + b2 * max(vol - psi, 0) + covariates. psi is estimated by profile
# likelihood over a grid (10th-90th percentile of volume). Unlike the hinge model of section 5, the slope
# above the breakpoint is free (not fixed at zero). Slopes: OR per 10 operations/year below and above psi
# with CR2 standard errors, conditional on the estimated psi. The breakpoint interval comes from a centre
# bootstrap (whole centres resampled; all replicates kept, share at the edge of the grid reported).
# Whether a breakpoint exists is tested with the Davies test (4b) and the cluster-robust spline (4).
seg_profile <- function(y, X, vol, ks) {
  dev <- vapply(ks, function(k) suppressWarnings(glm.fit(cbind(X, pmin(vol, k), pmax(vol - k, 0)), y, family = binomial()))$deviance, 0)
  i <- which.min(dev); c(psi = ks[i], dev = dev[i], edge = as.numeric(i %in% c(1, length(ks))))
}
seg <- list()
for (gr in GRPS) for (v in intersect(c("opmort", "d1y", "dzh", "d30", "comp_primary"), names(OUTS))) for (vv in c("vol_group", "vol_mean")) {
  d <- model_data(gr, v); if (sum(d[[v]] == 1) < 30) next
  log_msg("  segmented ", gr, " / ", v, " / ", vv)
  X <- model.matrix(as.formula(paste("~", rhs_for(v))), d); y <- d[[v]]; vol <- d[[vv]]
  ks <- unique(as.numeric(quantile(vol, seq(.10, .90, by = .02)))); if (length(ks) < 5) next
  s0 <- seg_profile(y, X, vol, ks)
  dev_lin <- suppressWarnings(glm.fit(cbind(X, vol), y, family = binomial()))$deviance
  d[, `:=`(v_below = pmin(vol, s0[["psi"]]) / 10, v_above = pmax(vol - s0[["psi"]], 0) / 10)]
  m <- glm(as.formula(paste(v, "~ v_below + v_above +", rhs_for(v))), binomial, d)
  b <- tryCatch(cr2_term(m, d, "v_below"), error = function(e) data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  a <- tryCatch(cr2_term(m, d, "v_above"), error = function(e) data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  idx <- split(seq_len(nrow(d)), as.character(d$centrum))
  bs <- t(vapply(seq_len(B_BOOT), function(i) { rows <- unlist(idx[sample(names(idx), length(idx), replace = TRUE)], use.names = FALSE)
    tryCatch(seg_profile(y[rows], X[rows, , drop = FALSE], vol[rows], ks)[c("psi", "edge")], error = function(e) c(psi = NA_real_, edge = NA_real_)) }, numeric(2)))
  seg[[length(seg) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], n = nrow(d), events = sum(y == 1),
    breakpoint = s0[["psi"]], bp_low = quantile(bs[, 1], .025, na.rm = TRUE), bp_high = quantile(bs[, 1], .975, na.rm = TRUE),
    share_reps_at_edge = mean(bs[, 2] == 1, na.rm = TRUE), replicates_ok = sum(!is.na(bs[, 1])),
    or_per_10_below = b$or, below_lower = b$lower, below_upper = b$upper, p_below = b$p,
    or_per_10_above = a$or, above_lower = a$lower, above_upper = a$upper, p_above = a$p,
    deviance_gain_vs_linear = dev_lin - s0[["dev"]])
}
SEG <- rbindlist(seg)
if (nrow(SEG)) {
  if (exists("DV") && nrow(DV)) SEG <- merge(SEG, DV[, .(group, outcome, volume, p_davies)], by = c("group", "outcome", "volume"), all.x = TRUE)
  write_out(SEG, SUB, "segmented_model")
}

# ---- 5-6. Thresholds: elbow and hinge, with centre bootstrap; NNT ------------------------------------
hinge_fit <- function(y, X, vol, ks) {
  dev <- vapply(ks, function(k) suppressWarnings(glm.fit(cbind(X, pmin(vol, k)), y, family = binomial()))$deviance, 0)
  i <- which.min(dev)
  fh <- suppressWarnings(glm.fit(cbind(X, pmin(vol, ks[i])), y, family = binomial()))
  dl <- suppressWarnings(glm.fit(cbind(X, vol), y, family = binomial()))$deviance
  c(k = ks[i], or10 = exp(10 * tail(fh$coefficients, 1)), lr_vs_linear = dl - dev[i], edge = as.numeric(i %in% c(1, length(ks))))
}
elbow_fit <- function(y, X, vol, kn, grid) {
  Bm <- rcs_basis(vol, kn)
  f <- suppressWarnings(glm.fit(cbind(X, Bm), y, family = binomial()))
  cf <- f$coefficients; cf[is.na(cf)] <- 0
  std <- vapply(grid, function(g) mean(plogis(drop(cbind(X, rcs_basis(rep(g, length(vol)), kn)) %*% cf))), 0)
  # net_decrease: the curve ends lower than it starts. monotone: it never rises more than 0.5 percentage
  # point above its running minimum (a curve can fall, rise again and still end lower than it started).
  c(elbow = elbow(grid, std), r10 = std[which.min(abs(grid - 10))], decreasing = as.numeric(std[length(std)] < std[1]),
    monotone = as.numeric(max(std - cummin(std)) <= 0.005), std = std)
}
thr <- list(); reps_all <- list()
for (gr in GRPS) for (v in intersect(c("opmort", "dzh", "d30", "d1y", "comp_primary"), names(OUTS))) for (vv in c("vol_group", "vol_mean")) {
  d <- model_data(gr, v); if (sum(d[[v]] == 1) < 30) next
  log_msg("  thresholds ", gr, " / ", v, " / ", vv, " (", B_BOOT, " bootstrap replicates)")
  X <- model.matrix(as.formula(paste("~", rhs)), d); y <- d[[v]]; vol <- d[[vv]]
  ks <- unique(round(quantile(vol, seq(.10, .90, by = .02))))
  kn <- knots_for(vol, 3); grid <- seq(quantile(vol, .05), quantile(vol, .95), length.out = 40)
  h0 <- hinge_fit(y, X, vol, ks); e0 <- elbow_fit(y, X, vol, kn, grid)
  std0 <- e0[grep("^std", names(e0))]
  r_at <- function(x) std0[which.min(abs(grid - x))]
  # v36: absolute difference in standardised risk between the lowest volume on the grid closest to
  # 10 operations/year and the elbow (percentage points). Descriptive, not a causal number needed to treat.
  low_ref <- grid[which.min(abs(grid - 10))]
  ard <- 100 * (r_at(10) - r_at(e0[["elbow"]]))
  idx <- split(seq_len(nrow(d)), as.character(d$centrum))
  reps <- t(vapply(seq_len(B_BOOT), function(b) {
    rows <- unlist(idx[sample(names(idx), length(idx), replace = TRUE)], use.names = FALSE)
    h <- tryCatch(hinge_fit(y[rows], X[rows, , drop = FALSE], vol[rows], ks), error = function(e) rep(NA_real_, 4))
    e <- tryCatch(elbow_fit(y[rows], X[rows, , drop = FALSE], vol[rows], kn, grid)[1:4], error = function(e) rep(NA_real_, 4))
    c(h, e)
  }, numeric(8)))
  colnames(reps) <- c("k", "or10", "lr_vs_linear", "edge", "elbow", "r10", "decreasing", "monotone")
  r <- reps[stats::complete.cases(reps), , drop = FALSE]
  reps_all[[length(reps_all) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], r)
  q <- function(x, p) if (length(x)) as.numeric(quantile(x, p)) else NA_real_
  thr[[length(thr) + 1]] <- data.table(group = gr, outcome = v, volume = VOLS[[vv]], n = nrow(d), events = sum(y == 1),
    centres = length(idx), replicates_ok = nrow(r),
    elbow = e0[["elbow"]], elbow_low = q(r[, "elbow"], .025), elbow_high = q(r[, "elbow"], .975),
    curve_net_decrease = e0[["decreasing"]] == 1, share_reps_net_decrease = mean(r[, "decreasing"] == 1),
    curve_monotone = e0[["monotone"]] == 1, share_reps_monotone = mean(r[, "monotone"] == 1),
    low_volume_reference = low_ref, std_risk_at_low_reference = r_at(10), std_risk_at_elbow = r_at(e0[["elbow"]]), risk_difference_pp = ard,
    hinge_threshold = h0[["k"]], hinge_low = q(r[, "k"], .025), hinge_high = q(r[, "k"], .975),      # v36: all replicates, edge solutions included
    hinge_or_per_10_below = h0[["or10"]], hinge_or_low = q(r[, "or10"], .025), hinge_or_high = q(r[, "or10"], .975),
    share_reps_hinge_at_edge = mean(r[, "edge"] == 1),
    share_reps_hinge_better_than_linear = mean(r[, "lr_vs_linear"] > 3.84 & r[, "edge"] == 0 & r[, "or10"] < 1))
}
TH <- rbindlist(thr)
sp <- rbindlist(spl)[knots == 3, .(group, outcome, volume, p_overall_cr2, p_nonlinear_cr2)]
TH <- merge(TH, sp, by = c("group", "outcome", "volume"), all.x = TRUE)
# v36: a threshold needs evidence of a volume effect AND of non-linearity (a linear decline has no threshold)
# and a curve that decreases monotonically (not merely a lower end than start) in at least 95% of the replicates
TH[, threshold_supported := p_overall_cr2 < .05 & p_nonlinear_cr2 < .05 & curve_monotone & share_reps_monotone >= .95 &
                            share_reps_hinge_at_edge < .5]
write_out(TH, SUB, "thresholds_elbow_hinge_bootstrap")
write_out(rbindlist(reps_all), SUB, "thresholds_bootstrap_replicates")

# ---- 7. Long-term survival (Cox) ---------------------------------------------------------------------
sv <- d0[!is.na(time_d) & !is.na(status)][, t_years := pmax(time_d, .5) / 365.25]
cox_rows <- list(); cox_curves <- list()
for (gr in GRPS) for (vv in c("vol_group", "vol_mean")) {
  d <- sv[grp == gr]; d <- d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum"), with = FALSE])]
  d[, vol := get(vv)]; d[, vol10 := vol / 10]
  fl <- coxph(as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs, "+ cluster(centrum)")), d)
  s <- summary(fl)$coefficients["vol10", ]
  fr <- safe(coxph(as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs, "+ frailty(centrum)")), d), "frailty")
  sf <- if (is.null(fr)) rep(NA_real_, 6) else summary(fr)$coefficients["vol10", ]
  kn <- knots_for(d$vol, 3); bn <- add_basis(d, d$vol, kn)
  fs <- coxph(as.formula(paste("Surv(t_years, status) ~", paste(bn, collapse = " + "), "+", rhs, "+ cluster(centrum)")), d)
  Vr <- fs$var; bi <- match(bn, names(coef(fs)))
  wald <- function(ii) { b <- coef(fs)[ii]; drop(t(b) %*% solve(Vr[ii, ii, drop = FALSE]) %*% b) }
  rows <- list(group = gr, volume = VOLS[[vv]], n = nrow(d), deaths = sum(d$status == 1),
               hr_per_10 = exp(s[["coef"]]), lower = exp(s[["coef"]] - 1.96 * s[["robust se"]]), upper = exp(s[["coef"]] + 1.96 * s[["robust se"]]),
               p_robust = s[["Pr(>|z|)"]],
               hr_per_10_frailty = exp(sf[1]), p_frailty = if (is.null(fr)) NA_real_ else sf[length(sf)],
               p_overall_spline_robust = pchisq(wald(bi), length(bi), lower.tail = FALSE),
               p_nonlinear_spline_robust = pchisq(wald(bi[-1]), length(bi) - 1, lower.tail = FALSE))
  if (vv == "vol_mean") {
    d[, tert_num := as.integer(tertile) - 1L]
    ft <- coxph(as.formula(paste("Surv(t_years, status) ~ tert_num +", rhs, "+ cluster(centrum)")), d)
    st <- summary(ft)$coefficients["tert_num", ]
    rows <- c(rows, hr_per_tertile = exp(st[["coef"]]), hr_tertile_lower = exp(st[["coef"]] - 1.96 * st[["robust se"]]),
              hr_tertile_upper = exp(st[["coef"]] + 1.96 * st[["robust se"]]), p_tertile_trend = st[["Pr(>|z|)"]])
    km <- survfit(Surv(t_years, status) ~ tertile, d)
    cox_curves[[length(cox_curves) + 1]] <- data.table(group = gr, tertile = sub("tertile=", "", rep(names(km$strata), km$strata)),
                                                       time = km$time, surv = km$surv, n_risk = km$n.risk)
  }
  cox_rows[[length(cox_rows) + 1]] <- as.data.table(rows)
}
write_out(rbindlist(cox_rows, fill = TRUE), SUB, "long_term_survival_cox")
KMT <- rbindlist(cox_curves); write_out(KMT[n_risk >= KM_MIN_RISK], SUB, "km_by_volume_tertile")


# ---- 8. Practice by threshold: centres < X versus >= X ------------------------------------------------
thr_env <- as.numeric(strsplit(Sys.getenv("ARCH_VOLUME_THRESHOLD", ""), ",")[[1]])
pick_x <- function(gr) {
  if (length(thr_env) == 2) return(list(x = thr_env[if (gr == "Acute") 1 else 2], source = "set by user"))
  if (length(thr_env) == 1 && !is.na(thr_env)) return(list(x = thr_env, source = "set by user"))
  t <- TH[group == gr & outcome == PRIMARY & volume == VOLS[["vol_mean"]]]
  if (nrow(t) && isTRUE(t$threshold_supported)) return(list(x = t$elbow, source = "supported elbow, one-year mortality (primary outcome)"))
  list(x = median(cm[grp == gr, vol_mean]), source = "median centre volume (no supported threshold)")
}
PRAC_CONT <- c(temp_min = "Nadir temperature (C)", ca_min = "Circulatory arrest duration (min, arrest patients)",
               ecc_min = "Cardiopulmonary bypass time (min)", aox_min = "Cross-clamp time (min)",
               age = "Age (years)", euroscore2 = "EuroSCORE II (%)")
PRAC_BIN  <- c(deep = "Deep hypothermia (<=20 C)", circ_arrest_b = "Circulatory arrest",
               root_inv = "Aortic root involved", desc_inv = "Descending aorta involved",
               hybrid_fet = "Combined open + endovascular (incl. FET)", conc_valve = "Concomitant valve surgery",
               acute_dissection = "Acute aortic dissection", female = "Female sex", prior_cs = "Previous cardiac surgery",
               opmort = "Operative mortality", dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality", comp_primary = "Primary composite",
               major_compl = "Major complication", ftr = "Failure to rescue (operative)", ftr_dzh = "Failure to rescue (in hospital)",
               ftr_d30 = "Failure to rescue (30 days)", ftr_d1y = "Failure to rescue (one year)")
d0[, deep := fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20))]
if (!"acute_dissection" %in% names(d0) && "path3" %in% names(d0)) d0[, acute_dissection := as.integer(path3 == "Acute dissection")]
cmp_rows <- list(); xinfo <- list()
for (gr in GRPS) {
  px <- pick_x(gr); X <- px$x
  d <- d0[grp == gr]; d[, side := factor(fifelse(vol_mean >= X, "high", "low"), c("low", "high"))]
  cen <- unique(d[, .(centrum_chr, vol_mean, side)])
  xinfo[[gr]] <- data.table(group = gr, threshold = X, threshold_source = px$source,
                            centres_below = sum(cen$side == "low"), centres_above = sum(cen$side == "high"),
                            patients_below = sum(d$side == "low"), patients_above = sum(d$side == "high"))
  if (min(table(cen$side)) < 2) { log_msg("  ", gr, ": fewer than 2 centres on one side of X = ", round(X, 1), "; comparison skipped"); next }
  for (vname in intersect(names(PRAC_CONT), names(d))) {
    dd <- d[!is.na(get(vname))]; if (vname == "ca_min") dd <- dd[circ_arrest_b == 1 & ca_min > 0]
    if (uniqueN(dd$side) < 2) next
    s <- dd[, .(n = .N, median = as.numeric(median(get(vname))), q1 = as.numeric(quantile(get(vname), .25)), q3 = as.numeric(quantile(get(vname), .75))), by = side]
    pw <- suppressWarnings(wilcox.test(as.formula(paste(vname, "~ side")), dd)$p.value)
    m <- lm(as.formula(paste(vname, "~ side")), dd)
    r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = dd$centrum, test = "Satterthwaite"); r <- r[r$Coef == "sidehigh", ]
    cmp_rows[[length(cmp_rows) + 1]] <- data.table(group = gr, threshold = X, variable = PRAC_CONT[[vname]], type = "median [IQR]",
      below = sprintf("%.1f [%.1f-%.1f]", s[side == "low", median], s[side == "low", q1], s[side == "low", q3]),
      above = sprintf("%.1f [%.1f-%.1f]", s[side == "high", median], s[side == "high", q1], s[side == "high", q3]),
      n_below = s[side == "low", n], n_above = s[side == "high", n], p_patient = pw,
      difference_mean = r$beta, p_centre_adjusted_cr2 = r$p_Satt)
  }
  for (vname in intersect(names(PRAC_BIN), names(d))) {
    # same year restriction as the primary analysis: one-year mortality only for operations with complete
    # potential follow-up (otherwise early deaths of the last year are counted and its survivors are not)
    dd <- d[!is.na(get(vname)) & year <= end_of(vname)]; if (uniqueN(dd$side) < 2 || sum(dd[[vname]] == 1) < 5) next
    s <- dd[, .(n = .N, k = sum(get(vname) == 1)), by = side]
    pc <- suppressWarnings(chisq.test(table(dd$side, dd[[vname]]))$p.value)
    rhs_v <- if (vname %in% c("opmort", "dzh", "d30", "d1y", "comp_primary", "major_compl", "ftr", "ftr_dzh", "ftr_d30", "ftr_d1y")) paste("+", rhs_for(vname)) else ""
    fv <- as.formula(paste(vname, "~ side", rhs_v))
    dm <- dd[complete.cases(dd[, intersect(c(all.vars(fv), "centrum"), names(dd)), with = FALSE])]   # v36: model rows = cluster rows
    m <- glm(fv, binomial, dm); stopifnot(nobs(m) == nrow(dm))
    r <- tryCatch(cr2_term(m, dm, "sidehigh"), error = function(e) data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
    cmp_rows[[length(cmp_rows) + 1]] <- data.table(group = gr, threshold = X, variable = PRAC_BIN[[vname]],
      type = if (rhs_v == "") "n (%); OR high vs low, unadjusted" else "n (%); OR high vs low, case-mix adjusted",
      below = sprintf("%d (%.1f)", s[side == "low", k], 100 * s[side == "low", k] / s[side == "low", n]),
      above = sprintf("%d (%.1f)", s[side == "high", k], 100 * s[side == "high", k] / s[side == "high", n]),
      n_below = s[side == "low", n], n_above = s[side == "high", n], p_patient = pc,
      or_high_vs_low = r$or, or_lower = r$lower, or_upper = r$upper, p_centre_adjusted_cr2 = r$p)
  }
}
write_out(rbindlist(xinfo), SUB, "threshold_used_for_comparison")
CMP <- rbindlist(cmp_rows, fill = TRUE); write_out(CMP, SUB, "practice_below_vs_above_threshold")

# ---- Figures --------------------------------------------------------------------------------------
GC <- setNames(c("#1B5E4B", "#5FAE88"), GRPS)
if (nrow(CV)) {
  cvp <- CV[volume == VOLS[["vol_group"]] & outcome %in% c("opmort", "dzh", "d30", "d1y")]
  ths <- TH[volume == VOLS[["vol_group"]] & outcome %in% c("opmort", "dzh", "d30", "d1y")]
  p <- ggplot(cvp, aes(vol, 100 * std_risk, colour = group)) + geom_line(linewidth = .9) +
    geom_vline(data = ths[threshold_supported == TRUE], aes(xintercept = elbow, colour = group), linetype = "22") +
    facet_wrap(~ outcome, scales = "free_y", labeller = as_labeller(OUTS)) + scale_colour_manual(values = GC, name = NULL) +
    labs(x = "Centre volume in the same group (operations per year)", y = "Case-mix-standardised risk (%)",
         caption = "Dashed line: elbow threshold, shown only where supported (see thresholds_elbow_hinge_bootstrap.csv)") + theme_pub()
  save_fig(p, SUB, "volume_outcome_spline_curves", 10, 4.5)
}
if (nrow(KMT)) {
  p <- ggplot(KMT[n_risk >= KM_MIN_RISK], aes(time, surv, colour = tertile)) + geom_step(linewidth = .7) + facet_wrap(~ group) +
    scale_colour_manual(values = c("#B5DAC6", "#5FAE88", "#1B5E4B"), name = "Centre volume") +
    scale_y_continuous(labels = scales::percent) + labs(x = "Years after surgery", y = "Survival") + theme_pub()
  save_fig(p, SUB, "survival_by_volume_tertile", 9, 4.5)
}
# ---- Summary in the console and in results/volume/overzicht_volume.txt --------------------------------
OUTD <- out_dir(SUB)
show <- function(title, f, cols = NULL) {
  x <- fread(file.path(OUTD, f)); if (!is.null(cols)) x <- x[, intersect(cols, names(x)), with = FALSE]
  num <- names(x)[vapply(x, is.numeric, logical(1))]
  x[, (num) := lapply(.SD, function(z) ifelse(abs(z) >= 100, round(z, 1), signif(z, 3))), .SDcols = num]
  cat("\n==== ", title, " ====\n", sep = ""); print(x, row.names = FALSE)
}
options(width = 250)
while (sink.number() > 0) sink()
sink(file.path(OUTD, "overzicht_volume.txt"), split = TRUE)
cat("Volume-outcome, ", P0, "-", P1, " - groups: ", paste(GRPS, collapse = " / "), " (", GROUPS, ") - ", format(Sys.time()), "\n", sep = "")
if (STRICT) { cat("\n==== 0a. Patienten buiten de analyse ====\n"); print(EXCL, row.names = FALSE) }
show("0. Groepsindeling (operaties 2018-2024)", "group_definition_counts.csv")
show("1. Volumetertielen (centra)", "tertile_definitions.csv")
show("2. Uitkomst per volumetertiel", "outcomes_by_volume_tertile.csv",
     c("group", "outcome", "tertile", "n", "events", "pct", "or_vs_T1", "lower", "upper", "p", "or_per_tertile", "p_trend"))
show("3. Lineair (OR per 10 operaties/jaar)", "linear_models.csv",
     c("group", "outcome", "volume", "n", "events", "vol_median", "or_per_10", "lower", "upper", "p_cr2", "df_satterthwaite", "or_per_10_ri", "ri_p"))
if (file.exists(file.path(OUTD, "leave_one_centre_out.csv")))
  show("3b. Leave-one-centre-out (OR per 10 operaties/jaar, volume in dezelfde groep)", "leave_one_centre_out.csv")
show("4. Spline / niet-lineariteit", "spline_tests.csv",
     c("group", "outcome", "volume", "knots", "knot_values", "p_overall_cr2", "p_nonlinear_cr2", "p_nonlinear_lr", "aic_spline", "aic_linear"))
if (file.exists(file.path(OUTD, "davies_test_breakpoint.csv")))
  show("4b. Davies-test (knikpunt in de volumehelling; patienten als onafhankelijk behandeld)", "davies_test_breakpoint.csv")
if (file.exists(file.path(OUTD, "segmented_model.csv")))
  show("4c. Segmented model: knikpunt (centrum-bootstrap) en OR per 10 onder/boven het knikpunt (CR2, GEGEVEN het geschatte knikpunt: onzekerheid over de locatie zit niet in deze intervallen)", "segmented_model.csv")
show("5. Drempel (elbow + hinge, cluster-bootstrap) en absoluut risicoverschil; VERKENNEND", "thresholds_elbow_hinge_bootstrap.csv",
     c("group", "outcome", "volume", "elbow", "elbow_low", "elbow_high", "curve_net_decrease", "share_reps_net_decrease", "curve_monotone", "share_reps_monotone",
       "low_volume_reference", "std_risk_at_low_reference", "std_risk_at_elbow", "risk_difference_pp", "hinge_threshold", "hinge_low", "hinge_high",
       "hinge_or_per_10_below", "share_reps_hinge_better_than_linear", "p_overall_cr2", "p_nonlinear_cr2", "threshold_supported"))
show("6. Binnen- vs tussen-centrum", "within_between_centre.csv")
show("7. Overleving lange termijn (Cox)", "long_term_survival_cox.csv")
show("8a. Gebruikte drempel X per groep", "threshold_used_for_comparison.csv")
show("8b. Centra < X versus >= X: perfusie, operatie, case-mix, uitkomst", "practice_below_vs_above_threshold.csv",
     c("group", "variable", "below", "above", "p_patient", "difference_mean", "or_high_vs_low", "or_lower", "or_upper", "p_centre_adjusted_cr2"))
sink()
log_msg("Done. Results in ", OUTD)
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
.na_jobs <- rbind(data.frame(script = c("temp_arrest.R", "temperatuur_sec.R", "knikpunt_check.R"), def = "D1", stringsAsFactors = FALSE),
                  expand.grid(script = c("temperatuur_uitkomst.R", if (!.na_snel) "volume.R"), def = c("D1", "D2", "D3"), stringsAsFactors = FALSE))
dir.create(file.path("results", "logs"), recursive = TRUE, showWarnings = FALSE)
.na_md5 <- unname(tools::md5sum(file.path("data", "derived", "cohort.rds")))
.na_st <- character(nrow(.na_jobs)); .na_min <- numeric(nrow(.na_jobs))
for (.i in seq_len(nrow(.na_jobs))) {
  .s <- .na_jobs$script[.i]; .d <- .na_jobs$def[.i]; .tag <- paste0(sub("\\.R$", "", .s), "_", .d)
  .done <- file.path("results", "logs", paste0("nieuw_done_", .tag, ".txt")); .lg <- file.path("results", "logs", paste0("nieuw_", .tag, ".log"))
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
.na_pat <- "(temp_arrest|temperature_outcome_sec|breakpoint_check|temperature_outcome_D[123]|volume_D[123])[/\\\\]overzicht.*\\.txt$"
.na_all <- list.files("results", pattern = "^overzicht.*\\.txt$", recursive = TRUE, full.names = TRUE)
.na_all <- sort(.na_all[grepl(.na_pat, .na_all)])
.na_out <- "alle_nieuwe_resultaten.txt"
writeLines(c(paste("Nieuwe analyses na review v36 -", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
             capture.output(print(cbind(.na_jobs, status = .na_st, minuten = .na_min), row.names = FALSE)), "",
             unlist(lapply(.na_all, function(f) c(strrep("#", 110), paste("#", f), strrep("#", 110), readLines(f, warn = FALSE), "", "")))), .na_out)
cat("\n============ KLAAR ============\n"); print(cbind(.na_jobs, status = .na_st, minuten = .na_min), row.names = FALSE)
cat("\nAlle overzichten samen in:", normalizePath(.na_out), "\n")
if (interactive()) try(file.show(.na_out), silent = TRUE)
