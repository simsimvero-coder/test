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
