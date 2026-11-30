# =============================================================================
# paper1_v36.R  (standalone; run after run_all.R)   Paper 1, additions of v36.
#   A. Three estimands for the calendar-year trend (OR per year):
#        1 national trend including the changing case mix: year + centre (M0);
#        2 national trend standardised for acute presentation: M0 + acute, and
#          the primary model M1 (age, sex, logit EuroSCORE II, previous cardiac
#          surgery) with and without acute presentation;
#        3 trend within the acute and within the non-acute group (M1).
#      The primary total model M1 does not contain acute presentation; rows 2 show
#      what explicit adjustment changes.
#   B. Selection versus adjustment: the same year trend in M0 (all patients), M0
#      restricted to the M1 complete cases, M1, M1 without EuroSCORE II in the same
#      patients and in all patients available for that model, and M1 from 2018.
#   C. Failure to rescue (in-hospital death after a major complication), sensitivity
#      for the number of complications: (a) as in the primary analysis (missing
#      components counted as absent), (b) number of complications only when all
#      components are recorded, (c) no adjustment for the number of complications.
# Complete-case analysis; random centre intercept as in the primary analysis.
# Output: results/complete_case/paper1_v36/overzicht_paper1_v36.txt
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper1_v36"
options(width = 230)
log_msg("Start paper1_v36")
specs <- load_derived("specs.rds")
cc <- analysis_datasets()
OUTS <- c(comp_primary = "Primary composite", dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality")
OUTS <- OUTS[names(OUTS) %in% names(cc[[1]])]
end_of <- function(v) if (v == "d1y") CONFIG$d1y_last_year else max(CONFIG$study_years)
safe <- function(expr, what) tryCatch(expr, error = function(e) { log_msg("  skipped (", what, "): ", conditionMessage(e)); NULL })
NO_ES2 <- c("age", "female", "prior_cs")
trend <- function(v, covs, dl0, same_as = NULL) {
  f <- build_formula(v, covs, specs)
  dl <- complete_for(if (is.null(same_as)) dl0 else complete_for(dl0, build_formula(v, same_as, specs)), f)
  fit <- safe(fit_pooled(f, dl), paste(v, paste(covs, collapse = "+")))
  p <- if (is.null(fit)) NULL else fit$pooled[fit$pooled$term == "year_c"]
  if (is.null(p) || !nrow(p)) return(data.table(n = nrow(dl[[1]]), events = sum(dl[[1]][[v]] == 1), or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  data.table(n = nrow(dl[[1]]), events = sum(dl[[1]][[v]] == 1), or = exp(p$estimate), lower = exp(p$lower), upper = exp(p$upper), p = p$p)
}
base <- function(v, from = min(CONFIG$study_years)) lapply(cc, function(d) d[!is.na(get(v)) & !is.na(acute) & year >= from & year <= end_of(v)])

# ---- A. Three estimands ------------------------------------------------------------------
A <- rbindlist(lapply(names(OUTS), function(v) { dl <- base(v); log_msg("A ", v)
  rbind(cbind(estimand = "1 National, incl. changing case mix", model = "year + centre (M0)", trend(v, character(0), dl)),
        cbind(estimand = "2 Standardised for acute presentation", model = "M0 + acute", trend(v, "acute", dl)),
        cbind(estimand = "2 Standardised for acute presentation", model = "M1 (primary total model, no acute term)", trend(v, COVARS_M1, dl)),
        cbind(estimand = "2 Standardised for acute presentation", model = "M1 + acute", trend(v, c(COVARS_M1, "acute"), dl)),
        cbind(estimand = "3 Within group", model = "M1, acute group", trend(v, COVARS_M1, lapply(dl, function(d) d[acute == 1]))),
        cbind(estimand = "3 Within group", model = "M1, non-acute group", trend(v, COVARS_M1, lapply(dl, function(d) d[acute == 0]))))[, outcome := v][] }))
A2 <- cc[[1]][!is.na(acute), .(operations = .N, acute_pct = round(100 * mean(acute == 1), 1)), by = year][order(year)]
write_out(A, SUB, "A_three_estimands"); write_out(A2, SUB, "A2_share_acute_per_year")

# ---- B. Selection versus adjustment ----------------------------------------------------------
B <- rbindlist(lapply(names(OUTS), function(v) { dl <- base(v); log_msg("B ", v)
  rbind(cbind(model = "M0, all patients", trend(v, character(0), dl)),
        cbind(model = "M0, restricted to M1 complete cases", trend(v, character(0), dl, same_as = COVARS_M1)),
        cbind(model = "M1 (primary)", trend(v, COVARS_M1, dl)),
        cbind(model = "M1 without EuroSCORE II, same patients as M1", trend(v, NO_ES2, dl, same_as = COVARS_M1)),
        cbind(model = "M1 without EuroSCORE II, all patients available", trend(v, NO_ES2, dl)),
        cbind(model = "M1, operations from 2018", trend(v, COVARS_M1, base(v, 2018))))[, outcome := v][] }))
write_out(B, SUB, "B_selection_versus_adjustment")

# ---- C. Failure to rescue: number of complications -------------------------------------------
comp <- intersect(c("stroke_major", "renal", "gi"), names(cc[[1]]))
C <- NULL; C0 <- NULL
if (length(comp) == 3 && all(c("major_compl", "dzh", "n_compl") %in% names(cc[[1]]))) {
  ftr_l <- lapply(cc, function(d) { d <- copy(d[major_compl %in% 1 & !is.na(dzh) & !is.na(acute)])
    m <- as.matrix(d[, ..comp]); d[, n_compl_strict := fifelse(rowSums(is.na(m)) == 0, rowSums(m == 1, na.rm = TRUE), NA_real_)]
    d[, ftr := dzh]; d })
  C0 <- ftr_l[[1]][, .(patients_with_major_complication = .N, deaths = sum(ftr == 1), ftr_pct = round(100 * mean(ftr == 1), 1),
                       all_components_recorded = sum(!is.na(n_compl_strict)), some_component_missing = sum(is.na(n_compl_strict)))]
  C <- rbindlist(lapply(list(All = NULL, Acute = 1L, "Non-acute" = 0L), function(g) { dl <- if (is.null(g)) ftr_l else lapply(ftr_l, function(d) d[acute == g])
    rbind(cbind(adjustment = "(a) number of complications, as in primary analysis", trend("ftr", c(COVARS_M1, "n_compl"), dl)),
          cbind(adjustment = "(b) number of complications, all components recorded", trend("ftr", c(COVARS_M1, "n_compl_strict"), dl)),
          cbind(adjustment = "(c) no adjustment for number of complications", trend("ftr", COVARS_M1, dl))) }), idcol = "group")
  write_out(C, SUB, "C_ftr_number_of_complications"); write_out(C0, SUB, "C0_ftr_counts")
} else log_msg("C skipped: components of the major complication not all present in the cohort")

fmt <- function(d) { d <- copy(d); d[, OR := sprintf("%.3f (%.3f-%.3f)", or, lower, upper)][, p := signif(p, 3)][] }
out <- c(sprintf("Paper 1, v36 additions - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "OR per calendar year (95% CI).", "",
  "==== A. Drie estimands voor de jaartrend ====",
  capture.output(print(fmt(A)[, .(outcome, estimand, model, n, events, OR, p)], nrows = 200, row.names = FALSE)), "",
  "==== A2. Aandeel acuut per jaar ====", capture.output(print(A2, row.names = FALSE)), "",
  "==== B. Selectie versus correctie ====",
  capture.output(print(fmt(B)[, .(outcome, model, n, events, OR, p)], nrows = 200, row.names = FALSE)), "",
  "==== C. Failure to rescue: gevoeligheid voor het aantal complicaties (OR per jaar) ====",
  if (is.null(C)) "(niet uitgevoerd)" else c(capture.output(print(C0, row.names = FALSE)), "",
    capture.output(print(fmt(C)[, .(group, adjustment, n, events, OR, p)], nrows = 200, row.names = FALSE))))
f_out <- file.path(out_dir(SUB), "overzicht_paper1_v36.txt")
writeLines(out, f_out); cat(out, sep = "\n")
log_msg("Done. Overview in ", f_out)
