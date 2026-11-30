# =============================================================================
# perfusie_alle_data.R  (one file; run after run_all.R has created data/derived)
# 2013-2024 (one-year mortality up to CONFIG$d1y_last_year), separately for
#   All patients, Acute (urgentie 30/40 or acute dissection code) and
#   Elective (urgentie 10 without dissection code; urgent operations are only in "All").
# Association of five perfusion variables with outcome:
#   nadir temperature (per 2 C lower, and deep <=20 / mild-normothermia >28 vs moderate),
#   circulatory arrest yes/no, circulatory arrest duration (per 10 min, arrest patients),
#   cardiopulmonary bypass (CPB) time (per 30 min), aortic cross-clamp time (per 30 min).
# Adjustment (all models):
#   case mix: age (spline), sex, logit EuroSCORE II, previous cardiac surgery, calendar
#             year, acute presentation, acute dissection;
#   procedure: aortic root, descending aorta, concomitant valve surgery, CABG, FET;
#   centre and number of operations per centre:
#     MODEL 1 (primary): centre as fixed effect (patients compared within their own
#             centre) + centre-year volume (operations in that centre in that year,
#             per 10); CR2 standard errors clustered by centre (Satterthwaite).
#     MODEL 2: random centre intercept + centre mean annual volume (per 10) +
#             yearly deviation from that mean (per 10); Wald confidence intervals.
# Each variable separately (a); the perfusion STRATEGY together (c): temperature per
#   2 C lower + arrest yes/no + arrest duration (0 when no arrest, so its OR applies
#   within arrest patients); and all five together (b): strategy + CPB + cross-clamp
#   time (CPB and cross-clamp time mainly reflect operative complexity and
#   intraoperative problems, not a chosen strategy).
# Data rules (counted in section 0, records are not removed from the cohort):
#   CPB time recorded as 0 and arrest duration 0 with arrest = yes are treated as
#   missing for that variable, because every patient had cardiopulmonary bypass.
# Output: results/<method>/perfusion_all_data/overzicht_perfusie_alle_data.txt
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
suppressMessages({ library(data.table); library(splines); library(ggplot2) })
cat("Projectmap:", getwd(), "\nGebruikt cohort: data/derived/cohort.rds, gemaakt op",
    format(file.mtime(file.path(CONFIG$derived_dir, "cohort.rds")), "%Y-%m-%d %H:%M"), "\n")
SUB <- paste0("perfusion_all_data_", group_def())
options(width = 250)
log_msg("Start perfusie_alle_data")

specs <- load_derived("specs.rds")
d0 <- copy(load_derived("cohort.rds"))[!is.na(acute)]
d0[, centrum := as.character(centrum)]
d0[, grp := group_of(d0)]; d0[is.na(grp), grp := "Neither group"]
GROUPS <- c("All", group_labels())

# ---- 0. Data rules ---------------------------------------------------------------------------
N0 <- data.table(
  item = c("Patients", "CPB time recorded", "CPB time = 0 (set to missing)", "Cross-clamp time recorded",
           "Circulatory arrest yes", "Arrest yes, duration recorded > 0", "Arrest yes, duration = 0 (set to missing)",
           "Arrest no, duration > 0 recorded (duration ignored)", "Nadir temperature recorded"),
  n = c(nrow(d0), sum(!is.na(d0$ecc_min)), sum(d0$ecc_min %in% 0), sum(!is.na(d0$aox_min)),
        sum(d0$circ_arrest_b %in% 1), sum(d0$circ_arrest_b %in% 1 & d0$ca_min > 0, na.rm = TRUE),
        sum(d0$circ_arrest_b %in% 1 & d0$ca_min %in% 0), sum(d0$circ_arrest_b %in% 0 & d0$ca_min > 0, na.rm = TRUE),
        sum(!is.na(d0$temp_min))))
d0[, `:=`(
  temp_low2 = -temp_min / 2,
  temp_cat  = factor(fcase(temp_min <= 20, "Deep", temp_min <= 28, "Moderate", temp_min > 28, "Mild"), c("Moderate", "Deep", "Mild")),
  arrest    = as.integer(circ_arrest_b),
  ca10      = fifelse(circ_arrest_b %in% 1 & ca_min > 0, ca_min / 10, NA_real_),
  ca10_all  = fcase(circ_arrest_b %in% 0, 0, circ_arrest_b %in% 1 & ca_min > 0, ca_min / 10, default = NA_real_),
  cpb30     = fifelse(ecc_min > 0, ecc_min / 30, NA_real_),
  aox30     = aox_min / 30)]
# Centre volume: operations per centre per year (all groups), per 10
cy <- d0[, .(vol_year = .N), by = .(centrum, year)]
d0 <- merge(d0, cy, by = c("centrum", "year"))
d0[, vol_mean := mean(vol_year[!duplicated(year)]), by = centrum]
d0[, `:=`(vol10 = vol_year / 10, volb10 = vol_mean / 10, volw10 = (vol_year - vol_mean) / 10)]

OUTS <- c(dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality",
          comp_primary = "Primary composite", stroke_def = "Stroke with permanent deficit",
          renal = "Renal failure", major_compl = "Major complication")
OUTS <- OUTS[names(OUTS) %in% names(d0)]
EXPO <- list(
  temp_low2 = c(temp_low2 = "Nadir temperature, per 2 C lower"),
  temp_cat  = c(temp_catDeep = "Deep (<=20 C) vs moderate (20.1-28 C)", temp_catMild = "Mild/normothermia (>28 C) vs moderate"),
  arrest    = c(arrest = "Circulatory arrest, yes vs no"),
  ca10      = c(ca10 = "Arrest duration, per 10 min (arrest patients)"),
  cpb30     = c(cpb30 = "CPB time, per 30 min"),
  aox30     = c(aox30 = "Cross-clamp time, per 30 min"))
STRAT_TERMS <- c(temp_low2 = "Nadir temperature, per 2 C lower", arrest = "Circulatory arrest, yes vs no",
                 ca10_all = "Arrest duration, per 10 min (within arrest)")
ALL_TERMS <- c(temp_low2 = "Nadir temperature, per 2 C lower", arrest = "Circulatory arrest, yes vs no",
               ca10_all = "Arrest duration, per 10 min (within arrest)", cpb30 = "CPB time, per 30 min",
               aox30 = "Cross-clamp time, per 30 min")
end_of <- function(v) if (v == "d1y") CONFIG$d1y_last_year else max(CONFIG$study_years)
safe <- function(expr, what) tryCatch(expr, error = function(e) { log_msg("  skipped (", what, "): ", conditionMessage(e)); NULL })
base_terms <- function(d) {
  t <- c("year_c", covar_terms(COVARS_M1, specs), "acute", "acute_dissection",
         "root_inv", "desc_inv", "conc_valve", "conc_cabg", "hybrid_fet")
  t[vapply(t, function(x) { v <- all.vars(as.formula(paste("~", x)))
    all(v %in% names(d)) && all(vapply(v, function(z) uniqueN(d[[z]][!is.na(d[[z]])]) > 1, logical(1))) }, logical(1))]
}
cc_rows <- function(d, f) d[complete.cases(d[, intersect(all.vars(f), names(d)), with = FALSE])]
m1_fit <- function(v, xs, d) {             # centre fixed effect + centre-year volume, CR2
  f <- as.formula(paste(v, "~", paste(c(xs, base_terms(d), "vol10", "factor(centrum)"), collapse = " + ")), env = globalenv())
  dd <- cc_rows(d, f)
  m <- suppressWarnings(glm(f, binomial, dd))
  ct <- clubSandwich::coef_test(m, vcov = "CR2", cluster = dd$centrum, test = "Satterthwaite")
  ct <- ct[ct$Coef %in% c(xs_terms(xs, dd), "vol10"), ]; tq <- qt(.975, ct$df_Satt)
  list(n = nrow(dd), events = sum(dd[[v]] == 1),
       res = data.table(term = ct$Coef, or = exp(ct$beta), lower = exp(ct$beta - tq * ct$SE), upper = exp(ct$beta + tq * ct$SE), p = ct$p_Satt))
}
m2_fit <- function(v, xs, d) {             # random centre intercept + centre mean volume + yearly deviation
  f <- as.formula(paste(v, "~", paste(c(xs, base_terms(d), "volb10", "volw10", "(1 | centrum)"), collapse = " + ")), env = globalenv())
  dd <- cc_rows(d, f)
  m <- lme4::glmer(f, dd, binomial, control = lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
  cf <- summary(m)$coefficients; keep <- intersect(c(xs_terms(xs, dd), "volb10", "volw10"), rownames(cf))
  list(n = nrow(dd), events = sum(dd[[v]] == 1),
       res = data.table(term = keep, or = exp(cf[keep, 1]), lower = exp(cf[keep, 1] - 1.96 * cf[keep, 2]),
                        upper = exp(cf[keep, 1] + 1.96 * cf[keep, 2]), p = cf[keep, 4]))
}
xs_terms <- function(xs, d) unlist(lapply(xs, function(x) if (x == "temp_cat") c("temp_catDeep", "temp_catMild") else x))
lab_of <- function(t) { l <- c(unlist(unname(EXPO)), ALL_TERMS, vol10 = "Centre-year volume, per 10",
                               volb10 = "Centre mean annual volume, per 10", volw10 = "Yearly deviation from centre mean, per 10")
                        ifelse(t %in% names(l), l[t], t) }

rows <- list()
SETS <- list("c. strategy together" = names(STRAT_TERMS), "b. all five together" = names(ALL_TERMS))
for (g in GROUPS) for (v in names(OUTS)) {
  d <- d0[!is.na(get(v)) & year <= end_of(v)]
  if (g != "All") d <- d[grp == g]
  if (sum(d[[v]] == 1) < 20) { log_msg(g, " / ", v, ": fewer than 20 events, skipped"); next }
  log_msg(g, " / ", v)
  for (ex in names(EXPO)) for (mod in c("M1", "M2")) {
    r <- safe(if (mod == "M1") m1_fit(v, ex, d) else m2_fit(v, ex, d), paste(g, v, ex, mod))
    if (is.null(r)) next
    rows[[length(rows) + 1]] <- cbind(data.table(group = g, outcome = v, analysis = "a. separately", exposure = ex, model = mod, n = r$n, events = r$events), r$res)
  }
  for (an in names(SETS)) for (mod in c("M1", "M2")) {
    r <- safe(if (mod == "M1") m1_fit(v, SETS[[an]], d) else m2_fit(v, SETS[[an]], d), paste(g, v, an, mod))
    if (is.null(r)) next
    rows[[length(rows) + 1]] <- cbind(data.table(group = g, outcome = v, analysis = an, exposure = "set", model = mod, n = r$n, events = r$events), r$res)
  }
}
R <- rbindlist(rows)
R[, label := lab_of(term)]
R[!grepl("^vol", term), p_bh := p.adjust(p, "BH"), by = .(group, analysis, model)]
write_out(R, SUB, "perfusion_outcome_all_data")

# ---- Overview ------------------------------------------------------------------------------------
ci <- function(o, l, u, p) paste0(sprintf("%.2f (%.2f-%.2f)", o, l, u), fifelse(p < .05, "*", ""))
tab <- function(an, mod, vol = FALSE, g = "All") {
  x <- R[group == g & analysis == an & model == mod & (if (vol) grepl("^vol", term) else !grepl("^vol", term))]
  if (!nrow(x)) return("(geen resultaten)")
  x[, cell := ci(or, lower, upper, p)]
  w <- dcast(x, label ~ outcome, value.var = "cell", fun.aggregate = function(z) z[1])
  setcolorder(w, c("label", intersect(names(OUTS), names(w))))
  capture.output(print(w, row.names = FALSE))
}
nn <- R[analysis == "a. separately" & model == "M1", .(n = n[1], events = events[1]), by = .(group, outcome, exposure)]
out <- c(sprintf("Perfusion and outcome 2013-2024 - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), paste("Groups:", GROUP_DEFS[[group_def()]]),
  "OR (95%-BI); * P < .05 (ongecorrigeerd; P_BH per groep staat onderaan).",
  "PRIMAIRE UITKOMST artikel 3: eenjaarssterfte (d1y); primair model: 1c (strategie samen). Bypass- en klemtijd (1a, 1b) zijn markers van complexiteit, geen strategie.",
  "Correctie altijd: case mix (leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie, jaar, acuut*, acute dissectie*) + procedure (wortel, descendens, klep, CABG, FET).",
  "   * weggelaten waar constant binnen de groep (acuut in Acuut en Electief; acute dissectie in Electief).",
  "HOOFDMODEL (1): centrum als vast effect + aantal operaties van het centrum in dat jaar; CR2 per centrum.",
  "GEVOELIGHEID (2): random intercept centrum + gemiddeld centrumvolume + jaarlijkse afwijking.", "",
  "==== 0. Data (alle patienten) ====", capture.output(print(N0, row.names = FALSE)),
  capture.output(print(group_counts(d0), row.names = FALSE)), "")
for (g in GROUPS) out <- c(out,
  sprintf("######################## %s ########################", toupper(g)), "",
  sprintf("==== %s 1c. STRATEGIE samen (temperatuur + arrest ja/nee + arresttijd), hoofdmodel ====", g), tab("c. strategy together", "M1", g = g), "",
  sprintf("==== %s 1a. Elk kenmerk apart, hoofdmodel ====", g), tab("a. separately", "M1", g = g), "",
  sprintf("==== %s 1b. Alle vijf samen (strategie + bypasstijd + klemtijd), hoofdmodel ====", g), tab("b. all five together", "M1", g = g), "",
  "     Volume-effect in 1b (aantal operaties centrum per jaar, per 10):", tab("b. all five together", "M1", vol = TRUE, g = g), "",
  sprintf("==== %s 2c. Strategie samen, random intercept ====", g), tab("c. strategy together", "M2", g = g), "",
  "     Volume-effect in 2c (gemiddeld centrumvolume en jaarlijkse afwijking, per 10):", tab("c. strategy together", "M2", vol = TRUE, g = g), "",
  sprintf("==== %s 2a. Elk kenmerk apart, random intercept ====", g), tab("a. separately", "M2", g = g), "",
  sprintf("==== %s 2b. Alle vijf samen, random intercept ====", g), tab("b. all five together", "M2", g = g), "")
out <- c(out, "==== Aantallen per analyse (1a): patienten ====",
  capture.output(print(dcast(nn, group + exposure ~ outcome, value.var = "n"), row.names = FALSE)),
  "==== Aantallen per analyse (1a): events ====",
  capture.output(print(dcast(nn, group + exposure ~ outcome, value.var = "events"), row.names = FALSE)), "",
  "==== P_BH (Benjamini-Hochberg per groep en analyse), hoofdmodel ====",
  capture.output(print(R[model == "M1" & !is.na(p_bh), .(group, analysis, outcome, label, n, events,
                          OR = sprintf("%.2f (%.2f-%.2f)", or, lower, upper), p = signif(p, 3), p_bh = signif(p_bh, 3))],
                       nrows = 3000, row.names = FALSE)))
f_out <- file.path(out_dir(SUB), "overzicht_perfusie_alle_data.txt")
writeLines(out, f_out)

# ---- Figure: main analysis, all five together -------------------------------------------------------
fp <- R[analysis == "c. strategy together" & model == "M1" & !grepl("^vol", term)]
if (nrow(fp)) {
  fp[, outcome := factor(outcome, levels = rev(names(OUTS)), labels = rev(OUTS))]
  fp[, group := factor(group, GROUPS)]
  p <- ggplot(fp, aes(or, outcome, colour = group)) + geom_vline(xintercept = 1, colour = "grey50") +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0, linewidth = .8, position = position_dodge(.6)) +
    geom_point(size = 2.2, position = position_dodge(.6)) + scale_x_log10() + facet_wrap(~ label, ncol = 3) +
    scale_colour_manual(values = setNames(c("#9E9E9E", "#1B5E4B", "#5FAE88"), GROUPS), name = NULL) +
    labs(x = "Odds ratio (95% CI), log scale", y = NULL,
         caption = "Perfusion strategy model, 2013-2024; adjusted for case mix, procedure, centre (fixed effect) and centre-year volume; CR2 by centre.") +
    theme_pub() + theme(plot.background = element_rect(fill = "white", colour = NA))
  save_fig(p, SUB, "perfusion_strategy_outcome_by_group", 13, 6)
}
cat("\n\n============ KLAAR ============\nOverzicht:", normalizePath(f_out), "\n")
for (g in GROUPS) writeLines(c("", sprintf("==== %s: strategie samen (hoofdmodel) ====", g), tab("c. strategy together", "M1", g = g)))
log_msg("Done. Overview in ", f_out)
