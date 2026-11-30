# =============================================================================
# perfusie_uitkomst.R  (one file; run after run_all.R has created data/derived)
# Outcomes per centre, and the relation between perfusion method and outcome.
# Centres are shown only with their anonymised letter and ordered by volume; no
# ranking is made. Groups: All, Acute (urgentie 30/40 or acute dissection code),
# Elective (urgentie 10 without dissection code). Periods: 2013-2024, 2018-2024.
#   A. Outcome variation between centres (case-mix adjusted random-intercept models):
#      median odds ratio (MOR), ICC, test of the centre variance, and the share of
#      that variance explained by centre perfusion practice (centre % deep
#      hypothermia, % circulatory arrest, % FET, and % antegrade cerebral perfusion
#      where recorded).
#   A2. Observed/expected (O/E) per centre with exact 95% CI and funnel position.
#   B. Perfusion method -> outcome, patient level: logistic regression with CR2
#      standard errors clustered by centre (Satterthwaite). Two adjustment sets:
#        case mix: age (spline), sex, logit EuroSCORE II, previous cardiac surgery,
#                  calendar year, acute dissection (and acute presentation in All);
#        + procedure: aortic root, descending aorta, concomitant valve surgery, CABG
#                  and FET (not when FET is the exposure);
#        + centre (PRIMARY): case mix + procedure + centre as fixed effect, i.e. patients
#                  are compared only with patients from the same centre. Centre-level
#                  differences (team, experience, ICU care, volume) cannot explain these
#                  estimates; centres that (almost) always use the same method do not
#                  contribute (column centres_contributing).
#      Exposures: nadir temperature category (deep <=20, moderate 20.1-28 = reference,
#      mild/normothermia >28 C); deep hypothermia yes/no; nadir temperature per 2 C
#      lower; circulatory arrest; arrest duration per 10 min (arrest patients);
#      antegrade cerebral perfusion (patients with a recorded value); FET.
#      Benjamini-Hochberg over outcomes and exposures within group, period and model.
#   C. Within- and between-centre effect (Mundlak): the exposure split into the
#      centre mean (centre strategy; per 10 percentage points for yes/no exposures)
#      and the patient's deviation from it, with the procedure adjustment set.
#      The between-centre effect compares centre strategies and is less affected by
#      the choice for an individual patient (confounding by indication), but rests
#      on 15 centres.
#   D. Centre level: Spearman correlation of centre O/E with centre practice.
#   E. Data check: cardiopulmonary bypass time recorded as 0 and circulatory arrest
#      time of 1-2 minutes, per centre (counted only; nothing is removed or changed).
# All analyses are observational and exploratory. Writes only aggregate numbers.
# Output: results/<method>/perfusion_outcome/
# Use in RGui:  source(file.choose())   and choose this file.
# =============================================================================

# ---- 0. Project folder and settings -------------------------------------------------------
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
if (!file.exists(file.path(CONFIG$derived_dir, "cohort.rds"))) {
  cat("data/derived/cohort.rds ontbreekt: 01 en 02 worden nu gedraaid\n")
  source("01_data_validation.R"); source("02_cohort_descriptives.R")
}
cat("Projectmap:", getwd(), "\nRuwe dataset volgens 00_config.R:", CONFIG$raw_data_path, "\n")
cat("Gebruikt cohort: data/derived/cohort.rds, gemaakt op",
    format(file.mtime(file.path(CONFIG$derived_dir, "cohort.rds")), "%Y-%m-%d %H:%M"), "\n")
SUB <- paste0("perfusion_outcome_", group_def())
options(width = 250)
log_msg("Start perfusie_uitkomst")

# ---- 1. Data -----------------------------------------------------------------------------
specs <- load_derived("specs.rds")
co <- copy(load_derived("cohort.rds"))
co[, centrum := as.character(centrum)]
co[, grp := group_of(co)]
co[, `:=`(
  temp_cat  = factor(fcase(temp_min <= 20, "Deep", temp_min <= 28, "Moderate", temp_min > 28, "Mild"),
                     c("Moderate", "Deep", "Mild")),
  deep      = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)),
  temp_low2 = -temp_min / 2,
  arrest    = as.integer(circ_arrest_b),
  ca10      = fifelse(circ_arrest_b %in% 1 & ca_min > 0, ca_min / 10, NA_real_),
  scp       = fifelse(is.na(sacp_group), NA_integer_, as.integer(sacp_group == "Antegrade")),
  fet       = as.integer(hybrid_fet))]
OUTS <- c(dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality",
          comp_primary = "Primary composite", stroke_def = "Stroke with permanent deficit",
          stroke_nodef = "Stroke/TIA without deficit", renal = "Renal failure",
          vent24 = "Ventilation >24 h", reintub = "Reintubation", major_compl = "Major complication")
OUTS <- OUTS[names(OUTS) %in% names(co)]
EXPO <- list(
  temp_cat  = list(var = "temp_cat",  label = "Nadir temperature: deep (<=20 C) / mild-normothermia (>28 C) vs moderate",
                   terms = c(temp_catDeep = "Deep (<=20 C) vs moderate", temp_catMild = "Mild/normothermia (>28 C) vs moderate")),
  deep      = list(var = "deep",      label = "Deep hypothermia (<=20 C) yes vs no", terms = c(deep = "Deep hypothermia")),
  temp_low2 = list(var = "temp_low2", label = "Nadir temperature, per 2 C lower", terms = c(temp_low2 = "Per 2 C lower")),
  arrest    = list(var = "arrest",    label = "Circulatory arrest yes vs no", terms = c(arrest = "Circulatory arrest")),
  ca10      = list(var = "ca10",      label = "Arrest duration per 10 min (arrest patients)", terms = c(ca10 = "Arrest per 10 min")),
  scp       = list(var = "scp",       label = "Antegrade cerebral perfusion yes vs no (recorded)", terms = c(scp = "Antegrade cerebral perfusion")),
  fet       = list(var = "fet",       label = "FET / combined open-endovascular yes vs no", terms = c(fet = "FET")))
PERIODS <- list("2013-2024" = range(CONFIG$study_years), "2018-2024" = c(2018L, max(CONFIG$study_years)))
GROUPS  <- c("All", group_labels())
end_of  <- function(v) if (v == "d1y") CONFIG$d1y_last_year else max(CONFIG$study_years)
safe    <- function(expr, what) tryCatch(expr, error = function(e) { log_msg("  skipped (", what, "): ", conditionMessage(e)); NULL })
sel     <- function(per, g) { r <- PERIODS[[per]]; d <- co[year >= r[1] & year <= r[2]]; if (g == "All") d[!is.na(acute)] else d[grp %in% g] }

# adjustment terms; covariates that are constant in the data are left out
adj_terms <- function(d, g, set, expo) {
  t <- c("year_c", covar_terms(COVARS_M1, specs), "acute_dissection", if (g == "All") "acute")
  if (set %in% c("procedure", "centre")) t <- c(t, "root_inv", "desc_inv", "conc_valve", "conc_cabg", if (expo != "fet") "hybrid_fet")
  if (set == "centre") t <- c(t, "factor(centrum)")
  t[vapply(t, function(x) { v <- all.vars(as.formula(paste("~", x))); all(v %in% names(d)) &&
    all(vapply(v, function(z) uniqueN(d[[z]][!is.na(d[[z]])]) > 1, logical(1))) }, logical(1))]
}
cc_rows <- function(d, f) d[complete.cases(d[, intersect(all.vars(f), names(d)), with = FALSE])]
cr2_rows <- function(m, d, terms) {
  ct <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite")
  ct <- ct[ct$Coef %in% terms, ]; tq <- qt(.975, ct$df_Satt)
  data.table(term = ct$Coef, or = exp(ct$beta), lower = exp(ct$beta - tq * ct$SE), upper = exp(ct$beta + tq * ct$SE),
             df = ct$df_Satt, p = ct$p_Satt)
}

var_rows <- list(); oe_rows <- list(); b_rows <- list(); c_rows <- list(); d_rows <- list()
for (per in names(PERIODS)) for (g in GROUPS) {
  D0 <- sel(per, g); r <- PERIODS[[per]]; ny <- r[2] - r[1] + 1
  cen <- D0[, .(n_centre = .N, vol_mean = round(.N / ny, 1),
                c_deep = 100 * mean(deep, na.rm = TRUE), c_temp = as.numeric(median(temp_min, na.rm = TRUE)),
                c_arrest = 100 * mean(arrest, na.rm = TRUE), c_ca = as.numeric(median(ca10 * 10, na.rm = TRUE)),
                c_fet = 100 * mean(fet, na.rm = TRUE),
                c_scp = if (sum(!is.na(scp)) >= 10) 100 * mean(scp, na.rm = TRUE) else NA_real_), by = .(centrum, centre_lab)]
  for (v in names(OUTS)) {
    d <- D0[!is.na(get(v)) & year <= end_of(v)]
    if (sum(d[[v]] == 1) < 20) next
    log_msg(per, " / ", g, " / ", v)
    # ---- A. variation between centres ----
    rhs <- paste(adj_terms(d, g, "case", ""), collapse = " + ")
    f0 <- as.formula(paste(v, "~", rhs), env = globalenv())
    da <- cc_rows(d, f0)
    m0 <- glm(f0, binomial, da)
    da[, expected := fitted(m0)]
    va <- safe({
      fr <- lme4::glmer(as.formula(paste(v, "~", rhs, "+ (1 | centrum)"), env = globalenv()), da, binomial,
                        control = lme4::glmerControl(optimizer = "bobyqa"))
      s2 <- as.numeric(lme4::VarCorr(fr)$centrum)
      lr <- max(0, 2 * (as.numeric(logLik(fr)) - as.numeric(logLik(m0))))
      dp <- merge(da, cen[, .(centrum, c_deep, c_arrest, c_fet, c_scp)], by = "centrum")
      pr <- c("c_deep", "c_arrest", "c_fet", if (g != group_labels()[2] && all(!is.na(cen$c_scp))) "c_scp")
      dp[, (pr) := lapply(.SD, function(x) x / 10), .SDcols = pr]
      fp <- lme4::glmer(as.formula(paste(v, "~", rhs, "+", paste(pr, collapse = " + "), "+ (1 | centrum)"), env = globalenv()), dp, binomial,
                        control = lme4::glmerControl(optimizer = "bobyqa"))
      s2p <- as.numeric(lme4::VarCorr(fp)$centrum)
      data.table(var_centre = s2, mor = exp(sqrt(2 * s2) * qnorm(.75)), icc = s2 / (s2 + pi^2 / 3),
                 p_centre_variance = 0.5 * pchisq(lr, 1, lower.tail = FALSE),
                 practice_in_model = paste(sub("c_", "", pr), collapse = "+"),
                 mor_after_practice = exp(sqrt(2 * s2p) * qnorm(.75)),
                 variance_explained_pct = if (s2 > 1e-8) 100 * (1 - s2p / s2) else NA_real_)
    }, paste("glmer", per, g, v))
    if (is.null(va)) va <- data.table(var_centre = NA_real_)
    var_rows[[length(var_rows) + 1]] <- cbind(data.table(period = per, group = g, outcome = v, n = nrow(da), events = sum(da[[v]] == 1),
                                                         crude_pct = 100 * mean(da[[v]] == 1)), va)
    # ---- A2. O/E per centre ----
    oe <- da[, .(n = .N, observed = sum(get(v) == 1), expected = sum(expected)), by = .(centrum, centre_lab)]
    oe[, `:=`(crude_pct = 100 * observed / n, oe = observed / expected,
              oe_lower = qchisq(.025, 2 * observed) / 2 / expected, oe_upper = qchisq(.975, 2 * (observed + 1)) / 2 / expected)]
    oe[, position := fcase(observed > qpois(.999, expected), "above 99.8% limit", observed < qpois(.001, expected), "below 99.8% limit",
                           observed > qpois(.975, expected), "above 95% limit", observed < qpois(.025, expected), "below 95% limit",
                           default = "within limits")]
    oe_rows[[length(oe_rows) + 1]] <- merge(cen[, .(centrum, vol_mean)], oe, by = "centrum")[, `:=`(period = per, group = g, outcome = v)][]
    # ---- D. centre level ----
    ce <- merge(oe[, .(centrum, oe)], cen, by = "centrum")
    for (pv in c("c_deep", "c_temp", "c_arrest", "c_ca", "c_fet", "c_scp")) {
      x <- ce[!is.na(get(pv))]; if (nrow(x) < 5) next
      s <- suppressWarnings(cor.test(x$oe, x[[pv]], method = "spearman"))
      d_rows[[length(d_rows) + 1]] <- data.table(period = per, group = g, outcome = v, practice = sub("c_", "", pv),
                                                 centres = nrow(x), spearman = unname(s$estimate), p = s$p.value)
    }
    # ---- B and C. exposure -> outcome ----
    for (ex in names(EXPO)) {
      e <- EXPO[[ex]]; de <- d[!is.na(get(e$var))]
      if (e$var == "temp_cat") { if (min(table(de$temp_cat)) < 10) next } else if (uniqueN(de[[e$var]]) < 2) next
      for (set in c("centre", "procedure", "case")) {
        f <- as.formula(paste(v, "~", e$var, "+", paste(adj_terms(de, g, set, ex), collapse = " + ")), env = globalenv())
        dd <- cc_rows(de, f); if (sum(dd[[v]] == 1) < 20 || uniqueN(dd$centrum) < 4) next
        res <- safe(cr2_rows(suppressWarnings(glm(f, binomial, dd)), dd, names(e$terms)), paste(per, g, v, ex, set))
        if (is.null(res) || !nrow(res)) next
        # centres that contribute to a within-centre comparison: >= 5 patients with and >= 5 without
        # (temperature category: >= 5 deep and >= 5 moderate; continuous exposures: all centres)
        inf_c <- if (ex == "temp_cat") dd[, sum(temp_cat == "Deep") >= 5 & sum(temp_cat == "Moderate") >= 5, by = centrum][, sum(V1)] else
                 if (ex %in% c("deep", "arrest", "scp", "fet")) dd[, sum(get(e$var) == 1) >= 5 & sum(get(e$var) == 0) >= 5, by = centrum][, sum(V1)] else
                 uniqueN(dd$centrum)
        b_rows[[length(b_rows) + 1]] <- cbind(data.table(period = per, group = g, outcome = v, exposure = ex, adjustment = set,
                                                         n = nrow(dd), events = sum(dd[[v]] == 1), centres = uniqueN(dd$centrum),
                                                         centres_contributing = inf_c),
                                              res[, .(contrast = e$terms[term], or, lower, upper, p)])
      }
      if (ex == "temp_cat") next
      f <- as.formula(paste(v, "~ xw + xb +", paste(adj_terms(de, g, "procedure", ex), collapse = " + ")), env = globalenv())
      dd <- cc_rows(de, update(f, as.formula(paste(". ~ . +", e$var))))
      if (sum(dd[[v]] == 1) < 20 || uniqueN(dd$centrum) < 4) next
      binary <- ex %in% c("deep", "arrest", "scp", "fet")
      dd[, xb := mean(get(e$var)), by = centrum]; dd[, xw := get(e$var) - xb]
      if (binary) dd[, xb := xb * 10]
      res <- safe(cr2_rows(glm(f, binomial, dd), dd, c("xw", "xb")), paste("mundlak", per, g, v, ex))
      if (is.null(res) || nrow(res) < 2) next
      c_rows[[length(c_rows) + 1]] <- data.table(period = per, group = g, outcome = v, exposure = ex, n = nrow(dd), events = sum(dd[[v]] == 1),
        within = res[term == "xw", or], within_lower = res[term == "xw", lower], within_upper = res[term == "xw", upper], p_within = res[term == "xw", p],
        between_unit = if (binary) "per 10 percentage points centre use" else "per unit of centre mean",
        between = res[term == "xb", or], between_lower = res[term == "xb", lower], between_upper = res[term == "xb", upper], p_between = res[term == "xb", p])
    }
  }
}
VA <- rbindlist(var_rows, fill = TRUE); OE <- rbindlist(oe_rows); B <- rbindlist(b_rows); C <- rbindlist(c_rows); DC <- rbindlist(d_rows)
if (nrow(B)) B[, p_bh := p.adjust(p, "BH"), by = .(period, group, adjustment)]
write_out(VA, SUB, "A_outcome_variation_between_centres")
write_out(OE[order(period, group, outcome, -vol_mean), .(period, group, outcome, centre_lab, vol_mean, n, observed, expected, crude_pct, oe, oe_lower, oe_upper, position)],
          SUB, "A2_observed_expected_per_centre")
write_out(B, SUB, "B_practice_outcome_patient_level")
write_out(C, SUB, "C_within_between_centre")
write_out(DC, SUB, "D_centre_level_correlation")

# ---- E. Data check ---------------------------------------------------------------------------
E <- co[!is.na(acute), .(operations = .N, cpb_recorded = sum(!is.na(ecc_min)), cpb_zero = sum(ecc_min %in% 0),
                         arrest_yes = sum(circ_arrest_b %in% 1), arrest_time_0 = sum(circ_arrest_b %in% 1 & ca_min %in% 0),
                         arrest_time_1_2 = sum(circ_arrest_b %in% 1 & ca_min > 0 & ca_min <= 2, na.rm = TRUE),
                         years_cpb_zero = if (any(ecc_min %in% 0)) paste(range(year[ecc_min %in% 0]), collapse = "-") else "-"),
        by = centre_lab][order(centre_lab)]
write_out(E, SUB, "E_data_check")

# ---- Figure: patient-level OR (procedure-adjusted), 2013-2024 -----------------------------------
fp <- B[period == "2013-2024" & adjustment == "centre" & group != "All" & outcome %in% c("dzh", "d30", "d1y", "stroke_def", "renal")]
if (nrow(fp)) {
  fp[, outcome := factor(outcome, levels = rev(names(OUTS)), labels = rev(OUTS))]
  fp[, contrast := factor(contrast, levels = unique(unlist(lapply(EXPO, `[[`, "terms"))))]
  p <- ggplot(fp, aes(or, outcome, colour = group)) + geom_vline(xintercept = 1, colour = "grey50") +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0, position = position_dodge(.6)) +
    geom_point(position = position_dodge(.6), size = 2) + scale_x_log10() +
    scale_colour_manual(values = setNames(c("#1B5E4B", "#5FAE88"), group_labels()), name = NULL) +
    facet_wrap(~ contrast, ncol = 4) + labs(x = "Odds ratio (95% CI, CR2 by centre), log scale", y = NULL,
      caption = "Within-centre comparison: adjusted for centre, case mix and procedure; 2013-2024. Observational association, not a causal effect.") +
    theme_pub() + theme(plot.background = element_rect(fill = "white", colour = NA))
  save_fig(p, SUB, "practice_outcome_forest", 14, 9)
}

# ---- Overview ------------------------------------------------------------------------------------
f3 <- function(x) { x <- copy(x); num <- names(x)[vapply(x, is.numeric, logical(1))]
  x[, (num) := lapply(.SD, function(z) ifelse(abs(z) >= 100, round(z, 1), signif(z, 3))), .SDcols = num][] }
ci <- function(o, l, u) sprintf("%.2f (%.2f-%.2f)", o, l, u)
KO <- c("dzh", "d30", "d1y", "comp_primary", "stroke_def", "renal")
star <- function(p) fifelse(is.na(p), "", fifelse(p < .05, "*", ""))
kern_b <- function(st) {
  x <- B[period == "2013-2024" & adjustment == st & outcome %in% KO]
  x[, cell := paste0(sprintf("%.2f (%.2f-%.2f)", or, lower, upper), star(p))]
  cc <- x[, .(centres_contributing = min(centres_contributing)), by = .(group, contrast)]
  x <- merge(dcast(x, group + contrast ~ outcome, value.var = "cell"), cc, by = c("group", "contrast"))
  setcolorder(x, c("group", "contrast", "centres_contributing", intersect(KO, names(x)))); x[]
}
kb <- kern_b("centre"); kb2 <- kern_b("procedure")
kc <- C[period == "2013-2024" & outcome %in% KO]
kc[, cell := paste0(sprintf("%.2f (%.2f-%.2f)", between, between_lower, between_upper), star(p_between))]
kc <- dcast(kc, group + exposure ~ outcome, value.var = "cell")
setcolorder(kc, c("group", "exposure", intersect(KO, names(kc))))
ka <- VA[period == "2013-2024" & outcome %in% KO, .(group, outcome, n, events, crude_pct = round(crude_pct, 1),
         mor = round(mor, 2), icc = round(icc, 3), p_centre_variance = signif(p_centre_variance, 3),
         practice_in_model, mor_after_practice = round(mor_after_practice, 2), variance_explained_pct = round(variance_explained_pct, 0))]
out <- c(sprintf("Perfusion and outcome - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), paste("Groups:", GROUP_DEFS[[group_def()]]),
  "PRIMAIRE UITKOMST artikel 3: eenjaarssterfte (d1y). Deze analyses zijn secundair/verkennend naast temperatuur_uitkomst.R en perfusie_alle_data.R.", "",
  "######## KERN (2013-2024) ########", "",
  "== K1. Verschil in uitkomst tussen centra: MOR (1 = geen verschil), en hoeveel daarvan door perfusiepraktijk ==",
  capture.output(print(ka, row.names = FALSE)), "",
  "== K2. HOOFDANALYSE: methode -> uitkomst BINNEN centra (gecorrigeerd voor centrum, case mix en procedure), OR (95%-BI); * P < .05 (ongecorrigeerd; zie p_bh in B) ==",
  "   centres_contributing = centra met >= 5 patienten met en >= 5 zonder de methode (alleen die centra dragen bij)",
  capture.output(print(kb, row.names = FALSE)), "",
  "== K2b. Zelfde, zonder correctie voor centrum (vergelijkt ook tussen centra) ==",
  capture.output(print(kb2, row.names = FALSE)), "",
  "== K3. Strategie van het centrum (tussen-centrum, Mundlak) -> uitkomst, OR per 10 procentpunt (temp_low2: per 2 C lager centrumgemiddelde; ca10: per 10 min); * P < .05 ==",
  capture.output(print(kc, row.names = FALSE)), "",
  "######## VOLLEDIGE TABELLEN ########", "",
  "==== A. Variatie in uitkomst tussen centra (gecorrigeerd voor case mix) ====",
  capture.output(print(f3(VA)[, !"var_centre"], nrows = 500, row.names = FALSE)), "")
for (per in names(PERIODS)) for (g in GROUPS) {
  w <- OE[period == per & group == g & outcome %in% c("dzh", "d30", "d1y", "comp_primary", "stroke_def", "renal")]
  if (!nrow(w)) next
  w[, cell := sprintf("%.2f (%.2f-%.2f)%s", oe, oe_lower, oe_upper, fifelse(grepl("99.8", position), " **", fifelse(grepl("95", position), " *", "")))]
  w <- dcast(w, centre_lab + vol_mean ~ outcome, value.var = "cell")[order(-vol_mean)]
  out <- c(out, sprintf("==== A2. O/E per centrum (95%%-BI): %s, %s; centra op volume; * buiten 95%%-, ** buiten 99.8%%-grens ====", g, per),
           capture.output(print(w, row.names = FALSE)), "")
}
for (st in c("centre", "procedure", "case")) {
  x <- B[adjustment == st]
  if (!nrow(x)) next
  out <- c(out, sprintf("==== B. Methode -> uitkomst, patientniveau, OR (CR2); correctie: %s ====",
                        c(centre = "centrum + case mix + procedure (hoofdanalyse)", procedure = "case mix + procedure", case = "alleen case mix")[[st]]),
           capture.output(print(x[, .(period, group, exposure, contrast, outcome, n, events, centres_contributing, OR = ci(or, lower, upper),
                                      p = signif(p, 3), p_bh = signif(p_bh, 3))], nrows = 2000, row.names = FALSE)), "")
}
out <- c(out, "==== C. Binnen- en tussen-centrum (Mundlak), correctie case mix + procedure ====",
         capture.output(print(C[, .(period, group, exposure, outcome, n, events, within = ci(within, within_lower, within_upper),
                                    p_within = signif(p_within, 3), between = ci(between, between_lower, between_upper),
                                    p_between = signif(p_between, 3), between_unit)], nrows = 2000, row.names = FALSE)), "",
         "==== D. Centrumniveau: Spearman O/E vs praktijk ====",
         capture.output(print(f3(DC), nrows = 2000, row.names = FALSE)), "",
         "==== E. Datacontrole per centrum (alleen geteld, niets aangepast) ====",
         capture.output(print(E, row.names = FALSE)))
f_out <- file.path(out_dir(SUB), "overzicht_perfusie_uitkomst.txt")
writeLines(out, f_out)
cat("\n\n============ KLAAR ============\nOverzicht:", normalizePath(f_out), "\n")
log_msg("Done. Overview in ", f_out)
