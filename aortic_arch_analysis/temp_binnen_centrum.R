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
