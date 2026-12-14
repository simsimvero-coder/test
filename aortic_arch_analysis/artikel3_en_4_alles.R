# =============================================================================
# artikel3_en_4_alles.R  (standalone; run after run_all.R)
# One file with all analyses for papers 3 and 4; run with source(file.choose()).
#   Part 1  paper 3: nadir temperature adjusted for circulatory arrest, arrest duration adjusted
#           for temperature, CR2 and naive, splines, standardised curves, re-intervention check
#           (output: results/complete_case/paper3_arrest_adjusted/)
#   Part 2  paper 4: counts of selective cerebral perfusion in acute type A dissection
#           (output: results/complete_case/paper4_scp_counts/)
#   Part 3  paper 4: research questions 1-3 (use of SCP, SCP and outcome, SCP and perfusion
#           strategy including mediation) (output: results/complete_case/paper4_scp_analysis/)
#   Part 4  paper 3: univariable and multivariable logistic regression (all variables; only
#           significant univariable variables; sensitivity with centre, with CR2 and with deep
#           hypothermia) (output: results/complete_case/paper3_uni_multi/)
# Each part runs in its own environment; if one part stops with an error, the next part still
# runs. All overviews are combined in
# results/complete_case/artikel3_en_4/overzicht_artikel3_en_4.txt (opened at the end).
# Generated from artikel3_correctie_stilstand.R, artikel4_scp_telling.R, artikel4_scp_analyse.R and artikel3_uni_multi.R.
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
.STATUS <- character()
.run_part <- function(label, code) {
  t0 <- Sys.time(); cat("\n==========", label, "==========\n")
  env <- new.env(parent = globalenv()); env$file.show <- function(...) invisible(NULL)
  r <- tryCatch({ eval(code, env); "ok" }, error = function(e) paste("FOUT:", conditionMessage(e)))
  .STATUS <<- c(.STATUS, sprintf("%-95s %s (%.1f min)", label, r, as.numeric(difftime(Sys.time(), t0, units = "mins")))) }

# #############################################################################
# DEEL 1. ARTIKEL 3: temperatuur gecorrigeerd voor stilstand, duur gecorrigeerd voor temperatuur
# (= artikel3_correctie_stilstand.R)
# #############################################################################
.run_part("DEEL 1. ARTIKEL 3: temperatuur gecorrigeerd voor stilstand, duur gecorrigeerd voor temperatuur", quote({
# =============================================================================
# artikel3_correctie_stilstand.R  (standalone; run after run_all.R)   Paper 3.
# Nadir temperature adjusted for the use of circulatory arrest, and arrest duration adjusted
# for nadir temperature. Isolated arch operations (without concomitant CABG or mitral,
# tricuspid or pulmonary valve surgery), groups D1 (acute / non-acute), within centre
# (centre as fixed effect), adjusted for age (spline), sex, logit EuroSCORE II and previous
# cardiac surgery. Main period 2013-2024; sensitivity 2018-2024.
#
# Temperature models (patients with a recorded nadir temperature):
#   T0  without arrest in the model (as in the earlier analysis; same patients as T1)
#   T1  MAIN: + circulatory arrest yes/no
#   T2  + circulatory arrest yes/no + arrest duration (0 without arrest)
#   T3  patients with circulatory arrest only
# Arrest-duration models (patients with circulatory arrest and a recorded duration):
#   D0  without temperature (same patients as D1)
#   D1  MAIN: + nadir temperature (linear)
# Per model: OR per 2 C colder / deep hypothermia (<=20 C) versus warmer / OR per 10 min,
# each with CR2 (Satterthwaite) and with model-based (naive) standard errors; restricted
# cubic spline (3 knots, 10th/50th/90th percentile) with tests of any association and of
# non-linearity (CR2 and naive); standardised risk at fixed values (main models; 95% interval
# by the delta method with the CR2 covariance, on the logit scale), within the 5th-95th
# percentile of the exposure.
# Outcomes: operative, in-hospital, 30-day and one-year mortality (one-year: operations to
# CONFIG$d1y_last_year), stroke with deficit, renal failure, gastrointestinal complication,
# ventilation >24 h; re-intervention for bleeding/tamponade (any approach, puncture included)
# if the registry variable is in the
# data (checked at the start). Models only with >= 20 events. Complete case.
# Output: results/complete_case/paper3_arrest_adjusted/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper3_arrest_adjusted"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel3_correctie_stilstand")
P1 <- max(CONFIG$study_years); PERIODS <- c(min(CONFIG$study_years), 2018L); MIN_EV <- 20
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])
need <- c("centrum", "year", "temp_min", "circ_arrest_b", "ca_min", "conc_cabg", "mklepchir", "tklepchir", "pklepchir",
          "dzh", "d30", "d1y", "stroke_def", "renal", "gi", COVARS_M1)
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel3_correctie_stilstand: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")

# ---- 0. Is a re-intervention / re-exploration variable present? ----------------------------
pat <- "reinterv|rethor|heroper|resternot|nieuwe_interv"
raw_names <- tryCatch(names(read_raw(CONFIG$raw_data_path)), error = function(e) character())
CHK <- data.table(Bron = c("Ruwe data (alle kolommen)", "Analysebestand"),
                  `Kolommen gevonden` = c(paste(grep(pat, raw_names, ignore.case = TRUE, value = TRUE), collapse = ", "),
                                          paste(grep(pat, names(d0), ignore.case = TRUE, value = TRUE), collapse = ", ")),
                  `Aantal kolommen in bron` = c(length(raw_names), ncol(d0)))
CHK[`Kolommen gevonden` == "", `Kolommen gevonden` := "geen"]
if (!length(raw_names)) CHK[1, `Kolommen gevonden` := "ruwe data niet gelezen (pad in CONFIG$raw_data_path?)"]
HAS_RE <- FALSE
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (!length(rc) && length(grep("^reinterv_30d$", raw_names, ignore.case = TRUE)) && "bronrij" %in% names(d0) && "bronrij" %in% raw_names) {
  rw <- read_raw(CONFIG$raw_data_path); keepc <- c("bronrij", grep("^reinterv_30d$|^reinterv_benadering$", names(rw), ignore.case = TRUE, value = TRUE))
  rw <- as.data.table(rw)[, ..keepc]; d0 <- merge(d0, rw, by = "bronrij", all.x = TRUE); rm(rw)
  rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
}
if (length(rc)) {
  v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA
  d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))]
  # all approaches count, percutaneous puncture included (bleeding is bleeding)
  HAS_RE <- TRUE
}

# ---- data -------------------------------------------------------------------------------------
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
d0 <- d0[!(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir))]
d0[, `:=`(grp = group_of(d0, "D1"), centrum = factor(as.character(centrum)), opmort = any1(dzh, d30), arrest = as.integer(circ_arrest_b))]
d0[, cadur := fifelse(arrest %in% 1 & ca_min > 0, as.numeric(ca_min), NA_real_)]
d0[, cadur0 := fifelse(arrest %in% 0, 0, cadur)]
d0[, `:=`(cold2 = -temp_min / 2, deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)), dur10 = cadur / 10)]
OUTS <- c(opmort = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte",
          stroke_def = "Beroerte met restverschijnselen", renal = "Nierfalen", gi = "Gastro-intestinale complicatie")
if ("vent24" %in% names(d0)) OUTS <- c(OUTS, vent24 = "Beademing >24 uur")
if (HAS_RE) OUTS <- c(OUTS, rethor = "Reinterventie voor bloeding/tamponade")
CURVE_OUTS <- intersect(c("d30", "d1y", "renal", "rethor"), names(OUTS))
end_of <- function(v) if (v == "d1y") min(CONFIG$d1y_last_year, P1) else P1
COV <- covar_terms(COVARS_M1, specs)

# ---- helpers ----------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
or_ci <- function(b, lo, hi) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(lo), exp(hi))
rcs_basis <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("sp", seq_len(ncol(m))); m }
fitm <- function(y, terms, x) { f <- as.formula(paste(y, "~", paste(c(terms, COV, "centrum"), collapse = " + ")))
  m <- suppressWarnings(glm(f, binomial, x)); m }
vcr2 <- function(m, x) as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2"))
one_term <- function(m, x, term) {
  r <- tryCatch({ r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r <- r[r$Coef == term, ]
    tq <- qt(.975, r$df_Satt); c(or_ci(r$beta, r$beta - tq * r$SE, r$beta + tq * r$SE), fp(r$p_Satt)) }, error = function(e) c("-", "-"))
  n <- tryCatch({ e <- summary(m)$coefficients[term, ]; c(or_ci(e[1], e[1] - 1.96 * e[2], e[1] + 1.96 * e[2]), fp(e[4])) }, error = function(e) c("-", "-"))
  c(r, n) }
wald <- function(m, x, idx) {
  b <- coef(m); ok <- !is.na(b); idx <- idx[idx %in% names(b)[ok]]
  pc <- tryCatch(clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(idx), vcov = "CR2", cluster = x$centrum, test = "HTZ")$p_val, error = function(e) NA_real_)
  pn <- tryCatch({ V <- vcov(m)[idx, idx, drop = FALSE]; s <- as.numeric(t(b[idx]) %*% solve(V) %*% b[idx]); pchisq(s, length(idx), lower.tail = FALSE) }, error = function(e) NA_real_)
  c(pc, pn) }
std_curve <- function(m, x, var, grid, make) {
  b <- coef(m); ok <- !is.na(b); b <- b[ok]
  V <- tryCatch(vcr2(m, x), error = function(e) NULL); if (is.null(V)) return(NULL); V <- V[names(b), names(b)]
  rbindlist(lapply(grid, function(g) { xx <- make(copy(x), g)
    X <- model.matrix(delete.response(terms(m)), model.frame(delete.response(terms(m)), xx, xlev = m$xlevels))[, names(b), drop = FALSE]
    pr <- as.numeric(plogis(X %*% b)); est <- mean(pr); gr <- colMeans(pr * (1 - pr) * X)
    se <- sqrt(max(as.numeric(t(gr) %*% V %*% gr), 0)) / (est * (1 - est)); lo <- plogis(qlogis(est) - 1.96 * se); hi <- plogis(qlogis(est) + 1.96 * se)
    data.table(waarde = g, risico = sprintf("%.1f (%.1f-%.1f)", 100 * est, 100 * lo, 100 * hi)) })) }

# ---- analyses ---------------------------------------------------------------------------------
RT <- list(); RD <- list(); RS <- list(); CU <- list(); NN <- list()
TMOD <- c(T0 = "T0 zonder stilstand in het model", T1 = "T1 HOOFDMODEL: + stilstand ja/nee", T2 = "T2 + stilstand ja/nee + duur stilstand", T3 = "T3 alleen patienten met stilstand")
DMOD <- c(D0 = "D0 zonder temperatuur", D1 = "D1 HOOFDMODEL: + nadirtemperatuur")
for (P0 in PERIODS) for (g in group_labels("D1")) {
  per <- sprintf("%d-%d", P0, P1); log_msg(per, " ", g)
  base <- d0[grp == g & year >= P0 & year <= P1]
  for (v in names(OUTS)) {
    x0 <- base[year <= end_of(v) & !is.na(get(v))]; x0 <- x0[complete.cases(x0[, c(COVARS_M1, "centrum"), with = FALSE])]
    # temperature
    xt <- x0[!is.na(temp_min) & !is.na(arrest)]
    for (mk in names(TMOD)) {
      x <- switch(mk, T0 = xt, T1 = xt, T2 = xt[!is.na(cadur0)], T3 = xt[arrest == 1])
      if (sum(x[[v]] == 1) < MIN_EV) next
      adj <- switch(mk, T0 = NULL, T1 = "arrest", T2 = c("arrest", "cadur0"), T3 = NULL)
      kn <- quantile(x$temp_min, c(.1, .5, .9)); S <- rcs_basis(x$temp_min, kn); x <- cbind(x, S)
      lin <- one_term(fitm(v, c("cold2", adj), x), x, "cold2"); dp <- one_term(fitm(v, c("deep", adj), x), x, "deep")
      ms <- fitm(v, c("sp1", "sp2", adj), x); wa <- wald(ms, x, c("sp1", "sp2")); wn <- wald(ms, x, "sp2")
      RT[[length(RT) + 1]] <- data.table(Periode = per, Groep = g, Uitkomst = OUTS[[v]], Model = TMOD[[mk]], n = nrow(x), Events = sum(x[[v]] == 1),
        `Per 2 C kouder, CR2` = lin[1], `p CR2` = lin[2], `Per 2 C kouder, naief` = lin[3], `p naief` = lin[4],
        `Diep <=20 C, CR2` = dp[1], `p CR2 (diep)` = dp[2], `Diep <=20 C, naief` = dp[3], `p naief (diep)` = dp[4])
      RS[[length(RS) + 1]] <- data.table(Periode = per, Groep = g, Blootstelling = "Nadirtemperatuur", Uitkomst = OUTS[[v]], Model = TMOD[[mk]],
        `p verband, CR2` = fp(wa[1]), `p niet-lineair, CR2` = fp(wn[1]), `p verband, naief` = fp(wa[2]), `p niet-lineair, naief` = fp(wn[2]))
      if (mk == "T1" && P0 == PERIODS[1] && v %in% CURVE_OUTS) {
        q <- quantile(x$temp_min, c(.05, .95)); grid <- seq(16, 34, 2); grid <- grid[grid >= q[1] & grid <= q[2]]
        cu <- std_curve(ms, x, "temp_min", grid, function(xx, t) { S2 <- rcs_basis(rep(t, nrow(xx)), kn); xx[, `:=`(sp1 = S2[, 1], sp2 = S2[, 2])]; xx })
        if (!is.null(cu)) CU[[length(CU) + 1]] <- cbind(Groep = g, Blootstelling = "Nadirtemperatuur (C)", Uitkomst = OUTS[[v]], Model = TMOD[[mk]], cu) }
    }
    # arrest duration
    xd <- x0[arrest %in% 1 & !is.na(cadur)]
    for (mk in names(DMOD)) {
      x <- xd[!is.na(temp_min)]   # same patients in D0 and D1
      if (sum(x[[v]] == 1) < MIN_EV) next
      adj <- if (mk == "D1") "cold2" else NULL
      kn <- quantile(x$cadur, c(.1, .5, .9)); S <- rcs_basis(x$cadur, kn); x <- cbind(x, S)
      lin <- one_term(fitm(v, c("dur10", adj), x), x, "dur10")
      ms <- fitm(v, c("sp1", "sp2", adj), x); wa <- wald(ms, x, c("sp1", "sp2")); wn <- wald(ms, x, "sp2")
      RD[[length(RD) + 1]] <- data.table(Periode = per, Groep = g, Uitkomst = OUTS[[v]], Model = DMOD[[mk]], n = nrow(x), Events = sum(x[[v]] == 1),
        `Per 10 min, CR2` = lin[1], `p CR2` = lin[2], `Per 10 min, naief` = lin[3], `p naief` = lin[4])
      RS[[length(RS) + 1]] <- data.table(Periode = per, Groep = g, Blootstelling = "Duur stilstand", Uitkomst = OUTS[[v]], Model = DMOD[[mk]],
        `p verband, CR2` = fp(wa[1]), `p niet-lineair, CR2` = fp(wn[1]), `p verband, naief` = fp(wa[2]), `p niet-lineair, naief` = fp(wn[2]))
      if (mk == "D1" && P0 == PERIODS[1] && v %in% CURVE_OUTS) {
        q <- quantile(x$cadur, c(.05, .95)); grid <- seq(10, 120, 10); grid <- grid[grid >= q[1] & grid <= q[2]]
        cu <- std_curve(ms, x, "cadur", grid, function(xx, t) { S2 <- rcs_basis(rep(t, nrow(xx)), kn); xx[, `:=`(sp1 = S2[, 1], sp2 = S2[, 2])]; xx })
        if (!is.null(cu)) CU[[length(CU) + 1]] <- cbind(Groep = g, Blootstelling = "Duur stilstand (min)", Uitkomst = OUTS[[v]], Model = DMOD[[mk]], cu) }
    }
  }
  if (HAS_RE) { y <- base[!is.na(rethor)]
    NN[[length(NN) + 1]] <- data.table(Periode = per, Groep = g, `Reinterventie voor bloeding/tamponade` = sprintf("%d/%d (%.1f)", sum(y$rethor == 1), nrow(y), 100 * mean(y$rethor == 1)),
      `Bij <=20 C` = y[deep == 1, sprintf("%d/%d (%.1f)", sum(rethor == 1), .N, 100 * mean(rethor == 1))],
      `Bij >20 C` = y[deep == 0, sprintf("%d/%d (%.1f)", sum(rethor == 1), .N, 100 * mean(rethor == 1))]) }
}
RT <- rbindlist(RT); RD <- rbindlist(RD); RS <- rbindlist(RS); CU <- rbindlist(CU, fill = TRUE); NN <- rbindlist(NN)
write_out(CHK, SUB, "0_reinterventie_kolommen"); write_out(RT, SUB, "1_temperatuur"); write_out(RD, SUB, "2_duur_stilstand")
write_out(RS, SUB, "3_splines"); if (nrow(CU)) write_out(CU, SUB, "4_curven"); if (nrow(NN)) write_out(NN, SUB, "5_rethoracotomie_ruw")
pr <- function(x) capture.output(print(x, nrows = 1000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 3: TEMPERATUUR GECORRIGEERD VOOR STILSTAND, EN DUUR GECORRIGEERD VOOR TEMPERATUUR (D1, geisoleerde boogoperaties) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "0. REINTERVENTIE-/RETHORACOTOMIEKOLOMMEN IN DE DATA", pr(CHK), "")
if (nrow(NN)) out <- c(out, "0b. REINTERVENTIE VOOR BLOEDING/TAMPONADE (reinterv_30d = 10, elke benadering, ook punctie), RUW", pr(NN), "")
for (P0 in PERIODS) { per <- sprintf("%d-%d", P0, P1); lab <- if (P0 == PERIODS[1]) "HOOFDANALYSE" else "SENSITIVITEITSANALYSE"
  out <- c(out, sprintf("######## %s %s ########", lab, per), "",
    "1. NADIRTEMPERATUUR, OR (95% BI), BINNEN CENTRUM", pr(RT[Periode == per, !"Periode"]), "",
    "2. DUUR CIRCULATIESTILSTAND, OR PER 10 MIN (95% BI), BINNEN CENTRUM, PATIENTEN MET STILSTAND", pr(RD[Periode == per, !"Periode"]), "",
    "3. SPLINES (3 KNOPEN): P VOOR ENIG VERBAND EN VOOR NIET-LINEARITEIT", pr(RS[Periode == per, !"Periode"]), "") }
if (nrow(CU)) out <- c(out, sprintf("4. GESTANDAARDISEERD RISICO %% (95%% INTERVAL), HOOFDMODELLEN, %d-%d", PERIODS[1], P1), pr(CU), "")
f_out <- file.path(out_dir(SUB), "overzicht_artikel3_correctie_stilstand.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)

}))

# #############################################################################
# DEEL 2. ARTIKEL 4: tellingen selectieve cerebrale perfusie
# (= artikel4_scp_telling.R)
# #############################################################################
.run_part("DEEL 2. ARTIKEL 4: tellingen selectieve cerebrale perfusie", quote({
# =============================================================================
# artikel4_scp_telling.R  (standalone; run after run_all.R)   Paper 4 (feasibility).
# Selective cerebral perfusion (SCP) in acute type A aortic dissection: counts only.
# Population: arch operations in the acute group (D1) with an acute dissection code in a
# segment (seg_ad), all study years, so that it is visible in which years SCP was recorded.
# SCP recorded = cerebrale_perfusie_aanv known (0, 10-13, 20 or 90; -1/empty = not recorded).
# Shown separately for all arch operations and for arch operations without concomitant
# CABG or mitral, tricuspid or pulmonary valve surgery.
# No models: numbers, percentages and medians only, so that the feasibility of a separate
# paper (number of strokes per SCP group) can be judged.
# Output: results/complete_case/paper4_scp_counts/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper4_scp_counts"; options(width = 230)
log_msg("Start artikel4_scp_telling")
d0 <- copy(analysis_datasets()[[1]])
need <- c("seg_ad", "sacp_cat", "sacp_group", "sacp_min", "year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir",
          "stroke_def", "stroke_nodef", "dzh", "d30", "d1y", "renal", "temp_min", "circ_arrest_b", "ca_min", "ecc_min")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel4_scp_telling: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(grp = group_of(d0, "D1"), centrum = as.character(centrum))]
d0[, iso := !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir))]
ta <- d0[grp == "Acute" & seg_ad %in% TRUE]
if (!nrow(ta)) stop("artikel4_scp_telling: no acute dissection operations found. Nothing was written.")
ta[, `:=`(scp_rec = !is.na(sacp_cat),
          scp_any = fcase(sacp_group == "None", "No SCP", sacp_group == "Antegrade", "Antegrade SCP", sacp_group == "Retrograde/other", "Retrograde/other"),
          temp4 = cut(temp_min, c(-Inf, 20, 24, 28, Inf), c("<=20", "20.1-24", "24.1-28", ">28")),
          ca_dur = fifelse(circ_arrest_b %in% 1 & ca_min > 0, as.numeric(ca_min), NA_real_),
          cpb = fifelse(ecc_min > 0, as.numeric(ecc_min), NA_real_),
          scp_dur = fifelse(sacp_min > 0, as.numeric(sacp_min), NA_real_))]
D1Y_LAST <- CONFIG$d1y_last_year
pct <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%d/%d (%.1f)", sum(z == 1), length(z), 100 * mean(z == 1)) }
med <- function(z, k = 0) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf(paste0("%.", k, "f [%.", k, "f-%.", k, "f] (n=%d)"), median(z), quantile(z, .25), quantile(z, .75), length(z)) }
pr <- function(x) capture.output(print(x, nrows = 400, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 4: SELECTIEVE CEREBRALE PERFUSIE BIJ ACUTE TYPE A-DISSECTIE, TELLINGEN - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "")
for (pop in c("Alle boogoperaties", "Zonder gelijktijdige CABG/mitralis/tricuspidalis/pulmonalis")) {
  x <- if (pop == "Alle boogoperaties") ta else ta[iso == TRUE]
  tag <- if (pop == "Alle boogoperaties") "alle" else "zonder_gelijktijdig"
  r <- x[scp_rec == TRUE]
  # 1. registration per year
  A <- x[, .(`Acute type A, n` = .N, `SCP geregistreerd, n (%)` = sprintf("%d (%.1f)", sum(scp_rec), 100 * mean(scp_rec)),
             `Centra met registratie` = uniqueN(centrum[scp_rec])), by = .(Jaar = year)][order(Jaar)]
  # 2. type of cerebral perfusion per year (recorded only)
  B <- if (nrow(r)) dcast(r[, .N, by = .(Jaar = year, sacp_cat)], Jaar ~ sacp_cat, value.var = "N", fill = 0) else data.table()
  # 3. per centre (recorded only): n and % per SCP group; codes as in the data, not ranked
  C <- if (nrow(r)) r[, .(n = .N, `Antegraad, %` = round(100 * mean(scp_any == "Antegrade SCP"), 1), `Geen SCP, %` = round(100 * mean(scp_any == "No SCP"), 1),
                         `Retrograad/overig, %` = round(100 * mean(scp_any == "Retrograde/other"), 1), `SCP-duur, mediaan` = if (any(!is.na(scp_dur))) median(scp_dur, na.rm = TRUE) else NA_real_),
                      by = .(Centrum = centrum)][order(Centrum)] else data.table()
  # 4. outcomes by SCP type (recorded only)
  O <- function(by) r[, .(n = .N, `CVA met restletsel` = pct(stroke_def), `CVA zonder restletsel` = pct(stroke_nodef),
                         `Ziekenhuissterfte` = pct(dzh), `30-dagensterfte` = pct(d30),
                         `Eenjaarssterfte (t/m jaar)` = pct(d1y[year <= D1Y_LAST]), Nierfalen = pct(renal)), by = by][order(get(by))]
  D1 <- if (nrow(r)) O("scp_any") else data.table(); D2 <- if (nrow(r)) O("sacp_cat") else data.table()
  if (nrow(D1)) setnames(D1, "scp_any", "SCP"); if (nrow(D2)) setnames(D2, "sacp_cat", "Type cerebrale perfusie")
  # 5. perfusion characteristics by SCP group (recorded only)
  E <- if (nrow(r)) r[, .(n = .N, `Nadir (C), mediaan [IQR]` = med(temp_min, 1), `Circulatoir arrest` = pct(circ_arrest_b),
                         `Duur arrest (min)` = med(ca_dur), `SCP-duur (min)` = med(scp_dur), `CPB-duur (min)` = med(cpb)), by = .(SCP = scp_any)][order(SCP)] else data.table()
  Ft <- if (nrow(r)) dcast(r[!is.na(temp4), .N, by = .(SCP = scp_any, Nadir = temp4)], SCP ~ Nadir, value.var = "N", fill = 0) else data.table()
  # 6. plausibility: SCP duration recorded while no SCP, and SCP without duration
  G <- if (nrow(r)) data.table(Controle = c("Geen SCP maar SCP-duur > 0", "Antegraad/retrograad zonder duur (of 0)", "SCP-duur > 150 min"),
                               n = c(r[scp_any == "No SCP" & scp_dur > 0, .N], r[scp_any != "No SCP" & is.na(scp_dur), .N], r[scp_dur > 150, .N])) else data.table()
  # 7. events per SCP group for the feasibility of models (complete covariates)
  cv <- intersect(c(COVARS_M1, "temp_min", "circ_arrest_b"), names(r))
  H <- if (nrow(r)) r[, .(n = .N, `CVA met restletsel, events` = sum(stroke_def %in% 1), `30-dagensterfte, events` = sum(d30 %in% 1),
                         `n met volledige covariaten (leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie, nadir, arrest)` = sum(complete.cases(.SD)),
                         `CVA met restletsel bij volledige covariaten` = sum(stroke_def[complete.cases(.SD)] %in% 1)), by = .(SCP = scp_any), .SDcols = cv][order(SCP)] else data.table()
  for (nm in c("A", "B", "C", "D1", "D2", "E", "Ft", "G", "H")) if (nrow(get(nm))) write_out(get(nm), SUB, paste0(nm, "_", tag))
  out <- c(out, paste0("######## ", toupper(pop), " ########"), "",
    "1. ACUTE TYPE A-DISSECTIES EN SCP-REGISTRATIE PER JAAR", pr(A), "",
    if (!nrow(r)) "Geen SCP-gegevens gevonden in deze populatie." else c(
    sprintf("Met SCP-gegevens: %d patienten, %d centra, jaren %s.", nrow(r), uniqueN(r$centrum), paste(range(r$year), collapse = "-")), "",
    "2. TYPE CEREBRALE PERFUSIE PER JAAR (alleen geregistreerd)", pr(B), "",
    "3. PER CENTRUM (alleen geregistreerd; codes zoals in de data)", pr(C), "",
    "4a. UITKOMSTEN NAAR SCP-GROEP, n/N (%)", pr(D1), "",
    "4b. UITKOMSTEN NAAR TYPE CEREBRALE PERFUSIE, n/N (%)", pr(D2), "",
    "5a. PERFUSIEKENMERKEN NAAR SCP-GROEP", pr(E), "",
    "5b. NADIRTEMPERATUUR (C) NAAR SCP-GROEP, n", pr(Ft), "",
    "6. CONTROLES", pr(G), "",
    "7. EVENTS VOOR MODELLEN", pr(H)), "")
}
out <- c(out, "Toelichting: SCP-duur 0 telt als ontbrekend. Duur arrest alleen bij patienten met arrest. Eenjaarssterfte t/m operatiejaar ", D1Y_LAST, ".")
f_out <- file.path(out_dir(SUB), "overzicht_artikel4_scp.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)

}))

# #############################################################################
# DEEL 3. ARTIKEL 4: onderzoeksvragen 1-3
# (= artikel4_scp_analyse.R)
# #############################################################################
.run_part("DEEL 3. ARTIKEL 4: onderzoeksvragen 1-3", quote({
# =============================================================================
# artikel4_scp_analyse.R  (standalone; run after run_all.R)   Paper 4.
# Selective cerebral perfusion (SCP) in acute type A aortic dissection.
# Population: arch operations in the acute group (D1) with an acute dissection code (seg_ad)
# and SCP recorded (cerebrale_perfusie_aanv known). MAIN: without concomitant CABG or mitral,
# tricuspid or pulmonary valve surgery (as paper 3); SENSITIVITY: all arch operations.
# SCP groups: antegrade (unilateral, bilateral, side not specified), none, retrograde/other.
# Adjustment: age (spline), sex, logit EuroSCORE II, previous cardiac surgery.
# Inference: CR2 by centre (Satterthwaite) and model-based (naive), side by side.
#
# Q1 Use of SCP: per year (trend, OR per year, CR2), per centre (test of difference between
#    centres), and by procedure (root, descending aorta, FET/hybrid, circulatory arrest).
# Q2 SCP and outcome: antegrade SCP versus no SCP (and unilateral versus bilateral) for stroke
#    with deficit (primary), any stroke, in-hospital, 30-day and one-year mortality and renal
#    failure: crude, adjusted (patients), adjusted within centre (centre fixed effect).
#    Duration of SCP (antegrade patients, minutes > 0): OR per 10 min, without and with
#    adjustment for arrest duration; restricted cubic spline (3 knots) with tests of any
#    association and of non-linearity.
# Q3 SCP and perfusion strategy: nadir temperature (per 2 C colder; deep <=20 C) and arrest
#    duration (per 10 min; with temperature in the model) for stroke with deficit and 30-day mortality, with arrest yes/no in
#    the model, without and with SCP group in the model (change in OR). Mediation of deep
#    hypothermia -> antegrade SCP -> outcome by g-computation (natural direct and indirect
#    effect, risk difference; exposure-mediator interaction allowed), 95% interval from 500
#    bootstrap samples of centres.
# Models only with >= 10 events (small subgroup; reported as exploratory). Complete case.
# Output: results/complete_case/paper4_scp_analysis/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper4_scp_analysis"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel4_scp_analyse")
MIN_EV <- 10; NBOOT <- 500
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])
need <- c("seg_ad", "sacp_cat", "sacp_group", "sacp_min", "year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir",
          "stroke_def", "stroke_nodef", "dzh", "d30", "d1y", "renal", "temp_min", "circ_arrest_b", "ca_min", COVARS_M1)
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel4_scp_analyse: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
d0[, `:=`(grp = group_of(d0, "D1"), iso = !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
ta <- d0[grp == "Acute" & seg_ad %in% TRUE & !is.na(sacp_cat)]
if (nrow(ta) < 50) stop("artikel4_scp_analyse: fewer than 50 acute dissection operations with SCP recorded (", nrow(ta), "). Nothing was written.")
ta[, `:=`(centrum = factor(as.character(centrum)), arrest = as.integer(circ_arrest_b),
          scp = fcase(sacp_group == "Antegrade", "Antegrade", sacp_group == "None", "None", sacp_group == "Retrograde/other", "Retrograde/other"),
          side = fcase(sacp_cat == "Antegrade unilateral", "Unilateral", sacp_cat == "Antegrade bilateral", "Bilateral"),
          stroke_any = any1(stroke_def, stroke_nodef),
          cold2 = -temp_min / 2, deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)),
          dur10 = fifelse(circ_arrest_b %in% 1 & ca_min > 0, ca_min / 10, NA_real_),
          scp10 = fifelse(sacp_group == "Antegrade" & sacp_min > 0, sacp_min / 10, NA_real_))]
ta[, `:=`(ante = fifelse(scp == "Antegrade", 1L, fifelse(scp == "None", 0L, NA_integer_)),
          bilat = fifelse(side == "Bilateral", 1L, fifelse(side == "Unilateral", 0L, NA_integer_)))]
for (q in c("root_inv", "desc_inv", "hybrid_fet")) if (!q %in% names(ta)) ta[, (q) := NA_integer_]
D1Y_LAST <- CONFIG$d1y_last_year
OUTS <- c(stroke_def = "Beroerte met restverschijnselen (primair)", stroke_any = "Beroerte, alle", dzh = "Ziekenhuissterfte",
          d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen")
COV <- covar_terms(COVARS_M1, specs)

# ---- helpers ----------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
pct <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%d/%d (%.1f)", sum(z == 1), length(z), 100 * mean(z == 1)) }
pr <- function(x) capture.output(print(x, nrows = 1000, row.names = FALSE, justify = "left"))
odat <- function(x, v) { x <- x[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]; x }
fitm <- function(y, terms, x, fe = TRUE, adj = TRUE) {
  rhs <- c(terms, if (adj) COV, if (fe) "centrum"); suppressWarnings(glm(as.formula(paste(y, "~", paste(rhs, collapse = " + "))), binomial, x)) }
cc <- function(x, vars) x[complete.cases(x[, unique(c(vars, "centrum")), with = FALSE])]
est <- function(m, x, term) {
  r <- tryCatch({ r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r <- r[r$Coef == term, ]
    tq <- qt(.975, r$df_Satt); c(sprintf("%.2f (%.2f-%.2f)", exp(r$beta), exp(r$beta - tq * r$SE), exp(r$beta + tq * r$SE)), fp(r$p_Satt)) }, error = function(e) c("-", "-"))
  n <- tryCatch({ e <- summary(m)$coefficients[term, ]; c(sprintf("%.2f (%.2f-%.2f)", exp(e[1]), exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2])), fp(e[4])) }, error = function(e) c("-", "-"))
  c(r, n) }
rcs_basis <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("sp", seq_len(ncol(m))); m }
wald <- function(m, x, idx) { b <- coef(m); idx <- idx[idx %in% names(b)[!is.na(b)]]
  pc <- tryCatch(clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(idx), vcov = "CR2", cluster = x$centrum, test = "HTZ")$p_val, error = function(e) NA_real_)
  pn <- tryCatch({ V <- vcov(m)[idx, idx, drop = FALSE]; pchisq(as.numeric(t(b[idx]) %*% solve(V) %*% b[idx]), length(idx), lower.tail = FALSE) }, error = function(e) NA_real_)
  c(pc, pn) }
row_of <- function(lab, e, x, v) data.table(Analyse = lab, n = nrow(x), Events = sum(x[[v]] == 1), `OR (95% BI), CR2` = e[1], `p CR2` = e[2], `OR (95% BI), naief` = e[3], `p naief` = e[4])

run_pop <- function(x0, label, full = TRUE) {
  out <- c(sprintf("######## %s: %d patienten, %d centra, %s ########", label, nrow(x0), uniqueN(x0$centrum), paste(range(x0$year), collapse = "-")), "")
  # ---- Q1 ----
  if (full) {
    A <- x0[, .(n = .N, `Antegraad, n (%)` = sprintf("%d (%.1f)", sum(scp == "Antegrade"), 100 * mean(scp == "Antegrade")),
                `Geen, n (%)` = sprintf("%d (%.1f)", sum(scp == "None"), 100 * mean(scp == "None")),
                `Retrograad/overig, n (%)` = sprintf("%d (%.1f)", sum(scp == "Retrograde/other"), 100 * mean(scp == "Retrograde/other")),
                `Bilateraal bij antegraad, n (%)` = sprintf("%d/%d", sum(side == "Bilateral", na.rm = TRUE), sum(!is.na(side)))), by = .(Jaar = year)][order(Jaar)]
    xt <- x0[!is.na(ante)]; tr <- if (uniqueN(xt$year) > 1 && uniqueN(xt$ante) == 2) est(suppressWarnings(glm(ante ~ year, binomial, xt)), xt, "year") else rep("-", 4)
    ct <- tryCatch(suppressWarnings(chisq.test(table(x0$centrum, x0$scp))), error = function(e) NULL)
    C <- x0[, .(n = .N, `Antegraad, %` = round(100 * mean(scp == "Antegrade"), 1), `Geen, %` = round(100 * mean(scp == "None"), 1),
                `Retrograad/overig, %` = round(100 * mean(scp == "Retrograde/other"), 1)), by = .(Centrum = centrum)][order(Centrum)]
    PRC <- rbindlist(lapply(names(c(root_inv = 1, desc_inv = 1, hybrid_fet = 1, arrest = 1, deep = 1)), function(z) {
      y <- x0[!is.na(get(z))]; if (!nrow(y) || all(is.na(y[[z]]))) return(NULL)
      p <- tryCatch(suppressWarnings(chisq.test(table(y$scp, y[[z]])))$p.value, error = function(e) NA_real_)
      data.table(Kenmerk = c(root_inv = "Wortel", desc_inv = "Descendens", hybrid_fet = "FET/hybride", arrest = "Circulatiestilstand", deep = "Diepe hypothermie (<=20 C)")[[z]],
                 Antegraad = pct(y[scp == "Antegrade"][[z]]), Geen = pct(y[scp == "None"][[z]]), `Retrograad/overig` = pct(y[scp == "Retrograde/other"][[z]]), `p (chi2)` = fp(p)) }))
    out <- c(out, "VRAAG 1. GEBRUIK VAN SCP", "", "1a. Per jaar", pr(A),
      sprintf("Trend antegraad versus geen, OR per jaar: CR2 %s, p=%s; naief %s, p=%s", tr[1], tr[2], tr[3], tr[4]), "",
      "1b. Per centrum (codes zoals in de data, niet gerangschikt)", pr(C),
      sprintf("Verschil tussen centra (chi2): p=%s", if (is.null(ct)) "-" else fp(ct$p.value)), "",
      "1c. Naar ingreep en perfusie", pr(PRC), "")
  }
  # ---- Q2 ----
  Q2 <- list()
  for (v in names(OUTS)) {
    x <- cc(odat(x0[!is.na(ante)], v), COVARS_M1)
    if (sum(x[[v]] == 1) < MIN_EV || uniqueN(x$ante) < 2) next
    raw <- data.table(Uitkomst = OUTS[[v]], `Antegraad` = pct(x[ante == 1][[v]]), `Geen` = pct(x[ante == 0][[v]]))
    Q2[[length(Q2) + 1]] <- cbind(raw, rbind(
      row_of("Ruw", est(fitm(v, "ante", x, fe = FALSE, adj = FALSE), x, "ante"), x, v),
      row_of("Gecorrigeerd, patienten", est(fitm(v, "ante", x, fe = FALSE), x, "ante"), x, v),
      row_of("Gecorrigeerd, binnen centrum", est(fitm(v, "ante", x), x, "ante"), x, v)))
  }
  Q2b <- list()
  for (v in names(OUTS)) {
    x <- cc(odat(x0[!is.na(bilat)], v), COVARS_M1)
    if (sum(x[[v]] == 1) < MIN_EV || uniqueN(x$bilat) < 2) next
    Q2b[[length(Q2b) + 1]] <- cbind(data.table(Uitkomst = OUTS[[v]], Bilateraal = pct(x[bilat == 1][[v]]), Unilateraal = pct(x[bilat == 0][[v]])),
      row_of("Gecorrigeerd, binnen centrum", est(fitm(v, "bilat", x), x, "bilat"), x, v))
  }
  Q2c <- list(); Q2s <- list()
  for (v in names(OUTS)) {
    x <- cc(odat(x0[!is.na(scp10)], v), COVARS_M1)
    if (sum(x[[v]] == 1) < MIN_EV) next
    xa <- cc(x, "dur10")
    Q2c[[length(Q2c) + 1]] <- cbind(data.table(Uitkomst = OUTS[[v]]), rbind(
      row_of("SCP-duur per 10 min, binnen centrum", est(fitm(v, "scp10", x), x, "scp10"), x, v),
      if (sum(xa[[v]] == 1) >= MIN_EV) row_of("Idem, + duur stilstand", est(fitm(v, c("scp10", "dur10"), xa), xa, "scp10"), xa, v)))
    kn <- quantile(x$scp10, c(.1, .5, .9)); if (uniqueN(kn) == 3) { x <- cbind(x, rcs_basis(x$scp10, kn)); ms <- fitm(v, c("sp1", "sp2"), x)
      w1 <- wald(ms, x, c("sp1", "sp2")); w2 <- wald(ms, x, "sp2")
      Q2s[[length(Q2s) + 1]] <- data.table(Uitkomst = OUTS[[v]], `p verband, CR2` = fp(w1[1]), `p niet-lineair, CR2` = fp(w2[1]), `p verband, naief` = fp(w1[2]), `p niet-lineair, naief` = fp(w2[2])) }
  }
  out <- c(out, "VRAAG 2. SCP EN UITKOMST", "", "2a. Antegrade SCP versus geen SCP", pr(rbindlist(Q2)), "",
           "2b. Bilateraal versus unilateraal (antegraad)", pr(rbindlist(Q2b)), "",
           "2c. Duur van SCP (antegraad, duur > 0)", pr(rbindlist(Q2c)), "", "2d. Duur van SCP, spline (3 knopen)", pr(rbindlist(Q2s)), "")
  # ---- Q3 ----
  if (full) {
    Q3 <- list(); MED <- list()
    for (v in c("stroke_def", "d30")) {
      for (ex in list(c("cold2", "Nadir per 2 C kouder"), c("deep", "Diepe hypothermie (<=20 C)"), c("dur10", "Duur stilstand per 10 min"))) {
        x <- cc(odat(x0[!is.na(scp) & !is.na(arrest)], v), c(COVARS_M1, ex[1], "arrest"))
        if (ex[1] == "dur10") x <- x[arrest == 1]
        if (sum(x[[v]] == 1) < MIN_EV) next
        adj <- if (ex[1] == "dur10") "cold2" else "arrest"; if (ex[1] == "dur10") x <- cc(x, "cold2")
        Q3[[length(Q3) + 1]] <- cbind(data.table(Uitkomst = OUTS[[v]], Blootstelling = ex[2]), rbind(
          row_of("Zonder SCP in model", est(fitm(v, c(ex[1], adj), x), x, ex[1]), x, v),
          row_of("Met SCP-groep in model", est(fitm(v, c(ex[1], adj, "factor(scp)"), x), x, ex[1]), x, v)))
      }
      # mediation: deep -> antegrade SCP -> outcome (g-computation, centre bootstrap)
      x <- cc(odat(x0[!is.na(ante) & !is.na(deep)], v), COVARS_M1)
      if (sum(x[[v]] == 1) >= MIN_EV && uniqueN(x$deep) == 2 && uniqueN(x$ante) == 2) {
        med <- function(y) { tryCatch({
          mm <- suppressWarnings(glm(as.formula(paste("ante ~ deep +", paste(COV, collapse = " + "))), binomial, y))
          my <- suppressWarnings(glm(as.formula(paste(v, "~ deep * ante +", paste(COV, collapse = " + "))), binomial, y))
          pm <- function(a) { z <- copy(y); z[, deep := a]; predict(mm, z, type = "response") }
          py <- function(a, m) { z <- copy(y); z[, `:=`(deep = a, ante = m)]; predict(my, z, type = "response") }
          Q <- function(a, astar) { p1 <- pm(astar); mean(py(a, 1L) * p1 + py(a, 0L) * (1 - p1)) }
          y11 <- Q(1L, 1L); y10 <- Q(1L, 0L); y00 <- Q(0L, 0L)
          c(total = y11 - y00, nde = y10 - y00, nie = y11 - y10) }, error = function(e) rep(NA_real_, 3)) }
        e0 <- med(x); cl <- unique(as.character(x$centrum))
        B <- t(replicate(NBOOT, { s <- sample(cl, length(cl), TRUE); y <- rbindlist(lapply(seq_along(s), function(i) x[centrum == s[i]])); med(y) }))
        ci <- function(k) sprintf("%+.1f (%+.1f tot %+.1f)", 100 * e0[k], 100 * quantile(B[, k], .025, na.rm = TRUE), 100 * quantile(B[, k], .975, na.rm = TRUE))
        MED[[length(MED) + 1]] <- data.table(Uitkomst = OUTS[[v]], n = nrow(x), Events = sum(x[[v]] == 1),
          `Totaal effect diep, %-punt (95% BI)` = ci("total"), `Direct effect` = ci("nde"), `Indirect effect via antegrade SCP` = ci("nie"),
          `Aandeel gemedieerd, %` = if (!is.na(e0["total"]) && abs(e0["total"]) > 1e-4) sprintf("%.0f", 100 * e0["nie"] / e0["total"]) else "-",
          `Geslaagde bootstraps` = sum(complete.cases(B)))
      }
    }
    out <- c(out, "VRAAG 3. SCP EN PERFUSIESTRATEGIE", "", "3a. Perfusiestrategie zonder en met SCP in het model (binnen centrum; temperatuur met stilstand ja/nee, duur met temperatuur)",
             pr(rbindlist(Q3)), "", "3b. Mediatie: diepe hypothermie -> antegrade SCP -> uitkomst (g-computatie, risicoverschil; centrum-bootstrap)", pr(rbindlist(MED)), "")
  }
  out
}
out <- c(sprintf("ARTIKEL 4: SELECTIEVE CEREBRALE PERFUSIE BIJ ACUTE TYPE A-DISSECTIE - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "")
out <- c(out, run_pop(ta[iso == TRUE], "HOOFDANALYSE, ZONDER GELIJKTIJDIGE CABG/MITRALIS/TRICUSPIDALIS/PULMONALIS"))
out <- c(out, run_pop(ta, "SENSITIVITEITSANALYSE, ALLE BOOGOPERATIES", full = FALSE))
out <- c(out, "Verkennend; minimaal 10 events per model; geen correctie voor meervoudig toetsen. Eenjaarssterfte t/m operatiejaar ", D1Y_LAST, ".")
f_out <- file.path(out_dir(SUB), "overzicht_artikel4_scp_analyse.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)

}))

# #############################################################################
# DEEL 4. ARTIKEL 3: univariabele en multivariabele analyse
# (= artikel3_uni_multi.R)
# #############################################################################
.run_part("DEEL 4. ARTIKEL 3: univariabele en multivariabele analyse", quote({
# =============================================================================
# artikel3_uni_multi.R  (standalone; run after run_all.R)   Paper 3.
# Perfusion strategy and outcome after open aortic arch surgery: univariable and
# multivariable logistic regression, acute and non-acute (D1) separately.
# Population: arch operations without concomitant CABG or mitral, tricuspid or pulmonary
# valve surgery; MAIN 2013-2024, SENSITIVITY 2018-2024. Per outcome one common sample:
# patients with recorded nadir temperature, arrest (yes/no), arrest duration (if arrest),
# age, sex, EuroSCORE II, redo and centre (complete case). Duration and interaction models
# use the patients with circulatory arrest within that sample.
#
# Every estimate is given four ways:
#   Naief          logistic regression, model-based standard errors, centre ignored
#   CR2            same model, cluster-robust (CR2) standard errors by centre, Satterthwaite df
#   Centrum vast   centre as fixed effect, model-based standard errors
#   Centrum vast + CR2   centre as fixed effect with CR2 standard errors  (MAIN ANALYSIS)
#
# Variables: nadir temperature (per 2 C colder), deep hypothermia (<=20 C vs warmer),
# circulatory arrest (yes/no), arrest duration (per 10 min), perfusion strategy, age (per 10
# years), female sex, EuroSCORE II (logit), redo, centre. Strategy two ways:
#   S6  arrest yes/no x temperature category (deep <=20, moderate 20.1-28, mild >28 C):
#       six groups, reference arrest with moderate hypothermia;
#   SN  no arrest (any temperature) as reference versus arrest with deep, moderate, mild.
# Multivariable models (A: all covariates; B: only covariates with univariable p < .05 in the
# main analysis; perfusion terms always kept):
#   T   temperature (total effect): temperature per 2 C + arrest yes/no + covariates   (A, B)
#   Td  as T with deep hypothermia instead of temperature per 2 C                      (A, B)
#   T2  direct effect: T + arrest duration (0 without arrest)                          (A)
#   D   arrest duration: duration + temperature per 2 C + covariates, arrest patients  (A, B)
#   S6  strategy, six groups + covariates                                              (A, B)
#   SN  arrest per temperature category versus no arrest + covariates                  (A, B)
#   I   interaction: duration x deep hypothermia + covariates, arrest patients; OR per
#       10 min at <=20 C and at >20 C and the p for interaction                         (A)
# Outcomes: in-hospital, 30-day and one-year mortality (one-year: operations to
# CONFIG$d1y_last_year), renal failure, stroke with deficit, gastrointestinal complication;
# re-intervention for bleeding/tamponade (reinterv_30d = 10, any approach) if present.
# Models only with >= 10 events; a group without events (separation) is reported as not
# estimable. Exploratory; no adjustment for multiple testing.
# Output: results/complete_case/paper3_uni_multi/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper3_uni_multi"; options(width = 250)
log_msg("Start artikel3_uni_multi")
d0 <- copy(analysis_datasets()[[1]])
need <- c("year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "d1y", "renal", "stroke_def", "gi")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel3_uni_multi: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(grp = group_of(d0, "D1"), iso = !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
ta <- d0[iso == TRUE & !is.na(grp)]
ta[, `:=`(cold2 = -temp_min / 2, deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)), arrest = as.integer(circ_arrest_b),
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)))]
ta[, dur10 := fifelse(arrest %in% 0, 0, fifelse(arrest %in% 1 & ca_min > 0, ca_min / 10, NA_real_))]
ta[, tcat := fcase(temp_min <= 20, "diep (<=20 C)", temp_min > 20 & temp_min <= 28, "matig (20.1-28 C)", temp_min > 28, "mild (>28 C)")]
# S6: arrest (yes/no) x temperature category, reference arrest with moderate hypothermia
ta[, strat6 := factor(fifelse(is.na(arrest) | is.na(tcat), NA_character_, paste0(fifelse(arrest == 1, "Stilstand, ", "Geen stilstand, "), tcat)),
                      c("Stilstand, matig (20.1-28 C)", "Stilstand, diep (<=20 C)", "Stilstand, mild (>28 C)",
                        "Geen stilstand, diep (<=20 C)", "Geen stilstand, matig (20.1-28 C)", "Geen stilstand, mild (>28 C)"))]
# SN: no arrest (all temperatures) as reference versus arrest per temperature category
ta[, stratN := factor(fcase(arrest %in% 0 & !is.na(tcat), "Geen stilstand", arrest %in% 1 & !is.na(tcat), paste0("Stilstand, ", tcat)),
                      c("Geen stilstand", "Stilstand, diep (<=20 C)", "Stilstand, matig (20.1-28 C)", "Stilstand, mild (>28 C)"))]
rc <- grep("^reinterv_30d$", names(ta), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(ta[[rc]]))); v[v %in% -1] <- NA; ta[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen",
          stroke_def = "Beroerte met restverschijnselen", gi = "Gastro-intestinale complicatie")
if ("rethor" %in% names(ta)) OUTS <- c(OUTS, rethor = "Reinterventie voor bloeding/tamponade")
COVS <- c(age10 = "Leeftijd, per 10 jaar", female = "Vrouw", logit_es2 = "EuroSCORE II (logit, per eenheid)", redo = "Eerdere hartchirurgie (redo)")
LAB <- c(cold2 = "Nadirtemperatuur, per 2 C kouder", deep = "Diepe hypothermie (<=20 C) vs warmer", arrest = "Circulatiestilstand (ja)",
         dur10 = "Duur stilstand, per 10 min", COVS)
D1Y_LAST <- CONFIG$d1y_last_year
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fmt <- function(b, lo, hi) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(lo), exp(hi))
pr <- function(x) capture.output(print(x, nrows = 2000, row.names = FALSE, justify = "left"))
fitg <- function(y, terms, x, fe) suppressWarnings(glm(as.formula(paste(y, "~", paste(c(terms, if (fe) "centrum"), collapse = " + "))), binomial, x))
# estimates of the requested terms: naive and CR2 for one fitted model
est2 <- function(m, x, terms) {
  b <- coef(m); terms <- intersect(terms, names(b)[!is.na(b)])
  s <- summary(m)$coefficients
  nv <- data.table(term = terms, nai = fmt(s[terms, 1], s[terms, 1] - 1.96 * s[terms, 2], s[terms, 1] + 1.96 * s[terms, 2]), p_nai = fp(s[terms, 4]))
  r <- tryCatch(clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"), error = function(e) NULL)
  if (is.null(r)) { nv[, `:=`(cr2 = "-", p_cr2 = "-", p_cr2_num = NA_real_)]; bad <- s[terms, 2] > 5 | abs(s[terms, 1]) > 8; nv[bad, `:=`(nai = "niet schatbaar", p_nai = "-")]; return(nv) }
  r <- r[match(terms, r$Coef), ]; tq <- qt(.975, r$df_Satt)
  nv[, `:=`(cr2 = fmt(r$beta, r$beta - tq * r$SE, r$beta + tq * r$SE), p_cr2 = fp(r$p_Satt), p_cr2_num = r$p_Satt)]
  # separation (a group without or with only events): not estimable
  bad <- s[terms, 2] > 5 | abs(s[terms, 1]) > 8
  nv[bad, `:=`(nai = "niet schatbaar", p_nai = "-", cr2 = "niet schatbaar", p_cr2 = "-", p_cr2_num = NA_real_)]
  nv }
# the four analyses for a set of terms
est4 <- function(y, terms, show, x) {
  a <- est2(fitg(y, terms, x, FALSE), x, show); f <- est2(fitg(y, terms, x, TRUE), x, show)
  out <- data.table(term = show)
  out <- merge(out, a[, .(term, Naief = nai, `p naief` = p_nai, CR2 = cr2, `p CR2` = p_cr2)], by = "term", all.x = TRUE, sort = FALSE)
  out <- merge(out, f[, .(term, `Centrum vast` = nai, `p centrum vast` = p_nai, `Centrum vast + CR2 (HOOFD)` = cr2, `p hoofd` = p_cr2, p_main = p_cr2_num)], by = "term", all.x = TRUE, sort = FALSE)
  out[match(show, term)] }
# OR per 10 min at <=20 C and >20 C from the interaction model (linear combination)
inter <- function(y, x, covs) {
  res <- list()
  for (fe in c(FALSE, TRUE)) {
    m <- fitg(y, c("dur10 * deep", covs), x, fe); b <- coef(m); ok <- !is.na(b)
    Vn <- vcov(m); Vc <- tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) NULL)
    lc <- function(w, V, df) { w <- w[names(b)[ok]]; w[is.na(w)] <- 0; e <- sum(w * b[ok]); se <- sqrt(as.numeric(t(w) %*% V[names(b)[ok], names(b)[ok]] %*% w))
      q <- if (is.null(df)) 1.96 else qt(.975, df); c(fmt(e, e - q * se, e + q * se), fp(2 * (if (is.null(df)) pnorm(-abs(e / se)) else pt(-abs(e / se), df)))) }
    w20 <- setNames(c(1, 1), c("dur10", "dur10:deep")); w0 <- setNames(1, "dur10"); wi <- setNames(1, "dur10:deep")
    G <- nlevels(droplevels(x$centrum)) - 1
    for (k in list(list(lab = if (fe) "Centrum vast" else "Naief", V = Vn, df = NULL), list(lab = if (fe) "Centrum vast + CR2 (HOOFD)" else "CR2", V = Vc, df = G))) {
      if (is.null(k$V)) next
      res[[k$lab]] <- c(lc(w0, k$V, k$df), lc(w20, k$V, k$df), lc(wi, k$V, k$df)[2]) } }
  rbindlist(lapply(names(res), function(n) data.table(Analyse = n, `OR per 10 min bij >20 C` = res[[n]][1], p = res[[n]][2],
    `OR per 10 min bij <=20 C` = res[[n]][3], `p ` = res[[n]][4], `p interactie` = res[[n]][5]))) }
lab_of <- function(t) ifelse(t %in% names(LAB), LAB[t], ifelse(startsWith(t, "strat6"), paste0(sub("^strat6", "", t), " (vs stilstand, matig)"),
                                ifelse(startsWith(t, "stratN"), paste0(sub("^stratN", "", t), " (vs geen stilstand)"), t)))

run_pop <- function(x0, label) {
  out <- c(sprintf("######## %s: %d patienten, %d centra ########", label, nrow(x0), uniqueN(x0$centrum)), "")
  for (v in names(OUTS)) {
    x <- x0[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]
    x <- x[complete.cases(x[, c("cold2", "deep", "arrest", "dur10", "strat6", "stratN", names(COVS), "centrum"), with = FALSE])]; x[, centrum := droplevels(centrum)]
    xa <- x[arrest == 1]; xa[, centrum := droplevels(centrum)]
    ev <- sum(x[[v]] == 1); eva <- sum(xa[[v]] == 1)
    out <- c(out, sprintf("==== %s: %d patienten, %d events (%.1f%%); met stilstand %d patienten, %d events ====", OUTS[[v]], nrow(x), ev, 100 * ev / max(nrow(x), 1), nrow(xa), eva))
    if (ev < 10) { out <- c(out, "Minder dan 10 events: geen modellen.", ""); next }
    S <- x[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1)), by = .(Strategie = strat6)][order(Strategie)]
    # univariable (strategy as one block)
    U <- rbindlist(lapply(c("cold2", "deep", "arrest", "dur10", names(COVS)), function(t) est4(v, t, t, if (t == "dur10") xa else x)))
    Us <- rbind(est4(v, "strat6", grep("^strat6", names(coef(fitg(v, "strat6", x, FALSE))), value = TRUE), x),
                est4(v, "stratN", grep("^stratN", names(coef(fitg(v, "stratN", x, FALSE))), value = TRUE), x))
    U <- rbind(U, Us); pc <- tryCatch(anova(fitg(v, "1", x, FALSE), fitg(v, "centrum", x, FALSE), test = "LRT")$`Pr(>Chi)`[2], error = function(e) NA_real_)
    sig <- U[term %in% names(COVS) & !is.na(p_main) & p_main < .05, term]
    show <- function(T) T[, .(Variabele = lab_of(term), Naief, `p naief`, CR2, `p CR2`, `Centrum vast`, `p centrum vast`, `Centrum vast + CR2 (HOOFD)`, `p hoofd`)]
    out <- c(out, "Uitkomst per strategie (ruw)", pr(S), "", "Univariabel (duur stilstand: patienten met stilstand)", pr(show(U)),
             sprintf("Centrum, LR-toets (univariabel): p=%s. Covariaten met univariabele p < .05 (hoofdanalyse) voor model B: %s.", fp(pc), if (length(sig)) paste(COVS[sig], collapse = ", ") else "geen"), "")
    blocks <- list(
      list(n = "T-A  Temperatuur (totaal effect): temperatuur + stilstand + alle covariaten", t = c("cold2", "arrest", names(COVS)), s = c("cold2", "arrest", names(COVS)), d = x),
      list(n = "T-B  Idem, alleen significante covariaten", t = c("cold2", "arrest", sig), s = c("cold2", "arrest", sig), d = x),
      list(n = "Td-A Diepe hypothermie (totaal effect): diep + stilstand + alle covariaten", t = c("deep", "arrest", names(COVS)), s = c("deep", "arrest"), d = x),
      list(n = "Td-B Idem, alleen significante covariaten", t = c("deep", "arrest", sig), s = c("deep", "arrest"), d = x),
      list(n = "T2-A Direct effect: temperatuur + stilstand + duur + alle covariaten", t = c("cold2", "arrest", "dur10", names(COVS)), s = c("cold2", "arrest", "dur10"), d = x),
      list(n = "D-A  Duur stilstand: duur + temperatuur + alle covariaten (patienten met stilstand)", t = c("dur10", "cold2", names(COVS)), s = c("dur10", "cold2", names(COVS)), d = xa),
      list(n = "D-B  Idem, alleen significante covariaten", t = c("dur10", "cold2", sig), s = c("dur10", "cold2", sig), d = xa),
      list(n = "S6-A Strategie, stilstand ja/nee x temperatuurcategorie (referentie: stilstand matig) + alle covariaten", t = c("strat6", names(COVS)), s = "strat6", d = x),
      list(n = "S6-B Idem, alleen significante covariaten", t = c("strat6", sig), s = "strat6", d = x),
      list(n = "SN-A Stilstand per temperatuurcategorie versus geen stilstand (referentie) + alle covariaten", t = c("stratN", names(COVS)), s = "stratN", d = x),
      list(n = "SN-B Idem, alleen significante covariaten", t = c("stratN", sig), s = "stratN", d = x))
    for (bk in blocks) {
      dd <- bk$d; if (sum(dd[[v]] == 1) < 10) { out <- c(out, bk$n, "Minder dan 10 events.", ""); next }
      sh <- if (length(bk$s) == 1 && bk$s %in% c("strat6", "stratN")) grep(paste0("^", bk$s), names(coef(fitg(v, bk$t, dd, FALSE))), value = TRUE) else bk$s
      M <- est4(v, bk$t, sh, dd)
      out <- c(out, sprintf("%s  [n=%d, events=%d, events per parameter=%.1f]", bk$n, nrow(dd), sum(dd[[v]] == 1), sum(dd[[v]] == 1) / length(bk$t)), pr(show(M)), "")
      write_out(cbind(Populatie = label, Uitkomst = OUTS[[v]], Model = bk$n, show(M)), SUB, paste0("model_", substr(bk$n, 1, 4), "_", v, "_", gsub("[^A-Za-z0-9]+", "_", label)))
    }
    if (eva >= 10 && uniqueN(xa$deep) == 2) {
      I <- inter(v, xa, names(COVS))
      out <- c(out, "I-A  Interactie duur stilstand x diepe hypothermie + alle covariaten (patienten met stilstand)", pr(I), "")
    }
    write_out(cbind(Populatie = label, Uitkomst = OUTS[[v]], show(U)), SUB, paste0("univariabel_", v, "_", gsub("[^A-Za-z0-9]+", "_", label)))
  }
  out }

out <- c(sprintf("ARTIKEL 3: PERFUSIESTRATEGIE EN UITKOMST, UNIVARIABEL EN MULTIVARIABEL (D1, zonder gelijktijdige CABG/mitralis/tricuspidalis/pulmonalis) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "Elke schatting vier keer: naief | CR2 | centrum als vast effect | centrum als vast effect + CR2 (HOOFDANALYSE).",
  "T = temperatuur, totaal effect (zonder duur); T2 = direct effect (met duur); D = duur; S6 = strategie in zes groepen (ref. stilstand matig); SN = stilstand per temperatuur vs geen stilstand; I = interactie. A = alle covariaten; B = covariaten met univariabele p < .05 in de hoofdanalyse.", "")
P1 <- max(CONFIG$study_years)
for (P0 in c(min(CONFIG$study_years), 2018L)) for (g in group_labels("D1"))
  out <- c(out, run_pop(ta[grp == g & year >= P0 & year <= P1], sprintf("%s %s %d-%d", if (P0 == min(CONFIG$study_years)) "HOOFDANALYSE" else "SENSITIVITEITSANALYSE", toupper(g), P0, P1)))
out <- c(out, sprintf("Complete case; per uitkomst dezelfde patienten in alle modellen (duur, interactie: patienten met stilstand). Eenjaarssterfte t/m operatiejaar %d.", D1Y_LAST))
f_out <- file.path(out_dir(SUB), "overzicht_artikel3_uni_multi.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)

}))

# ---- combined overview ---------------------------------------------------------------------
source("R/00_config.R"); source("R/functions.R")
.OV <- c(file.path("paper3_arrest_adjusted", "overzicht_artikel3_correctie_stilstand.txt"),
         file.path("paper4_scp_counts", "overzicht_artikel4_scp.txt"),
         file.path("paper4_scp_analysis", "overzicht_artikel4_scp_analyse.txt"),
         file.path("paper3_uni_multi", "overzicht_artikel3_uni_multi.txt"))
.out <- c(sprintf("ARTIKEL 3 EN 4 - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "", "STATUS", .STATUS, "")
for (.f in .OV) { .p <- file.path(out_dir(dirname(.f)), basename(.f)); .out <- c(.out, if (file.exists(.p)) c(readLines(.p), "") else c(paste("Geen uitvoer:", .f), "")) }
.f_out <- file.path(out_dir("artikel3_en_4"), "overzicht_artikel3_en_4.txt")
writeLines(.out, .f_out); cat("\n", .STATUS, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(.f_out), "\n")
if (interactive()) try(file.show(.f_out), silent = TRUE)
