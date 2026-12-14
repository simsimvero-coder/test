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
# ventilation >24 h; re-exploration for bleeding/tamponade if the registry variable is in the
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
  bc <- grep("^reinterv_benadering$", names(d0), ignore.case = TRUE, value = TRUE)
  if (length(bc)) { b <- suppressWarnings(as.numeric(as.character(d0[[bc]]))); d0[rethor == 1 & b %in% 50, rethor := 0L] }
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
if (HAS_RE) OUTS <- c(OUTS, rethor = "Rethoracotomie voor bloeding/tamponade")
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
    NN[[length(NN) + 1]] <- data.table(Periode = per, Groep = g, `Rethoracotomie voor bloeding/tamponade` = sprintf("%d/%d (%.1f)", sum(y$rethor == 1), nrow(y), 100 * mean(y$rethor == 1)),
      `Bij <=20 C` = y[deep == 1, sprintf("%d/%d (%.1f)", sum(rethor == 1), .N, 100 * mean(rethor == 1))],
      `Bij >20 C` = y[deep == 0, sprintf("%d/%d (%.1f)", sum(rethor == 1), .N, 100 * mean(rethor == 1))]) }
}
RT <- rbindlist(RT); RD <- rbindlist(RD); RS <- rbindlist(RS); CU <- rbindlist(CU, fill = TRUE); NN <- rbindlist(NN)
write_out(CHK, SUB, "0_reinterventie_kolommen"); write_out(RT, SUB, "1_temperatuur"); write_out(RD, SUB, "2_duur_stilstand")
write_out(RS, SUB, "3_splines"); if (nrow(CU)) write_out(CU, SUB, "4_curven"); if (nrow(NN)) write_out(NN, SUB, "5_rethoracotomie_ruw")
pr <- function(x) capture.output(print(x, nrows = 1000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 3: TEMPERATUUR GECORRIGEERD VOOR STILSTAND, EN DUUR GECORRIGEERD VOOR TEMPERATUUR (D1, geisoleerde boogoperaties) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "0. REINTERVENTIE-/RETHORACOTOMIEKOLOMMEN IN DE DATA", pr(CHK), "")
if (nrow(NN)) out <- c(out, "0b. RETHORACOTOMIE VOOR BLOEDING/TAMPONADE (reinterv_30d = 10, percutaan uitgezonderd), RUW", pr(NN), "")
for (P0 in PERIODS) { per <- sprintf("%d-%d", P0, P1); lab <- if (P0 == PERIODS[1]) "HOOFDANALYSE" else "SENSITIVITEITSANALYSE"
  out <- c(out, sprintf("######## %s %s ########", lab, per), "",
    "1. NADIRTEMPERATUUR, OR (95% BI), BINNEN CENTRUM", pr(RT[Periode == per, !"Periode"]), "",
    "2. DUUR CIRCULATIESTILSTAND, OR PER 10 MIN (95% BI), BINNEN CENTRUM, PATIENTEN MET STILSTAND", pr(RD[Periode == per, !"Periode"]), "",
    "3. SPLINES (3 KNOPEN): P VOOR ENIG VERBAND EN VOOR NIET-LINEARITEIT", pr(RS[Periode == per, !"Periode"]), "") }
if (nrow(CU)) out <- c(out, sprintf("4. GESTANDAARDISEERD RISICO %% (95%% INTERVAL), HOOFDMODELLEN, %d-%d", PERIODS[1], P1), pr(CU), "")
f_out <- file.path(out_dir(SUB), "overzicht_artikel3_correctie_stilstand.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
