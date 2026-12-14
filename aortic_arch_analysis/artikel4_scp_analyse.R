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
