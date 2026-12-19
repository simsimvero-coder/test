# =============================================================================
# artikel3a_controle_selectie.R  (standalone, ONE file; run after run_all.R)   Paper 3a (non-acute, D1).
# Check of the change between the original temperature curve (artikel3_mediatie_curven.R) and the curve in
# artikel3a_reviewer.R: which part is due to PATIENT SELECTION, MODEL SPECIFICATION and STATISTICAL INFERENCE.
#  0  Flow: from all non-acute patients to the patients actually used in each model (exact n and events).
#  1  Temperature curve (restricted cubic spline, 4 knots) per outcome along a ladder; every step changes ONE thing:
#       S1 original: all patients with temperature, adjusted for arrest yes/no (+ covariates, centre fixed)
#       S2 as S1, original knots, but arrest patients without registered duration excluded (selection of the review script)
#       S3 arrest patients only (duration NOT required), original knots
#       S4 as S3, knots re-estimated in arrest patients
#       S5a as S4 but with the knots of S4, arrest patients with registered duration only (selection only)
#       S5b as S5a, knots re-estimated in that population (knots only)
#       S6 as S5, + arrest duration in the model (= curve of the review script)
#     and, in the original population, the model built up: unadjusted -> + arrest -> + covariates -> + centre fixed.
#     Per step: n, events, centres, % arrest; global test and non-linearity test with three inference methods:
#       (a) Wald chi-square with CR2 covariance (as in the original script), (b) Wald test with CR2 and small-sample
#       HTZ correction (clubSandwich::Wald_test), (c) likelihood ratio test (model-based); OR 18, 24, 28 vs 20 C with
#       CR2 and t distribution (centres - 1 df); standardised risk at 20 and 28 C.
#  2  Deep hypothermia (<=20 C), all patients: models A-D = original selection / duration required x without / with adjustment
#     for arrest yes/no (A = design of run A, artikel3_alles.R: age as natural spline as in run A, no arrest term);
#     and deep versus moderate in arrest patients with (centres - 1) degrees of freedom (as the original strategy contrasts)
#     versus Satterthwaite degrees of freedom (as the review script).
#  3  Figure: the three curves side by side (1 all patients + arrest yes/no; 2 arrest only, no duration; 3 arrest only + duration).
# Adjustment: age (per 10 y), sex, logit EuroSCORE II, previous cardiac surgery (unchanged). Complete case. No new covariates.
# Output: results/complete_case/paper3a_controle/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(splines) })
specs <- load_derived("specs.rds"); BASE <- covar_terms(COVARS_M1, specs)   # covariates exactly as in run A (artikel3_alles.R)
SUB <- "paper3a_controle"; options(width = 250); set.seed(CONFIG$seed); MIN_EV <- 10
log_msg("Start artikel3a_controle_selectie")
d0 <- copy(analysis_datasets()[[1]])
need <- c("year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "d1y", "renal", "stroke_def")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel3a_controle_selectie: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(grp = group_of(d0, "D1"), iso = !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
d0 <- d0[grp %in% "Non-acute"]
d0[, `:=`(deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)), arrest = as.integer(circ_arrest_b),
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)))]
d0[, cadur := fifelse(arrest %in% 1 & ca_min > 0, as.numeric(ca_min), NA_real_)]
d0[, ca10 := cadur / 10]
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen", stroke_def = "Beroerte met restverschijnselen")
if ("vent24" %in% names(d0)) OUTS <- c(OUTS, vent24 = "Beademing >24 uur")
if ("rethor" %in% names(d0)) OUTS <- c(OUTS, rethor = "Reinterventie bloeding/tamponade")
COVS <- c("age10", "female", "logit_es2", "redo")
D1Y_LAST <- CONFIG$d1y_last_year; P1 <- max(CONFIG$study_years); P0S <- c(min(CONFIG$study_years), 2018L)

# ---- helpers ------------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
rcs_basis <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("sp", seq_len(ncol(m))); m }
odat <- function(x, v) { x <- x[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]; x[, centrum := droplevels(centrum)]; x }
# one temperature-spline model with three kinds of inference
spline_row <- function(step, v, x, kn, adj, fe) {
  x <- copy(x); x[, centrum := droplevels(centrum)]
  ev <- sum(x[[v]] == 1); base <- data.table(Stap = step, n = nrow(x), Events = ev, Centra = uniqueN(x$centrum),
    `% stilstand` = sprintf("%.0f", 100 * mean(x$arrest == 1)), Knopen = paste(sprintf("%.1f", kn), collapse = "/"))
  if (ev < MIN_EV) return(cbind(base, Opmerking = "minder dan 10 events"))
  S <- rcs_basis(x$temp_min, kn); sp <- colnames(S); x <- cbind(x, S)
  f1 <- as.formula(paste(v, "~", paste(c(sp, adj, if (fe) "centrum"), collapse = " + ")))
  f0 <- as.formula(paste(v, "~", paste(c("1", adj, if (fe) "centrum"), collapse = " + ")))
  f0n <- as.formula(paste(v, "~", paste(c("sp1", adj, if (fe) "centrum"), collapse = " + ")))
  m1 <- suppressWarnings(glm(f1, binomial, x)); m0 <- suppressWarnings(glm(f0, binomial, x)); m0n <- suppressWarnings(glm(f0n, binomial, x))
  b <- coef(m1); idx <- sp[sp %in% names(b)[!is.na(b)]]; nl <- setdiff(idx, "sp1")
  V <- tryCatch(as.matrix(clubSandwich::vcovCR(m1, cluster = x$centrum, type = "CR2")), error = function(e) NULL)
  wchi <- function(ii) if (is.null(V) || !length(ii)) NA_real_ else tryCatch(as.numeric(pchisq(t(b[ii]) %*% solve(V[ii, ii, drop = FALSE]) %*% b[ii], length(ii), lower.tail = FALSE)), error = function(e) NA_real_)
  htz <- function(ii) if (!length(ii)) c(NA, NA) else tryCatch({ w <- clubSandwich::Wald_test(m1, constraints = clubSandwich::constrain_zero(ii), vcov = "CR2", cluster = x$centrum, test = "HTZ")
    c(w$p_val, w$df_denom) }, error = function(e) c(NA_real_, NA_real_))
  lr <- function(mr) tryCatch(as.numeric(pchisq(deviance(mr) - deviance(m1), df.residual(mr) - df.residual(m1), lower.tail = FALSE)), error = function(e) NA_real_)
  h1 <- htz(idx); h2 <- htz(nl)
  q <- qt(.975, max(uniqueN(x$centrum) - 1, 1))
  orc <- function(g) { if (is.null(V)) return("-"); d <- rcs_basis(g, kn)[1, idx] - rcs_basis(20, kn)[1, idx]; e <- sum(d * b[idx]); se <- sqrt(max(as.numeric(t(d) %*% V[idx, idx] %*% d), 0))
    sprintf("%.2f (%.2f-%.2f)", exp(e), exp(e - q * se), exp(e + q * se)) }
  risk <- function(g) { z <- copy(x); S2 <- rcs_basis(rep(g, nrow(z)), kn); for (j in seq_along(sp)) set(z, j = sp[j], value = S2[, j]); sprintf("%.1f", 100 * mean(predict(m1, z, type = "response"))) }
  cbind(base, `p globaal: Wald CR2 (origineel)` = fp(wchi(idx)), `p globaal: HTZ` = fp(h1[1]), `df HTZ` = sprintf("%.1f", h1[2]), `p globaal: LR` = fp(lr(m0)),
        `p niet-lin: Wald CR2` = fp(wchi(nl)), `p niet-lin: HTZ` = fp(h2[1]), `p niet-lin: LR` = fp(lr(m0n)),
        `OR 18 vs 20` = orc(18), `OR 24 vs 20` = orc(24), `OR 28 vs 20` = orc(28), `Risico 20 C %` = risk(20), `Risico 28 C %` = risk(28), Opmerking = "") }
risk_curve <- function(lab, v, x, kn, adj, grid) { x <- copy(x); x[, centrum := droplevels(centrum)]; if (sum(x[[v]] == 1) < MIN_EV) return(NULL)
  S <- rcs_basis(x$temp_min, kn); sp <- colnames(S); x <- cbind(x, S)
  m <- suppressWarnings(glm(as.formula(paste(v, "~", paste(c(sp, adj, "centrum"), collapse = " + "))), binomial, x)); b <- coef(m); ok <- names(b)[!is.na(b)]
  V <- tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2"))[ok, ok], error = function(e) NULL); if (is.null(V)) return(NULL)
  q <- qt(.975, max(uniqueN(x$centrum) - 1, 1))
  rbindlist(lapply(grid, function(g) { z <- copy(x); S2 <- rcs_basis(rep(g, nrow(z)), kn); for (j in seq_along(sp)) set(z, j = sp[j], value = S2[, j])
    X <- model.matrix(delete.response(terms(m)), model.frame(delete.response(terms(m)), z, xlev = m$xlevels))[, ok, drop = FALSE]
    pp <- as.numeric(plogis(X %*% b[ok])); est <- mean(pp); gr <- colMeans(pp * (1 - pp) * X); se <- sqrt(max(as.numeric(t(gr) %*% V %*% gr), 0)) / (est * (1 - est))
    data.table(Curve = lab, x = g, risk = 100 * est, lo = 100 * plogis(qlogis(est) - q * se), hi = 100 * plogis(qlogis(est) + q * se), n_graad = sum(round(x$temp_min) == g)) })) }
plot3 <- function(CL, file, title) { CL <- CL[!vapply(CL, is.null, logical(1))]; if (!length(CL)) return(invisible(NULL))
  cols <- c("#5C6B70", "#3FA37C", "#0A7353"); n <- length(CL); png(file, width = 620 * n, height = 520, res = 110)
  op <- par(mfrow = c(1, n), mar = c(4.6, 4.6, 3, 1), oma = c(0, 0, 2, 0), family = "sans")
  for (nm in names(CL)) { d <- CL[[nm]]; labs <- unique(d$Curve)
    plot(d$x, d$risk, type = "n", ylim = c(0, min(max(d$hi, na.rm = TRUE), 60)), xlab = "Nadirtemperatuur (C)", ylab = "Gecorrigeerd risico (%)", main = nm, las = 1, bty = "l")
    for (j in seq_along(labs)) { z <- d[Curve == labs[j]]; polygon(c(z$x, rev(z$x)), c(z$lo, rev(pmin(z$hi, 60))), col = adjustcolor(cols[j], .15), border = NA); lines(z$x, z$risk, col = cols[j], lwd = 2.4, lty = j) }
    legend("topright", bty = "n", cex = .72, lwd = 2.4, lty = seq_along(labs), col = cols[seq_along(labs)], legend = labs) }
  mtext(title, outer = TRUE, line = .4, cex = .85); par(op); dev.off(); invisible(NULL) }
dm_row <- function(v, x) { x <- copy(x[arrest == 1 & temp_min <= 28]); x[, centrum := droplevels(centrum)]; if (sum(x[[v]] == 1) < MIN_EV || uniqueN(x$deep) < 2) return(NULL)
  m <- suppressWarnings(glm(as.formula(paste(v, "~ deep +", paste(COVS, collapse = " + "), "+ centrum")), binomial, x))
  V <- as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")); b <- coef(m)["deep"]; se <- sqrt(V["deep", "deep"]); d14 <- nlevels(x$centrum) - 1
  r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r <- r[r$Coef == "deep", ]
  f <- function(q) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - q * se), exp(b + q * se))
  data.table(n = nrow(x), Events = sum(x[[v]] == 1), `CR2, normaal (1.96)` = f(1.96), p = fp(2 * pnorm(-abs(b / se))),
             `CR2, centra-1 df (origineel)` = f(qt(.975, d14)), `p ` = fp(2 * pt(-abs(b / se), d14)), `df ` = d14,
             `CR2, Satterthwaite (review)` = f(qt(.975, r$df_Satt)), `p  ` = fp(r$p_Satt), df = sprintf("%.1f", r$df_Satt)) }
deep4 <- function(v, x) {   # x: covariates + centre + temperature + outcome known (arrest/duration not required)
  one <- function(lab, sel, xx, arr) { xx <- copy(xx); if (arr) xx <- xx[!is.na(arrest)]; xx[, centrum := droplevels(centrum)]; ev <- sum(xx[[v]] == 1)
    row <- data.table(Model = lab, Selectie = sel, `Correctie stilstand` = if (arr) "ja" else "nee", n = nrow(xx), Events = ev,
                      `waarvan stilstand zonder duur` = sum(xx$arrest %in% 1 & is.na(xx$cadur)))
    if (ev < MIN_EV) return(row)
    m <- suppressWarnings(glm(as.formula(paste(v, "~", paste(c("deep", if (arr) "arrest", BASE, "factor(centrum)"), collapse = " + "))), binomial, xx))
    s <- summary(m)$coefficients["deep", ]; r <- tryCatch(clubSandwich::coef_test(m, vcov = "CR2", cluster = xx$centrum, test = "Satterthwaite"), error = function(e) NULL)
    r <- if (is.null(r)) NULL else r[r$Coef == "deep", ]
    cbind(row, `nobs(model)` = nobs(m), `Centrum vast (Wald)` = sprintf("%.2f (%.2f-%.2f)", exp(s[1]), exp(s[1] - 1.96 * s[2]), exp(s[1] + 1.96 * s[2])), p = fp(s[4]),
          `HOOFD (CR2, Satterthwaite)` = if (is.null(r)) "-" else sprintf("%.2f (%.2f-%.2f)", exp(r$beta), exp(r$beta - qt(.975, r$df_Satt) * r$SE), exp(r$beta + qt(.975, r$df_Satt) * r$SE)),
          `p ` = if (is.null(r)) "-" else fp(r$p_Satt), df = if (is.null(r)) "-" else sprintf("%.1f", r$df_Satt)) }
  xd <- x[!(arrest %in% 1 & is.na(cadur))]
  rbindlist(list(one("A", "oorspronkelijk (run A)", x, FALSE), one("B", "oorspronkelijk", x, TRUE),
                 one("C", "bekende duur vereist bij stilstand", xd, FALSE), one("D", "bekende duur vereist bij stilstand", xd, TRUE)), fill = TRUE) }

# ---- run ----------------------------------------------------------------------------------------
out <- c(sprintf("ARTIKEL 3a: CONTROLE VAN PATIENTSELECTIE, MODELSPECIFICATIE EN INFERENTIE (NON-ACUUT, D1) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "Correctie: leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie (ongewijzigd). Splines: 4 knopen (5/35/65/95e percentiel). Complete case.",
  "Inferentie: Wald CR2 = chi-kwadraat met CR2-covariantie (zoals in artikel3_mediatie_curven.R); HTZ = CR2 met kleine-steekproefcorrectie (Wald_test);",
  "LR = likelihood-ratiotoets (modelgebaseerd). OR met CR2 en t-verdeling (aantal centra - 1 vrijheidsgraden). Risico = gestandaardiseerd over de modelpopulatie.", "")
POPS <- list(list(lab = "ZONDER GELIJKTIJDIGE CABG/MITRALIS/TRICUSPIDALIS/PULMONALIS", iso = TRUE), list(lab = "MET GELIJKTIJDIGE CHIRURGIE (ALLE BOOGOPERATIES)", iso = FALSE))
ALL <- list()
for (pp in POPS) for (P0 in P0S) {
  lab <- sprintf("NON-ACUTE | %s | %d-%d", pp$lab, P0, P1); tag <- paste0(if (pp$iso) "zonder" else "met", "_", P0); log_msg(lab)
  xall <- d0[year >= P0 & year <= P1 & (iso == TRUE | !pp$iso)]
  xc <- xall[complete.cases(xall[, c(COVS, "centrum"), with = FALSE])]
  xt <- xc[!is.na(temp_min) & !is.na(arrest)]
  flow <- data.table(Stap = c("Alle non-acute patienten", "Covariaten en centrum bekend (= 'n' in de koppen van artikel3_mediatie_curven.R)",
                              "+ nadirtemperatuur en stilstand ja/nee bekend (= populatie van de originele temperatuurcurve)",
                              "  waarvan met stilstand", "  waarvan met stilstand zonder geregistreerde duur",
                              "+ bij stilstand ook duur bekend (= selectie van artikel3a_reviewer.R)", "  waarvan met stilstand (= populatie van de nieuwe curve)"),
                     Patienten = c(nrow(xall), nrow(xc), nrow(xt), sum(xt$arrest == 1), sum(xt$arrest == 1 & is.na(xt$cadur)),
                                   nrow(xt[!(arrest == 1 & is.na(cadur))]), sum(xt$arrest == 1 & !is.na(xt$cadur))))
  out <- c(out, sprintf("######################## %s ########################", lab), "", "0. VAN BRONPOPULATIE NAAR MODELPOPULATIE", pr(flow), "")
  CURVES <- list()
  for (v in names(OUTS)) {
    x1 <- odat(xt, v); if (sum(x1[[v]] == 1) < MIN_EV) next
    kn0 <- as.numeric(quantile(x1$temp_min, c(.05, .35, .65, .95)))
    x2 <- x1[!(arrest == 1 & is.na(cadur))]; x3 <- x1[arrest == 1]; kn3 <- as.numeric(quantile(x3$temp_min, c(.05, .35, .65, .95)))
    x5 <- x3[!is.na(cadur)]; kn5 <- as.numeric(quantile(x5$temp_min, c(.05, .35, .65, .95)))
    R <- rbindlist(list(
      spline_row("M1 originele populatie, ongecorrigeerd (geen centrum)", v, x1, kn0, NULL, FALSE),
      spline_row("M2 originele populatie, + stilstand ja/nee", v, x1, kn0, "arrest", FALSE),
      spline_row("M3 originele populatie, + stilstand + covariaten", v, x1, kn0, c("arrest", COVS), FALSE),
      spline_row("S1 ORIGINEEL: + stilstand + covariaten + centrum vast", v, x1, kn0, c("arrest", COVS), TRUE),
      spline_row("S2 als S1, stilstand zonder geregistreerde duur uitgesloten", v, x2, kn0, c("arrest", COVS), TRUE),
      spline_row("S3 alleen stilstand (duur niet vereist), originele knopen", v, x3, kn0, COVS, TRUE),
      spline_row("S4 als S3, knopen opnieuw bepaald bij stilstand", v, x3, kn3, COVS, TRUE),
      spline_row("S5a als S4 (knopen S4), alleen stilstand met geregistreerde duur", v, x5, kn3, COVS, TRUE),
      spline_row("S5b als S5a, knopen opnieuw bepaald", v, x5, kn5, COVS, TRUE),
      spline_row("S6 NIEUW: als S5, + duur stilstand in het model", v, x5, kn5, c("ca10", COVS), TRUE)), fill = TRUE)
    write_out(cbind(Uitkomst = OUTS[[v]], R), SUB, paste0("ladder_", v, "_", tag))
    D <- deep4(v, odat(xc[!is.na(temp_min)], v)); write_out(cbind(Uitkomst = OUTS[[v]], D), SUB, paste0("diep_ABCD_", v, "_", tag))
    ALL[[length(ALL) + 1]] <- cbind(Populatie = lab, Uitkomst = OUTS[[v]], R)
    grid <- seq(ceiling(quantile(x1$temp_min, .025)), floor(quantile(x1$temp_min, .975)), 1)
    CR <- rbindlist(list(risk_curve("1 Alle patienten, + stilstand ja/nee", v, x1, kn0, c("arrest", COVS), grid),
                         risk_curve("2 Alleen stilstand, zonder duur", v, x3, kn3, COVS, grid[grid >= min(kn3) - 1 & grid <= max(kn3) + 1]),
                         risk_curve("3 Alleen stilstand, + duur", v, x5, kn5, c("ca10", COVS), grid[grid >= min(kn5) - 1 & grid <= max(kn5) + 1])), fill = TRUE)
    if (nrow(CR)) { CURVES[[OUTS[[v]]]] <- CR; write_out(cbind(Uitkomst = OUTS[[v]], CR), SUB, paste0("drie_curven_", v, "_", tag)) }
    DM <- tryCatch(dm_row(v, x1), error = function(e) NULL)
    out <- c(out, sprintf("==== %s ====", OUTS[[v]]), "1. TEMPERATUURCURVE: STAP VOOR STAP (een verandering per stap)", pr(R), "",
             "2. DIEPE HYPOTHERMIE (<=20 C) VERSUS WARMER, ALLE PATIENTEN (covariaten als run A, centrum vast): MODELLEN A-D (selectie x correctie voor stilstand)", pr(D), "",
             "2b. DIEP VERSUS MATIG BIJ STILSTAND (duur niet vereist): ZELFDE MODEL, DRIE MANIEREN VAN INFERENTIE", if (is.null(DM)) "-" else pr(DM), "",
             "3. DRIE CURVEN NAAST ELKAAR: gestandaardiseerd risico % (95% BI, CR2 en t met centra-1 df) per graad", if (nrow(CR)) pr(dcast(CR[, .(Curve, x, v = sprintf("%.1f (%.1f-%.1f)", risk, lo, hi))], x ~ Curve, value.var = "v")) else "-", "")
  }
  plot3(CURVES[intersect(c("Ziekenhuissterfte", "Nierfalen", "Eenjaarssterfte"), names(CURVES))], file.path(out_dir(SUB), paste0("figuur_drie_curven_", tag, ".png")), paste(lab, "- drie curven"))
}
out <- c(out, "Leeswijzer temperatuurcurve: M1->M2->M3->S1 = modelspecificatie (correctie voor stilstand, covariaten, centrum); S1->S2 = selectie door vereiste duur;",
         "S1->S3 = beperking tot stilstand (zuivere vergelijking: S2->S3 brengt patienten zonder duur terug); S3->S4 = positie van de knopen;",
         "S4->S5a = selectie door vereiste duur binnen stilstand (knopen gelijk); S5a->S5b = knopen; S5b->S6 = correctie voor duur.",
         "Per stap: verschil tussen Wald CR2, HTZ en LR = inferentie.",
         "Leeswijzer diepe hypothermie: A->B = correctie voor stilstand; A->C = selectie; A->D = beide (D komt overeen met sectie 5 van het reviewscript, daar met leeftijd lineair).",
         sprintf("Tabellen (CSV) in: %s", normalizePath(out_dir(SUB))))
f_out <- file.path(out_dir(SUB), "overzicht_artikel3a_controle.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
