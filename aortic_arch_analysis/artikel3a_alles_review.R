# =============================================================================
# artikel3a_alles_review.R  (standalone, ONE file; run after run_all.R)   Paper 3a (non-acute, D1).
# DEEL 1  Controle van patientselectie, modelspecificatie en inferentie (was artikel3a_controle_selectie.R)
#         Output: results/complete_case/paper3a_controle/overzicht_artikel3a_controle.txt
# DEEL 2  Aanvullende analyses na review, met complete case per onderzoeksvraag (was artikel3a_reviewer.R)
#         Output: results/complete_case/paper3a_reviewer/overzicht_artikel3a_reviewer.txt
# Run: source(file.choose()) and choose this file. Both overviews open at the end.
# =============================================================================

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
#       S5 as S4, arrest patients with registered duration only
#       S6 as S5, + arrest duration in the model (= curve of the review script)
#     and, in the original population, the model built up: unadjusted -> + arrest -> + covariates -> + centre fixed.
#     Per step: n, events, centres, % arrest; global test and non-linearity test with three inference methods:
#       (a) Wald chi-square with CR2 covariance (as in the original script), (b) Wald test with CR2 and small-sample
#       HTZ correction (clubSandwich::Wald_test), (c) likelihood ratio test (model-based); OR 18, 24, 28 vs 20 C with
#       CR2 and t distribution (centres - 1 df); standardised risk at 20 and 28 C.
#  2  Deep hypothermia (<=20 C), all patients (+ arrest yes/no): original selection versus selection of the review script;
#     and deep versus moderate in arrest patients with (centres - 1) degrees of freedom (as the original strategy contrasts)
#     versus Satterthwaite degrees of freedom (as the review script).
#  3  Figure: the three curves side by side (1 all patients + arrest yes/no; 2 arrest only, no duration; 3 arrest only + duration).
# Adjustment: age (per 10 y), sex, logit EuroSCORE II, previous cardiac surgery (unchanged). Complete case. No new covariates.
# Output: results/complete_case/paper3a_controle/
# =============================================================================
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
f_out_controle <- f_out


# #############################################################################
# DEEL 2: AANVULLENDE ANALYSES NA REVIEW
# #############################################################################
# =============================================================================
# artikel3a_reviewer.R  (standalone, ONE file; run after run_all.R)   Paper 3a (non-acute arch surgery, D1).
# Additional analyses requested in the review of paper 3a. Non-acute group (D1) only.
# Populations: without concomitant CABG or mitral, tricuspid or pulmonary valve surgery (MAIN) and all arch
# operations; periods 2013-2024 (MAIN) and 2018-2024. Adjustment: age (per 10 y), sex, logit EuroSCORE II,
# previous cardiac surgery. Complete case. Exploratory.
#  0  Complete case: included versus excluded patients (with p-values) and missing values per variable.
#  1  Interaction nadir temperature x arrest duration, arrest patients only: linear interaction model
#     (four ways; and extended: + preoperative eGFR and procedure type), effect of 10 min longer arrest at 18/22/25/28 C and of 2 C colder at 20/40/60/80 min,
#     flexible model (splines + product term), standardised absolute risk for 18/22/25/28 C x 20/40/60/80 min
#     with the number of patients supporting each cell, a risk map (PNG) masked where support is thin, and a
#     figure of predicted absolute risk by temperature at 20/40/60/80 min with 95% CI (extended model).
#  2  Temperature curves in arrest patients only (adjusted for arrest duration): per temperature band n,
#     events, centres and arrest duration; OR per degree versus 20 C and 24 C; location of the minimum
#     with bootstrap (patients and centres) and sensitivity to the number and position of spline knots;
#     extended adjustment for preoperative eGFR and procedure type (root, descending aorta, valve, FET).
#  3  Overlap and robustness per centre: per centre (anonymous, random order) patients, % deep hypothermia,
#     median nadir temperature; how many centres use deep AND moderate hypothermia; covariate
#     balance and propensity score overlap; leave-one-centre-out; analysis restricted to centres that use
#     both strategies. Centres are never identified (no labels, no ranking).
#  4  Propensity score overlap weighting, deep (<=20 C) versus moderate (20.1-28 C), arrest patients.
#  5  Model comparison: naive, CR2, random intercept, centre fixed effect, centre fixed effect + CR2 (MAIN),
#     within-between random-effects model, aggregated centre-level analysis; Satterthwaite degrees of freedom.
#  6  Cross-level interaction (exploratory): is the association of deep hypothermia with outcome different
#     in centres (per period 2013-2017 / 2018-2024) that use deep hypothermia rarely or routinely?
# Inference: CR2 cluster-robust covariance; CIs and p-values from the t distribution with Satterthwaite degrees
# of freedom (single coefficients) or with (number of centres - 1) degrees of freedom (linear combinations).
# Output: results/complete_case/paper3a_reviewer/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(lme4) })
SUB <- "paper3a_reviewer"; options(width = 250); set.seed(CONFIG$seed)
NBOOT <- 200; MIN_EV <- 10; MIN_CELL <- 20
log_msg("Start artikel3a_reviewer")
d0 <- copy(analysis_datasets()[[1]])
need <- c("year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "d1y", "renal", "stroke_def")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel3a_reviewer: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(grp = group_of(d0, "D1"), iso = !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
d0 <- d0[grp %in% "Non-acute"]
d0[, `:=`(cold2 = -temp_min / 2, deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)), arrest = as.integer(circ_arrest_b),
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)))]
d0[, cadur := fifelse(arrest %in% 1 & ca_min > 0, as.numeric(ca_min), NA_real_)]
d0[, `:=`(ca10 = cadur / 10, era = fifelse(year <= 2017L, "2013-2017", "2018-2024"))]
if ("egfr" %in% names(d0)) d0[, egfr10 := suppressWarnings(as.numeric(egfr)) / 10]
EXTRA <- intersect(c("egfr10", "root_inv", "desc_inv", "conc_valve", "hybrid_fet"), names(d0))   # extended adjustment: preoperative renal function and procedure type
EXTRA_LAB <- "preoperatieve eGFR (per 10 mL/min) en type ingreep (wortel, descendens, aortaklep, FET)"
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen", stroke_def = "Beroerte met restverschijnselen")
if ("vent24" %in% names(d0)) OUTS <- c(OUTS, vent24 = "Beademing >24 uur")
if ("rethor" %in% names(d0)) OUTS <- c(OUTS, rethor = "Reinterventie bloeding/tamponade")
KEY <- intersect(c("dzh", "renal"), names(OUTS))               # outcomes for the risk grid, minimum bootstrap and leave-one-centre-out
COVS <- c("age10", "female", "logit_es2", "redo")
D1Y_LAST <- CONFIG$d1y_last_year; P1 <- max(CONFIG$study_years); P0S <- c(min(CONFIG$study_years), 2018L)

# ---- helpers --------------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fmt <- function(b, lo, hi) ifelse(is.na(b), "-", ifelse(abs(b) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf("%.2f (%.2f-%.2f)", exp(b), exp(lo), exp(hi))))
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
fitg <- function(y, terms, x, fe, w = NULL) { f <- as.formula(paste(y, "~", paste(c(terms, if (fe) "centrum"), collapse = " + ")))
  suppressWarnings(if (is.null(w)) glm(f, binomial, x) else glm(f, quasibinomial, x, weights = w)) }
vc <- function(m, x, cr2) { b <- coef(m); ok <- names(b)[!is.na(b)]
  V <- if (cr2) tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) NULL) else vcov(m)
  if (is.null(V)) NULL else V[ok, ok] }
FOUR <- list(list(lab = "Naief", fe = FALSE, cr2 = FALSE), list(lab = "CR2", fe = FALSE, cr2 = TRUE),
             list(lab = "Centrum vast", fe = TRUE, cr2 = FALSE), list(lab = "Centrum vast + CR2 (HOOFD)", fe = TRUE, cr2 = TRUE))
# single coefficient: model-based Wald, or CR2 with Satterthwaite degrees of freedom
coef1 <- function(m, x, term, cr2, scale = 1) {
  b <- coef(m); if (!term %in% names(b) || is.na(b[term])) return(list(est = "niet schatbaar", p = "-", df = "-"))
  if (cr2) { r <- tryCatch(clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"), error = function(e) NULL)
    if (is.null(r)) return(list(est = "-", p = "-", df = "-")); r <- r[r$Coef == term, ]; q <- qt(.975, r$df_Satt)
    return(list(est = fmt(scale * r$beta, scale * (r$beta - q * r$SE), scale * (r$beta + q * r$SE)), p = fp(r$p_Satt), df = sprintf("%.1f", r$df_Satt))) }
  s <- summary(m)$coefficients; e <- s[term, 1]; se <- s[term, 2]
  list(est = fmt(scale * e, scale * (e - 1.96 * se), scale * (e + 1.96 * se)), p = fp(2 * pnorm(-abs(e / se))), df = "-") }
lincomb <- function(m, V, w, df) { b <- coef(m); ok <- names(b)[!is.na(b)]
  if (any(!names(w)[w != 0] %in% ok)) return(c("niet schatbaar", "-")); ww <- setNames(numeric(length(ok)), ok); ww[names(w)] <- as.numeric(w)
  e <- sum(ww * b[ok]); se <- sqrt(max(as.numeric(t(ww) %*% V %*% ww), 0)); q <- if (is.null(df)) 1.96 else qt(.975, df)
  o <- fmt(e, e - q * se, e + q * se); if (o == "niet schatbaar") return(c(o, "-"))
  c(o, fp(2 * (if (is.null(df)) pnorm(-abs(e / se)) else pt(-abs(e / se), df)))) }
waldp <- function(m, V, idx) { b <- coef(m); idx <- idx[idx %in% names(b)[!is.na(b)]]; if (!length(idx)) return(NA_real_)
  tryCatch(as.numeric(pchisq(t(b[idx]) %*% solve(V[idx, idx, drop = FALSE]) %*% b[idx], length(idx), lower.tail = FALSE)), error = function(e) NA_real_) }
odat <- function(x, v) { x <- x[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]; x[, centrum := droplevels(centrum)]; x }
rcs_basis <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("sp", seq_len(ncol(m))); m }
# standardised risk (g-computation over the analysed patients) with delta-method CI
std_risk <- function(m, V, x, setx) { b <- coef(m); ok <- names(b)[!is.na(b)]; b <- b[ok]; xx <- setx(copy(x))
  X <- model.matrix(delete.response(terms(m)), model.frame(delete.response(terms(m)), xx, xlev = m$xlevels))[, ok, drop = FALSE]
  p <- as.numeric(plogis(X %*% b)); est <- mean(p); gr <- colMeans(p * (1 - p) * X)
  se <- sqrt(max(as.numeric(t(gr) %*% V %*% gr), 0)) / (est * (1 - est))
  c(risk = 100 * est, lo = 100 * plogis(qlogis(est) - 1.96 * se), hi = 100 * plogis(qlogis(est) + 1.96 * se)) }
pt_risk <- function(m, x, setx) mean(predict(m, setx(copy(x)), type = "response"))
smd <- function(a, b) { s <- sqrt((var(a, na.rm = TRUE) + var(b, na.rm = TRUE)) / 2); if (!is.finite(s) || s == 0) NA_real_ else (mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE)) / s }
wsmd <- function(z, g, w) { m1 <- weighted.mean(z[g == 1], w[g == 1]); m0 <- weighted.mean(z[g == 0], w[g == 0])
  s <- sqrt((var(z[g == 1]) + var(z[g == 0])) / 2); if (!is.finite(s) || s == 0) NA_real_ else (m1 - m0) / s }
ptest <- function(a, b, cont) tryCatch(if (cont) wilcox.test(a, b)$p.value else { t <- table(c(rep(0, length(a)), rep(1, length(b))), c(a, b))
  if (min(dim(t)) < 2) NA_real_ else suppressWarnings(if (min(chisq.test(t)$expected) < 5) fisher.test(t)$p.value else chisq.test(t)$p.value) }, error = function(e) NA_real_)
med <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%.1f [%.1f-%.1f]", median(z), quantile(z, .25), quantile(z, .75)) }
pct <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%d/%d (%.1f%%)", sum(z == 1), length(z), 100 * mean(z == 1)) }
GREENS <- colorRampPalette(c("#F3FAF6", "#CFE9DC", "#8FCDB4", "#3FA37C", "#0A7353", "#05402E"))(60)

# ---- 0. complete case: included versus excluded -----------------------------------------------------------
cc_table <- function(x) {
  x <- copy(x); x[, inc := complete.cases(x[, c(COVS, "temp_min", "arrest"), with = FALSE])]   # duration NOT required here (only in analyses that use it)
  a <- x[inc == TRUE]; b <- x[inc == FALSE]
  rows <- list(c("Patienten", sprintf("%d", nrow(a)), sprintf("%d", nrow(b)), "-"),
    c("Leeftijd, jaar", med(a$age), med(b$age), fp(ptest(a$age, b$age, TRUE))),
    c("Vrouw", pct(a$female), pct(b$female), fp(ptest(a$female, b$female, FALSE))),
    c("EuroSCORE II (logit)", med(a$logit_es2), med(b$logit_es2), fp(ptest(a$logit_es2, b$logit_es2, TRUE))),
    c("Eerdere hartchirurgie", pct(a$redo), pct(b$redo), fp(ptest(a$redo, b$redo, FALSE))),
    c("Operatiejaar", med(a$year), med(b$year), fp(ptest(a$year, b$year, TRUE))))
  if ("urgentie" %in% names(x)) rows[[length(rows) + 1]] <- c("Electief (urgentie 10)", pct(as.integer(a$urgentie %in% 10)), pct(as.integer(b$urgentie %in% 10)),
                                                              fp(ptest(as.integer(a$urgentie %in% 10), as.integer(b$urgentie %in% 10), FALSE)))
  if ("path3" %in% names(x)) rows[[length(rows) + 1]] <- c("Aneurysma (pathologie)", pct(as.integer(a$path3 %in% "Aneurysm")), pct(as.integer(b$path3 %in% "Aneurysm")),
                                                           fp(ptest(as.integer(a$path3 %in% "Aneurysm"), as.integer(b$path3 %in% "Aneurysm"), FALSE)))
  for (v in names(OUTS)) { za <- odat(a, v)[[v]]; zb <- odat(b, v)[[v]]
    rows[[length(rows) + 1]] <- c(OUTS[[v]], pct(za), pct(zb), fp(ptest(za, zb, FALSE))) }
  tb <- as.data.table(do.call(rbind, rows)); setnames(tb, c("Kenmerk", "Geincludeerd", "Uitgesloten", "p"))
  ms <- data.table(Variabele = c("Nadirtemperatuur", "Circulatiestilstand ja/nee", "Duur stilstand (bij stilstand)", "Leeftijd", "Geslacht", "EuroSCORE II", "Eerdere hartchirurgie"),
    Ontbrekend = c(sum(is.na(x$temp_min)), sum(is.na(x$arrest)), sum(x$arrest %in% 1 & is.na(x$cadur)), sum(is.na(x$age10)), sum(is.na(x$female)), sum(is.na(x$logit_es2)), sum(is.na(x$redo))))
  ms[, `%` := round(100 * Ontbrekend / nrow(x), 1)]
  list(tab = tb, miss = ms) }

# ---- 1. interaction temperature x duration (arrest patients) ----------------------------------------------
TG <- c(18, 22, 25, 28); DG <- c(20, 40, 60, 80)
interaction_block <- function(v, x) {
  x <- copy(x); x[, `:=`(Tc = temp_min - 24, Dc = (cadur - 40) / 10)]
  res <- list(); eff <- list(); m_main <- NULL; V_main <- NULL
  for (k in FOUR) { m <- fitg(v, c("Tc * Dc", COVS), x, k$fe); V <- vc(m, x, k$cr2); if (is.null(V)) next
    if (k$cr2 && k$fe) { m_main <- m; V_main <- V }
    ci <- coef1(m, x, "Tc:Dc", k$cr2)
    res[[length(res) + 1]] <- data.table(Analyse = k$lab, `Interactie OR (per 1 C warmer x 10 min langer)` = ci$est, p = ci$p, `df (Satterthwaite)` = ci$df)
    df <- if (k$cr2) nlevels(x$centrum) - 1 else NULL
    for (t in TG) { r <- lincomb(m, V, c(Dc = 1, `Tc:Dc` = t - 24), df)
      eff[[length(eff) + 1]] <- data.table(Analyse = k$lab, Effect = sprintf("10 min langer stilstand bij %d C", t), `OR (95% BI)` = r[1], p = r[2]) }
    for (dd in DG) { r <- lincomb(m, V, c(Tc = -2, `Tc:Dc` = -2 * (dd - 40) / 10), df)
      eff[[length(eff) + 1]] <- data.table(Analyse = k$lab, Effect = sprintf("2 C kouder bij %d min stilstand", dd), `OR (95% BI)` = r[1], p = r[2]) } }
  # extended model: + preoperative eGFR and procedure type (centre fixed effect + CR2)
  XLAB <- "Uitgebreid: HOOFD + eGFR + type ingreep"; xe <- x[complete.cases(x[, EXTRA, with = FALSE])]; xe[, centrum := droplevels(centrum)]; m_ext <- NULL; V_ext <- NULL
  if (length(EXTRA) && sum(xe[[v]] == 1) >= MIN_EV) { m_ext <- fitg(v, c("Tc * Dc", COVS, EXTRA), xe, TRUE); V_ext <- vc(m_ext, xe, TRUE)
    if (!is.null(V_ext)) { ci <- coef1(m_ext, xe, "Tc:Dc", TRUE); df <- nlevels(xe$centrum) - 1
      res[[length(res) + 1]] <- data.table(Analyse = sprintf("%s (n=%d, events=%d)", XLAB, nrow(xe), sum(xe[[v]] == 1)), `Interactie OR (per 1 C warmer x 10 min langer)` = ci$est, p = ci$p, `df (Satterthwaite)` = ci$df)
      for (t in TG) { r <- lincomb(m_ext, V_ext, c(Dc = 1, `Tc:Dc` = t - 24), df)
        eff[[length(eff) + 1]] <- data.table(Analyse = XLAB, Effect = sprintf("10 min langer stilstand bij %d C", t), `OR (95% BI)` = r[1], p = r[2]) }
      for (dd in DG) { r <- lincomb(m_ext, V_ext, c(Tc = -2, `Tc:Dc` = -2 * (dd - 40) / 10), df)
        eff[[length(eff) + 1]] <- data.table(Analyse = XLAB, Effect = sprintf("2 C kouder bij %d min stilstand", dd), `OR (95% BI)` = r[1], p = r[2]) } } }
  E <- rbindlist(eff); if (nrow(E)) E <- dcast(E, Effect ~ Analyse, value.var = c("OR (95% BI)", "p"))
  # flexible model: splines for temperature and duration (3 knots) + linear product term (centre fixed effect + CR2)
  kt <- quantile(x$temp_min, c(.1, .5, .9)); kd <- quantile(x$cadur, c(.1, .5, .9)); flex <- "-"
  if (uniqueN(kt) == 3 && uniqueN(kd) == 3) {
    St <- rcs_basis(x$temp_min, kt); colnames(St) <- paste0("t", seq_len(ncol(St))); Sd <- rcs_basis(x$cadur, kd); colnames(Sd) <- paste0("d", seq_len(ncol(Sd)))
    xf <- cbind(copy(x), St, Sd); mf <- fitg(v, c(colnames(St), colnames(Sd), "Tc:Dc", COVS), xf, TRUE); Vf <- vc(mf, xf, TRUE)
    if (!is.null(Vf)) { ci <- coef1(mf, xf, "Tc:Dc", TRUE)
      flex <- sprintf("Flexibel model (splines temperatuur en duur, 3 knopen; centrum vast + CR2): interactie OR %s, p=%s, df %s; p niet-lineair temperatuur %s, duur %s",
                      ci$est, ci$p, ci$df, fp(waldp(mf, Vf, "t2")), fp(waldp(mf, Vf, "d2"))) } }
  # risk grid with support (patients within +-2 C and +-10 min of the cell)
  G <- NULL; MAP <- NULL; LN <- NULL
  if (!is.null(V_ext)) { m_main <- m_ext; V_main <- V_ext; x <- xe; GLAB <- XLAB } else GLAB <- "HOOFD"
  if (!is.null(m_main)) {
    G <- rbindlist(lapply(TG, function(t) rbindlist(lapply(DG, function(dd) {
      s <- x[abs(temp_min - t) <= 2 & abs(cadur - dd) <= 10]; ok <- nrow(s) >= MIN_CELL
      r <- std_risk(m_main, V_main, x, function(z) z[, `:=`(Tc = t - 24, Dc = (dd - 40) / 10)])
      data.table(Model = GLAB, Temperatuur = paste0(t, " C"), Duur = paste0(dd, " min"), `n in omgeving` = nrow(s), `events in omgeving` = sum(s[[v]] == 1),
                 `Risico % (95% BI)` = if (ok) sprintf("%.1f (%.1f-%.1f)", r[1], r[2], r[3]) else "onvoldoende ondersteuning") }))))
    tg <- seq(floor(quantile(x$temp_min, .025)), ceiling(quantile(x$temp_min, .975)), .5); dg <- seq(floor(quantile(x$cadur, .025) / 5) * 5, ceiling(quantile(x$cadur, .975) / 5) * 5, 2.5)
    MAP <- list(t = tg, d = dg, z = outer(tg, dg, Vectorize(function(t, dd) {
      if (nrow(x[abs(temp_min - t) <= 2 & abs(cadur - dd) <= 10]) < MIN_CELL) return(NA_real_)
      100 * pt_risk(m_main, x, function(z) z[, `:=`(Tc = t - 24, Dc = (dd - 40) / 10)]) })))
    write_out(cbind(Uitkomst = OUTS[[v]], data.table(expand.grid(Temperatuur = tg, Duur = dg))[, `Risico %` := as.vector(MAP$z)]), SUB, paste0("risicokaart_", v))
    # predicted absolute risk by temperature at 20/40/60/80 min, with 95% CI, only where supported
    tl <- seq(floor(quantile(x$temp_min, .025)), ceiling(quantile(x$temp_min, .975)), 1)
    LN <- rbindlist(lapply(DG, function(dd) rbindlist(lapply(tl, function(t) { if (nrow(x[abs(temp_min - t) <= 2 & abs(cadur - dd) <= 10]) < MIN_CELL) return(NULL)
      r <- std_risk(m_main, V_main, x, function(z) z[, `:=`(Tc = t - 24, Dc = (dd - 40) / 10)]); data.table(Duur = dd, x = t, risk = r[1], lo = r[2], hi = r[3]) })))) }
  list(int = rbindlist(res), eff = E, flex = flex, grid = G, map = MAP, lines = LN, glab = GLAB) }
plot_lines <- function(LL, file, title) {
  LL <- LL[!vapply(LL, function(z) is.null(z) || !nrow(z), logical(1))]; if (!length(LL)) return(invisible(NULL))
  cols <- c("#8FCDB4", "#3FA37C", "#0A7353", "#05402E"); n <- length(LL); png(file, width = 640 * n, height = 540, res = 110)
  op <- par(mfrow = c(1, n), mar = c(4.6, 4.6, 3, 1), oma = c(0, 0, 2, 0), family = "sans")
  for (nm in names(LL)) { d <- LL[[nm]]; plot(d$x, d$risk, type = "n", ylim = c(0, max(d$hi, na.rm = TRUE) * 1.05), xlab = "Nadirtemperatuur (C)", ylab = "Gecorrigeerd risico (%)", main = nm, las = 1, bty = "l")
    for (j in seq_along(DG)) { z <- d[Duur == DG[j]]; if (!nrow(z)) next
      polygon(c(z$x, rev(z$x)), c(z$lo, rev(z$hi)), col = adjustcolor(cols[j], .18), border = NA); lines(z$x, z$risk, col = cols[j], lwd = 2.4) }
    legend("topleft", bty = "n", cex = .8, lwd = 2.4, col = cols, legend = paste(DG, "min stilstand")) }
  mtext(title, outer = TRUE, line = .4, cex = .85); par(op); dev.off(); invisible(NULL) }
plot_maps <- function(MAPS, file, title) {
  MAPS <- MAPS[!vapply(MAPS, is.null, logical(1))]; if (!length(MAPS)) return(invisible(NULL))
  n <- length(MAPS); png(file, width = 640 * n, height = 560, res = 110)
  op <- par(mfrow = c(1, n), mar = c(4.6, 4.6, 3, 5.5), oma = c(0, 0, 2, 0), family = "sans")
  for (nm in names(MAPS)) { M <- MAPS[[nm]]; zr <- range(M$z, na.rm = TRUE); if (!all(is.finite(zr))) next
    image(M$t, M$d, M$z, col = GREENS, zlim = zr, xlab = "Nadirtemperatuur (C)", ylab = "Duur circulatiestilstand (min)", main = nm, las = 1, useRaster = TRUE)
    contour(M$t, M$d, M$z, add = TRUE, col = "#1F2A2E", labcex = .7, nlevels = 6)
    box(); u <- par("usr"); ys <- seq(u[3], u[4], length.out = length(GREENS) + 1); xs <- u[2] + c(.03, .07) * diff(u[1:2])
    par(xpd = NA); rect(xs[1], ys[-length(ys)], xs[2], ys[-1], col = GREENS, border = NA)
    text(xs[2], c(u[3], u[4]), sprintf(" %.1f%%", zr), adj = 0, cex = .75); par(xpd = FALSE) }
  mtext(title, outer = TRUE, line = .4, cex = .85); par(op); dev.off(); invisible(NULL) }

# ---- 2. temperature curves in arrest patients only ----------------------------------------------------------
bands <- function(v, x) { br <- c(-Inf, 18, 20, 22, 24, 26, 28, Inf); lb <- c("<=18", "18.1-20", "20.1-22", "22.1-24", "24.1-26", "26.1-28", ">28")
  x[, band := factor(cut(temp_min, br, lb, right = TRUE), lb)]
  x[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1), Centra = uniqueN(centrum),
        `Centra met >=5 pt` = sum(table(droplevels(centrum)) >= 5), `Duur stilstand, mediaan [IQR]` = med(cadur)), by = .(`Temperatuur (C)` = band)][order(`Temperatuur (C)`)] }
KNOTSETS <- list(`3 knopen (10/50/90e pct)` = c(.10, .50, .90), `4 knopen (5/35/65/95e pct; HOOFD)` = c(.05, .35, .65, .95),
                 `5 knopen (5/27.5/50/72.5/95e pct)` = c(.05, .275, .50, .725, .95), `4 knopen, gelijk verdeeld` = "eq", `4 knopen, vast 18/22/26/30 C` = "fix")
knots_of <- function(z, ks) { if (identical(ks, "eq")) { r <- quantile(z, c(.05, .95)); seq(r[1], r[2], length.out = 4) } else if (identical(ks, "fix")) c(18, 22, 26, 30) else as.numeric(quantile(z, ks)) }
temp_curve <- function(v, x, kn, grid, fe = TRUE, cr2 = TRUE, keep = FALSE, extra = NULL) {
  S <- rcs_basis(x$temp_min, kn); sp <- colnames(S); xx <- cbind(copy(x), S)
  m <- fitg(v, c(sp, "ca10", COVS, extra), xx, fe); V <- if (keep) vc(m, xx, cr2) else NULL
  setx <- function(g) function(z) { S2 <- rcs_basis(rep(g, nrow(z)), kn); for (j in seq_along(sp)) set(z, j = sp[j], value = S2[, j]); z }
  list(m = m, V = V, xx = xx, sp = sp, setx = setx, kn = kn) }
argmin_curve <- function(v, x, kn, grid) { tc <- tryCatch(temp_curve(v, x, kn, grid), error = function(e) NULL); if (is.null(tc)) return(NA_real_)
  r <- vapply(grid, function(g) pt_risk(tc$m, tc$xx, tc$setx(g)), numeric(1)); grid[which.min(r)] }
curve_block <- function(v, x, boot, extra = NULL) {
  grid <- seq(ceiling(quantile(x$temp_min, .025)), floor(quantile(x$temp_min, .975)), 1); if (length(grid) < 4) return(NULL)
  kn <- quantile(x$temp_min, c(.05, .35, .65, .95)); if (uniqueN(kn) < 4) return(NULL)
  ref20 <- grid[which.min(abs(grid - 20))]; ref24 <- grid[which.min(abs(grid - 24))]
  P <- list(); OR <- list(); RK <- list()
  for (k in FOUR) { tc <- temp_curve(v, x, kn, grid, k$fe, k$cr2, keep = TRUE, extra = extra); if (is.null(tc$V)) next
    P[[k$lab]] <- data.table(Analyse = k$lab, `p verband` = fp(waldp(tc$m, tc$V, tc$sp)), `p niet-lineair` = fp(waldp(tc$m, tc$V, tc$sp[-1])))
    b <- coef(tc$m)[tc$sp]; Vs <- tc$V[tc$sp, tc$sp]
    for (rf in c(ref20, ref24)) { Sr <- rcs_basis(rf, kn)[1, ]
      OR[[length(OR) + 1]] <- rbindlist(lapply(grid, function(g) { dd <- rcs_basis(g, kn)[1, ] - Sr; e <- sum(dd * b); se <- sqrt(max(as.numeric(t(dd) %*% Vs %*% dd), 0))
        data.table(Analyse = k$lab, Referentie = paste0(rf, " C"), x = g, v = sprintf("%.2f (%.2f-%.2f)", exp(e), exp(e - 1.96 * se), exp(e + 1.96 * se))) })) }
    if (k$fe && k$cr2) RK <- rbindlist(lapply(grid, function(g) { r <- std_risk(tc$m, tc$V, tc$xx, tc$setx(g)); data.table(x = g, `Risico % (95% BI)` = sprintf("%.1f (%.1f-%.1f)", r[1], r[2], r[3]), risk = r[1]) })) }
  OR <- rbindlist(OR); if (nrow(OR)) write_out(cbind(Uitkomst = OUTS[[v]], OR), SUB, paste0("or_temperatuur_stilstand_", v, if (length(extra)) "_uitgebreid"))
  show <- c(18, 20, 22, 24, 26, 28, 30, 32); OW <- if (nrow(OR)) dcast(OR[x %in% show], Referentie + x ~ Analyse, value.var = "v") else NULL
  if (!is.null(OW)) OW <- OW[, intersect(c("Referentie", "x", sapply(FOUR, `[[`, "lab")), names(OW)), with = FALSE]
  # knot sensitivity (centre fixed effect + CR2)
  KS <- rbindlist(lapply(names(KNOTSETS), function(nm) { k2 <- knots_of(x$temp_min, KNOTSETS[[nm]]); if (uniqueN(k2) < length(k2)) return(NULL)
    tc <- tryCatch(temp_curve(v, x, k2, grid, TRUE, TRUE, keep = TRUE, extra = extra), error = function(e) NULL); if (is.null(tc) || is.null(tc$V)) return(NULL)
    r <- vapply(grid, function(g) pt_risk(tc$m, tc$xx, tc$setx(g)), numeric(1)); b <- coef(tc$m)[tc$sp]; Vs <- tc$V[tc$sp, tc$sp]
    dd <- rcs_basis(28, k2)[1, ] - rcs_basis(20, k2)[1, ]; e <- sum(dd * b); se <- sqrt(max(as.numeric(t(dd) %*% Vs %*% dd), 0))
    data.table(Knopen = nm, `Posities (C)` = paste(sprintf("%.1f", k2), collapse = "/"), `Minimum bij (C)` = grid[which.min(r)],
               `Risico in minimum %` = sprintf("%.1f", 100 * min(r)), `OR 28 vs 20 C` = sprintf("%.2f (%.2f-%.2f)", exp(e), exp(e - 1.96 * se), exp(e + 1.96 * se)),
               `p verband` = fp(waldp(tc$m, tc$V, tc$sp)), `p niet-lineair` = fp(waldp(tc$m, tc$V, tc$sp[-1])), AIC = sprintf("%.1f", AIC(tc$m))) }))
  # bootstrap of the location of the minimum (patients; centres)
  BT <- NULL
  if (boot) { cl <- levels(x$centrum)
    BT <- rbindlist(lapply(c("patienten", "centra"), function(bt) {
      mins <- replicate(NBOOT, { y <- if (bt == "patienten") x[sample(.N, .N, TRUE)] else { s <- sample(cl, length(cl), TRUE)
          rbindlist(lapply(seq_along(s), function(i) x[centrum == s[i]][, centrum := factor(paste0(s[i], "_", i))])) }
        y[, centrum := droplevels(factor(centrum))]; argmin_curve(v, y, kn, grid) })
      mins <- mins[!is.na(mins)]; if (!length(mins)) return(NULL)
      data.table(Bootstrap = bt, Geslaagd = length(mins), `Minimum mediaan (C)` = median(mins), `95% interval (C)` = sprintf("%.0f-%.0f", quantile(mins, .025), quantile(mins, .975)),
                 `% minimum aan rand van het bereik` = sprintf("%.0f%%", 100 * mean(mins %in% range(grid))),
                 `% minimum 26-29 C` = sprintf("%.0f%%", 100 * mean(mins >= 26 & mins <= 29))) })) }
  list(p = rbindlist(P), orw = OW, risk = RK, knots = KS, boot = BT, min = if (length(RK)) RK$x[which.min(RK$risk)] else NA) }

# ---- 3. overlap and robustness per centre ------------------------------------------------------------------
centre_overlap <- function(x) {   # x: arrest patients, deep or moderate
  cs <- x[, .(n = .N, diep = sum(deep == 1), matig = sum(deep == 0)), by = centrum]
  per_era <- x[, .(beide = sum(deep == 1) >= 5 & sum(deep == 0) >= 5), by = .(centrum, era)][, .(`Centra met >=5 diep en >=5 matig` = sum(beide)), by = .(Periode = era)]
  pd <- 100 * cs$diep / cs$n
  data.table(Kenmerk = c("Centra met stilstand-patienten", "Centra die diepe hypothermie toepassen (>=1)", "Centra die matige hypothermie toepassen (>=1)",
                         "Centra met >=5 diep EN >=5 matig (informatief binnen centrum)", "Patienten in die centra",
                         "% diep per centrum: min / P25 / mediaan / P75 / max",
                         "Centra met <10% diep", "Centra met 10-50% diep", "Centra met >50% diep"),
             Waarde = c(nrow(cs), sum(cs$diep > 0), sum(cs$matig > 0), sum(cs$diep >= 5 & cs$matig >= 5), sum(cs[diep >= 5 & matig >= 5]$n),
                        paste(sprintf("%.0f", quantile(pd, c(0, .25, .5, .75, 1))), collapse = " / "),
                        sum(pd < 10), sum(pd >= 10 & pd <= 50), sum(pd > 50))) -> a
  list(tab = a, era = per_era, both = as.character(cs[diep >= 5 & matig >= 5]$centrum)) }
per_centre <- function(x) {   # all patients of the block; anonymous, RANDOM order (no ranking, no labels)
  cs <- x[, .(Patienten = .N, `Met stilstand` = sum(arrest == 1), `Diepe hypothermie, %` = round(100 * mean(deep == 1), 1),
              `Diep bij stilstand, %` = if (any(arrest == 1)) round(100 * mean(deep[arrest == 1] == 1), 1) else NA_real_,
              `Mediane nadirtemperatuur (C) [IQR]` = med(temp_min), `Mediane duur stilstand (min)` = if (any(!is.na(cadur))) sprintf("%.0f", median(cadur, na.rm = TRUE)) else "-"), by = centrum]
  cs <- cs[sample(.N)]; cs[, centrum := NULL]; cbind(Centrum = paste("centrum", seq_len(nrow(cs)), "(willekeurige volgorde)"), cs) }
balance <- function(x) {   # covariate balance and propensity overlap, deep versus moderate
  ps <- tryCatch(fitted(suppressWarnings(glm(as.formula(paste("deep ~", paste(c(COVS, "centrum"), collapse = " + "))), binomial, x))), error = function(e) rep(NA_real_, nrow(x)))
  x <- copy(x); x[, ps := ps]; x[, w := fifelse(deep == 1, 1 - ps, ps)]
  B <- rbindlist(lapply(COVS, function(z) data.table(Kenmerk = c(age10 = "Leeftijd (per 10 j)", female = "Vrouw", logit_es2 = "EuroSCORE II (logit)", redo = "Eerdere hartchirurgie")[[z]],
    Diep = sprintf("%.2f", mean(x[deep == 1][[z]])), Matig = sprintf("%.2f", mean(x[deep == 0][[z]])),
    `SMD ongewogen` = sprintf("%.2f", smd(x[deep == 1][[z]], x[deep == 0][[z]])), `SMD na overlap weighting` = sprintf("%.2f", wsmd(x[[z]], x$deep, x$w)))))
  lo <- max(min(x[deep == 1]$ps), min(x[deep == 0]$ps)); hi <- min(max(x[deep == 1]$ps), max(x[deep == 0]$ps))
  O <- data.table(Groep = c("Diep", "Matig"), n = c(sum(x$deep == 1), sum(x$deep == 0)),
    `Propensity P5 / mediaan / P95` = c(paste(sprintf("%.2f", quantile(x[deep == 1]$ps, c(.05, .5, .95))), collapse = " / "), paste(sprintf("%.2f", quantile(x[deep == 0]$ps, c(.05, .5, .95))), collapse = " / ")),
    `% binnen gemeenschappelijk bereik` = c(sprintf("%.0f%%", 100 * mean(x[deep == 1]$ps >= lo & x[deep == 1]$ps <= hi)), sprintf("%.0f%%", 100 * mean(x[deep == 0]$ps >= lo & x[deep == 0]$ps <= hi))))
  list(bal = B, ov = O, x = x) }
loco <- function(v, x, expo, adj) {   # leave-one-centre-out, centre fixed effect + CR2; centres not identified
  cl <- levels(x$centrum)
  R <- rbindlist(lapply(cl, function(c0) { y <- x[centrum != c0]; y[, centrum := droplevels(centrum)]
    if (sum(y[[v]] == 1) < MIN_EV || uniqueN(y[[expo]]) < 2) return(NULL)
    m <- fitg(v, c(expo, adj, COVS), y, TRUE); r <- coef1(m, y, expo, TRUE)
    b <- coef(m)[expo]; data.table(`n zonder dit centrum` = nrow(y), Events = sum(y[[v]] == 1), `OR (95% BI)` = r$est, p = r$p, df = r$df, b = b) }))
  if (!nrow(R)) return(NULL)
  R <- R[order(b)]; R[, Weglating := paste0("weglating ", seq_len(.N), " (gesorteerd op OR)")]
  S <- data.table(`Aantal weglatingen` = nrow(R), `OR bereik` = sprintf("%.2f-%.2f", exp(min(R$b, na.rm = TRUE)), exp(max(R$b, na.rm = TRUE))),
                  `OR > 1 in` = sprintf("%d/%d", sum(R$b > 0, na.rm = TRUE), nrow(R)),
                  `p < 0.05 in` = sprintf("%d/%d", sum(suppressWarnings(as.numeric(sub("<", "", R$p))) < .05, na.rm = TRUE), nrow(R)))
  list(sum = S, all = R[, .(Weglating, `n zonder dit centrum`, Events, `OR (95% BI)`, p, df)]) }
four_expo <- function(v, x, expo, adj) rbindlist(lapply(FOUR, function(k) { m <- fitg(v, c(expo, adj, COVS), x, k$fe); r <- coef1(m, x, expo, k$cr2)
  data.table(Analyse = k$lab, `OR (95% BI)` = r$est, p = r$p, `df (Satterthwaite)` = r$df) }))

# ---- 4. overlap weighting ------------------------------------------------------------------------------------
ow_block <- function(v, xb) { x <- xb[!is.na(get(v)) & !is.na(w)]; x[, centrum := droplevels(centrum)]
  if (sum(x[[v]] == 1) < MIN_EV) return(NULL)
  rbindlist(list({ m <- fitg(v, "deep", x, FALSE, x$w); r <- coef1(m, x, "deep", TRUE); data.table(Model = "Overlap weighting, alleen diep in uitkomstmodel (CR2)", `OR (95% BI)` = r$est, p = r$p, df = r$df) },
                 { m <- fitg(v, c("deep", COVS), x, TRUE, x$w); r <- coef1(m, x, "deep", TRUE); data.table(Model = "Overlap weighting + covariaten + centrum vast (CR2)", `OR (95% BI)` = r$est, p = r$p, df = r$df) })) }

# ---- 5. model comparison -------------------------------------------------------------------------------------
EXPOS <- list(deep = list(lab = "Diepe hypothermie (<=20 C), alle patienten (+ stilstand ja/nee)", adj = "arrest", sc = 1, unit = 1),
              cold2 = list(lab = "Nadirtemperatuur, per 2 C kouder, alle patienten (+ stilstand ja/nee)", adj = "arrest", sc = 1, unit = 1),
              ca10 = list(lab = "Duur stilstand, per 10 min, stilstand-patienten (+ temperatuur)", adj = "cold2", sc = 1, unit = 1))
models_block <- function(v, x, e) {
  x <- x[complete.cases(x[, c(v, e, EXPOS[[e]]$adj, COVS), with = FALSE])]; x[, centrum := droplevels(centrum)]
  if (sum(x[[v]] == 1) < MIN_EV || uniqueN(x[[e]]) < 2) return(NULL)
  adj <- EXPOS[[e]]$adj; out <- list()
  for (k in FOUR) { m <- fitg(v, c(e, adj, COVS), x, k$fe); r <- coef1(m, x, e, k$cr2)
    out[[length(out) + 1]] <- data.table(Model = k$lab, Schatting = "binnen + tussen samen" , `OR (95% BI)` = r$est, p = r$p, `df (Satterthwaite)` = r$df) }
  if (!any(grepl("Centrum vast", sapply(out, `[[`, "Model")))) NULL
  ri <- tryCatch(suppressWarnings(suppressMessages(glmer(as.formula(paste(v, "~", paste(c(e, adj, COVS), collapse = " + "), "+ (1|centrum)")), x, binomial,
                 control = glmerControl(optimizer = "bobyqa")))), error = function(e) NULL)
  if (!is.null(ri)) { s <- summary(ri)$coefficients; b <- s[e, 1]; se <- s[e, 2]
    out <- append(out, list(data.table(Model = "Random intercept (conventioneel)", Schatting = "mix binnen/tussen", `OR (95% BI)` = fmt(b, b - 1.96 * se, b + 1.96 * se), p = fp(2 * pnorm(-abs(b / se))), `df (Satterthwaite)` = "-")), after = 2) }
  x[, `:=`(xb = mean(get(e))), by = centrum]; x[, xw := get(e) - xb]
  wb <- tryCatch(suppressWarnings(suppressMessages(glmer(as.formula(paste(v, "~ xw + xb +", paste(c(adj, COVS), collapse = " + "), "+ (1|centrum)")), x, binomial,
                 control = glmerControl(optimizer = "bobyqa")))), error = function(e) NULL)
  if (!is.null(wb)) { s <- summary(wb)$coefficients
    for (tt in c("xw", "xb")) { b <- s[tt, 1]; se <- s[tt, 2]
      out[[length(out) + 1]] <- data.table(Model = "Within-between random effects", Schatting = if (tt == "xw") "binnen centrum" else "tussen centra (centrumgemiddelde)",
                                           `OR (95% BI)` = fmt(b, b - 1.96 * se, b + 1.96 * se), p = fp(2 * pnorm(-abs(b / se))), `df (Satterthwaite)` = "-") } }
  ag <- x[, .(ev = sum(get(v) == 1), n = .N, xe = mean(get(e)), es = mean(logit_es2)), by = centrum]
  am <- tryCatch(suppressWarnings(glm(cbind(ev, n - ev) ~ xe + es, quasibinomial, ag)), error = function(e) NULL)
  if (!is.null(am) && nrow(ag) >= 5) { s <- summary(am)$coefficients; b <- s["xe", 1]; se <- s["xe", 2]; q <- qt(.975, am$df.residual)
    out[[length(out) + 1]] <- data.table(Model = sprintf("Geaggregeerd per centrum (%d centra; quasibinomiaal, + gem. EuroSCORE)", nrow(ag)),
      Schatting = if (e == "deep") "per 100%-punt diep (beleid)" else "per eenheid centrumgemiddelde (beleid)", `OR (95% BI)` = fmt(b, b - q * se, b + q * se), p = fp(s["xe", 4]), `df (Satterthwaite)` = "-") }
  cbind(n = nrow(x), Events = sum(x[[v]] == 1), rbindlist(out)) }

# ---- 6. cross-level interaction -----------------------------------------------------------------------------
crosslevel <- function(v, x) {
  x <- x[complete.cases(x[, c(v, "deep", "arrest", COVS), with = FALSE])]; x[, centrum := droplevels(centrum)]
  x[, `:=`(nce = .N, sde = sum(deep)), by = .(centrum, era)]; x <- x[nce >= 10]
  x[, pdeep := 100 * (sde - deep) / (nce - 1)]                       # share of deep hypothermia in the same centre and period, patient itself left out
  if (sum(x[[v]] == 1) < 20 || uniqueN(x$centrum) < 8 || sd(x$pdeep) == 0) return(list(note = "niet uitgevoerd: onvoldoende centra, events of variatie"))
  cp <- unique(x[, .(centrum, era, p = 100 * sde / nce)]); qs <- quantile(cp$p, c(.10, .50, .90)); x[, pd10 := (pdeep - qs[2]) / 10]
  res <- list(); eff <- list()
  for (k in list(list(lab = "Random intercept", fe = FALSE), list(lab = "Centrum vast + CR2", fe = TRUE))) {
    if (k$fe) { m <- fitg(v, c("deep * pd10", "arrest", COVS), x, TRUE); V <- vc(m, x, TRUE); if (is.null(V)) next; r <- coef1(m, x, "deep:pd10", TRUE); df <- nlevels(x$centrum) - 1
      for (j in 1:3) { l <- lincomb(m, V, c(deep = 1, `deep:pd10` = unname(qs[j] - qs[2]) / 10), df); eff[[length(eff) + 1]] <- data.table(Model = k$lab, Centrumgebruik = c("zelden (P10)", "regelmatig (mediaan)", "routinematig (P90)")[j],
        `% diep in centrum-periode` = sprintf("%.0f%%", qs[j]), `OR diep vs niet-diep (95% BI)` = l[1], p = l[2]) }
    } else { m <- tryCatch(suppressWarnings(suppressMessages(glmer(as.formula(paste(v, "~ deep * pd10 + arrest +", paste(COVS, collapse = " + "), "+ (1|centrum)")), x, binomial,
               control = glmerControl(optimizer = "bobyqa")))), error = function(e) NULL); if (is.null(m)) next
      s <- summary(m)$coefficients; b <- s["deep:pd10", 1]; se <- s["deep:pd10", 2]; r <- list(est = fmt(b, b - 1.96 * se, b + 1.96 * se), p = fp(2 * pnorm(-abs(b / se))), df = "-")
      V <- as.matrix(vcov(m)); bb <- fixef(m)
      for (j in 1:3) { w <- setNames(numeric(length(bb)), names(bb)); w["deep"] <- 1; w["deep:pd10"] <- unname(qs[j] - qs[2]) / 10; e <- sum(w * bb); se2 <- sqrt(as.numeric(t(w) %*% V %*% w))
        eff[[length(eff) + 1]] <- data.table(Model = k$lab, Centrumgebruik = c("zelden (P10)", "regelmatig (mediaan)", "routinematig (P90)")[j], `% diep in centrum-periode` = sprintf("%.0f%%", qs[j]),
          `OR diep vs niet-diep (95% BI)` = fmt(e, e - 1.96 * se2, e + 1.96 * se2), p = fp(2 * pnorm(-abs(e / se2)))) } }
    res[[length(res) + 1]] <- data.table(Model = k$lab, `Interactie OR (diep x per 10%-punt meer diep in centrum)` = r$est, p = r$p, `df (Satterthwaite)` = r$df) }
  list(int = rbindlist(res), eff = rbindlist(eff), n = sprintf("%d patienten, %d events, %d centra, %d centrum-perioden", nrow(x), sum(x[[v]] == 1), uniqueN(x$centrum), nrow(cp))) }

# ---- run -------------------------------------------------------------------------------------------------------
out <- c(sprintf("ARTIKEL 3a: AANVULLENDE ANALYSES NA REVIEW (NON-ACUUT, D1) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "Correctie: leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie. HOOFD = centrum vast + CR2. Complete case. Centra worden nergens geidentificeerd.",
  "Betrouwbaarheidsintervallen en p-waarden bij CR2: t-verdeling met Satterthwaite-vrijheidsgraden (losse coefficient) of (aantal centra - 1) (lineaire combinaties).", "")
POPS <- list(list(lab = "ZONDER GELIJKTIJDIGE CABG/MITRALIS/TRICUSPIDALIS/PULMONALIS", iso = TRUE), list(lab = "MET GELIJKTIJDIGE CHIRURGIE (ALLE BOOGOPERATIES)", iso = FALSE))
for (pp in POPS) for (P0 in P0S) {
  MAIN <- pp$iso && P0 == P0S[1]
  lab <- sprintf("NON-ACUTE | %s | %d-%d", pp$lab, P0, P1); tag <- paste0(if (pp$iso) "zonder" else "met", "_", P0); log_msg(lab)
  xall <- d0[year >= P0 & year <= P1 & (iso == TRUE | !pp$iso)]
  out <- c(out, sprintf("######################## %s: %d patienten ########################", lab, nrow(xall)), "")
  # 0
  cc0 <- cc_table(xall); write_out(cc0$tab, SUB, paste0("complete_case_", tag))
  out <- c(out, "0. COMPLETE CASE: GEINCLUDEERDE VERSUS UITGESLOTEN PATIENTEN (inclusie: covariaten, temperatuur en stilstand ja/nee bekend; duur alleen vereist in de analyses met duur: 1, 2 en 5-duur)", pr(cc0$tab), "",
           "0b. ONTBREKENDE WAARDEN PER VARIABELE", pr(cc0$miss), "")
  xg <- xall[complete.cases(xall[, c(COVS, "centrum", "temp_min", "arrest"), with = FALSE])]; xg[, centrum := droplevels(centrum)]   # duration required only where it is used
  xa <- xg[arrest == 1]; xa[, centrum := droplevels(centrum)]
  # 3 (overlap of strategies) - deep versus moderate, arrest patients
  xdm <- xa[temp_min <= 28]; xdm[, centrum := droplevels(centrum)]
  CO <- centre_overlap(xdm); BL <- balance(xdm)
  PC <- per_centre(xg); write_out(PC, SUB, paste0("per_centrum_", tag))
  out <- c(out, "3. PER CENTRUM (anoniem, willekeurige volgorde; alleen voor het supplement): patienten, % diepe hypothermie, mediane nadirtemperatuur", pr(PC), "")
  out <- c(out, "3a. OVERLAP VAN STRATEGIEEN PER CENTRUM (stilstand-patienten, diep <=20 C versus matig 20.1-28 C; centra niet geidentificeerd)", pr(CO$tab), pr(CO$era), "",
           "3b. VERGELIJKBAARHEID DIEP VERSUS MATIG: gemiddelden en gestandaardiseerde verschillen (SMD; propensity model met covariaten en centrum)", pr(BL$bal), "",
           "3c. OVERLAP VAN DE PROPENSITY SCORE", pr(BL$ov), "")
  MAPS <- list(); LINES <- list()
  for (v in names(OUTS)) {
    xv <- odat(xg, v); if (sum(xv[[v]] == 1) < MIN_EV) { out <- c(out, sprintf("== %s: minder dan %d events ==", OUTS[[v]], MIN_EV), ""); next }
    xav <- xv[arrest == 1]; xav[, centrum := droplevels(centrum)]
    xad <- xav[!is.na(cadur)]; xad[, centrum := droplevels(centrum)]   # arrest with registered duration: only for analyses that use duration
    out <- c(out, sprintf("==== %s: %d patienten (%d met stilstand, waarvan %d met geregistreerde duur), %d events (%d bij stilstand, %d bij stilstand met duur) ====", OUTS[[v]], nrow(xv), nrow(xav), nrow(xad), sum(xv[[v]] == 1), sum(xav[[v]] == 1), sum(xad[[v]] == 1)), "")
    # 1. interaction
    if (sum(xad[[v]] == 1) >= MIN_EV) {
      IB <- tryCatch(interaction_block(v, xad), error = function(e) NULL)
      if (!is.null(IB)) { if (v %in% KEY) { MAPS[[OUTS[[v]]]] <- IB$map; LINES[[OUTS[[v]]]] <- IB$lines; if (!is.null(IB$lines)) write_out(cbind(Uitkomst = OUTS[[v]], IB$lines), SUB, paste0("risico_temperatuur_per_duur_", v, "_", tag)) }
        out <- c(out, "1a. INTERACTIE NADIRTEMPERATUUR x DUUR STILSTAND (alleen stilstand; lineair; temperatuur gecentreerd op 24 C, duur op 40 min)", pr(IB$int), "",
                 "1b. EFFECT VAN DUUR PER TEMPERATUUR EN VAN TEMPERATUUR PER DUUR", pr(IB$eff), "", IB$flex, "")
        if (v %in% KEY && !is.null(IB$grid)) out <- c(out, sprintf("1c. GECORRIGEERD ABSOLUUT RISICO (gestandaardiseerd; uitgebreid model indien mogelijk, zie kolom Model); alleen waar >= %d patienten binnen +-2 C en +-10 min", MIN_CELL), pr(IB$grid), "")
        if (!is.null(IB$grid)) write_out(cbind(Uitkomst = OUTS[[v]], IB$grid), SUB, paste0("risicotabel_", v, "_", tag)) } }
    # 2. temperature curves, arrest patients only
    if (sum(xad[[v]] == 1) >= MIN_EV) {
      CB <- tryCatch(curve_block(v, xad, boot = MAIN && v %in% KEY), error = function(e) NULL)
      if (!is.null(CB)) {
        if (!is.null(CB$risk) && length(CB$risk)) write_out(cbind(Uitkomst = OUTS[[v]], CB$risk[, .(x, `Risico % (95% BI)`)]), SUB, paste0("risico_temperatuur_stilstand_", v, "_", tag))
        out <- c(out, "2a. AANTALLEN PER TEMPERATUURGEBIED (alleen stilstand)", pr(bands(v, copy(xad))), "",
                 "2b. TEMPERATUURCURVE ALLEEN BIJ STILSTAND (+ duur stilstand): p voor verband en niet-lineariteit", pr(CB$p), "",
                 "2c. ODDS RATIO PER GRAAD (alleen stilstand; elke graad in CSV)", if (is.null(CB$orw)) "-" else pr(CB$orw), "",
                 sprintf("2d. GESTANDAARDISEERD RISICO PER GRAAD (HOOFD); laagste risico bij %s C", CB$min), if (is.null(CB$risk) || !length(CB$risk)) "-" else pr(CB$risk[, .(x, `Risico % (95% BI)`)]), "",
                 "2e. GEVOELIGHEID VOOR AANTAL EN POSITIE VAN DE KNOPEN (centrum vast + CR2)", pr(CB$knots), "")
        if (!is.null(CB$boot)) out <- c(out, sprintf("2f. BOOTSTRAP VAN DE LOCATIE VAN HET MINIMUM (%d herhalingen)", NBOOT), pr(CB$boot), "")
        tl <- xad[, .(n = .N, Events = sum(get(v) == 1), Centra = uniqueN(centrum)), by = .(`Temperatuur (C, afgerond)` = round(temp_min))][order(`Temperatuur (C, afgerond)`)]
        out <- c(out, "2g. AANTALLEN PER GRAAD AAN DE UITEINDEN VAN DE CURVE (alle graden; curve getoond tussen P2.5 en P97.5)", pr(tl), "") }
      if (length(EXTRA)) { xe <- xad[complete.cases(xad[, EXTRA, with = FALSE])]; xe[, centrum := droplevels(centrum)]
        CE <- if (sum(xe[[v]] == 1) >= MIN_EV) tryCatch(curve_block(v, xe, boot = FALSE, extra = EXTRA), error = function(e) NULL) else NULL
        if (!is.null(CE)) out <- c(out, sprintf("2h. TEMPERATUURCURVE ALLEEN BIJ STILSTAND, UITGEBREIDE CORRECTIE: + %s (%d patienten, %d events)", EXTRA_LAB, nrow(xe), sum(xe[[v]] == 1)),
                                   pr(CE$p), if (is.null(CE$orw)) "-" else pr(CE$orw), sprintf("Laagste risico bij %s C. Knopen:", CE$min), pr(CE$knots), "") } }
    # 3d-3f. deep versus moderate (arrest patients) and deep (all patients): restricted centres, leave-one-centre-out
    xdv <- xav[temp_min <= 28]; xdv[, centrum := droplevels(centrum)]
    if (sum(xdv[[v]] == 1) >= MIN_EV && uniqueN(xdv$deep) == 2) {
      xr <- xdv[centrum %in% CO$both]; xr[, centrum := droplevels(centrum)]
      out <- c(out, "3d. DIEP VERSUS MATIG BIJ STILSTAND (zonder duur in het model: totaal effect)", pr(four_expo(v, xdv, "deep", NULL)), "",
               sprintf("3e. IDEM, ALLEEN CENTRA MET >=5 DIEP EN >=5 MATIG (%d centra, %d patienten, %d events)", uniqueN(xr$centrum), nrow(xr), sum(xr[[v]] == 1)),
               if (sum(xr[[v]] == 1) >= MIN_EV && uniqueN(xr$centrum) >= 3) pr(four_expo(v, xr, "deep", NULL)) else "-", "")
      if (v %in% KEY) { L1 <- loco(v, xdv, "deep", NULL); L2 <- loco(v, xv, "deep", "arrest")
        if (!is.null(L1)) out <- c(out, "3f. LEAVE-ONE-CENTRE-OUT: DIEP VERSUS MATIG BIJ STILSTAND (HOOFD)", pr(L1$sum), pr(L1$all), "")
        if (!is.null(L2)) out <- c(out, "3g. LEAVE-ONE-CENTRE-OUT: DIEPE HYPOTHERMIE, ALLE PATIENTEN (+ stilstand ja/nee; HOOFD)", pr(L2$sum), pr(L2$all), "") }
      # 4. overlap weighting
      OW <- tryCatch(ow_block(v, BL$x), error = function(e) NULL)
      if (!is.null(OW)) out <- c(out, "4. PROPENSITY SCORE OVERLAP WEIGHTING, DIEP VERSUS MATIG BIJ STILSTAND (gevoeligheidsanalyse)", pr(OW), "") }
    # 5. model comparison
    for (e in names(EXPOS)) { xe <- if (e == "ca10") xad else xv
      MB <- tryCatch(models_block(v, xe, e), error = function(e) NULL)
      if (!is.null(MB)) { out <- c(out, sprintf("5. MODELVERGELIJKING: %s", EXPOS[[e]]$lab),
          "   Within-between: logit P(Y=1) = b0 + bW*(x_ij - xbar_j) + bB*xbar_j + covariaten + u_j, u_j ~ N(0, s2); xbar_j = centrumgemiddelde van x in dezelfde analysepopulatie.",
          "   bW = binnen-centrumassociatie (vergelijk met centrum vast); bB = tussen-centrumassociatie (supplement). Random intercept: glmer, Laplace, bobyqa.", pr(MB), ""); write_out(cbind(Uitkomst = OUTS[[v]], Blootstelling = EXPOS[[e]]$lab, MB), SUB, paste0("modellen_", e, "_", v, "_", tag)) } }
    # 6. cross-level interaction
    CL <- tryCatch(crosslevel(v, xv), error = function(e) list(note = "niet uitgevoerd (fout)"))
    out <- c(out, "6. CROSS-LEVEL INTERACTIE (exploratief): DIEPE HYPOTHERMIE x HOE ROUTINEMATIG HET CENTRUM (per periode) DIEP KOELT", if (!is.null(CL$note)) CL$note else c(CL$n, pr(CL$int), pr(CL$eff)), "")
  }
  plot_lines(LINES, file.path(out_dir(SUB), paste0("figuur_risico_temperatuur_per_duur_", tag, ".png")), paste(lab, "- gecorrigeerd risico (%) met 95% BI, bij stilstand"))
  plot_maps(MAPS, file.path(out_dir(SUB), paste0("figuur_risicokaart_temperatuur_duur_", tag, ".png")), paste(lab, "- gecorrigeerd risico (%) bij stilstand; wit = onvoldoende ondersteuning"))
}
out <- c(out, sprintf("Figuren (PNG) en tabellen (CSV) in: %s", normalizePath(out_dir(SUB))),
         sprintf("Bootstrap minimum: %d herhalingen (hoofdanalyse, %s). Eenjaarssterfte t/m operatiejaar %d. Complete case. Exploratief.", NBOOT, paste(OUTS[KEY], collapse = " en "), D1Y_LAST))
f_out <- file.path(out_dir(SUB), "overzicht_artikel3a_reviewer.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
cat("\nBEIDE DELEN KLAAR.\n  Deel 1 (controle):", normalizePath(f_out_controle), "\n  Deel 2 (aanvullende analyses):", normalizePath(f_out), "\n")
if (interactive()) { try(file.show(f_out_controle), silent = TRUE); try(file.show(f_out), silent = TRUE) }
