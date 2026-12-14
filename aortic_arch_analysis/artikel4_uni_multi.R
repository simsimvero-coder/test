# =============================================================================
# artikel4_uni_multi.R  (standalone; run after run_all.R)   Paper 4.
# Selective cerebral perfusion (SCP) in acute type A aortic dissection, 2018-2021:
# univariable and multivariable logistic regression.
# Population: arch operations in the acute group (D1) with an acute dissection code and SCP
# recorded, without concomitant CABG or mitral, tricuspid or pulmonary valve surgery
# (sensitivity: all arch operations). Exposure: antegrade SCP versus no SCP.
# Candidate variables: SCP, age (per 10 years), female sex, EuroSCORE II (logit), previous
# cardiac surgery (redo), centre.
# Outcomes: in-hospital, 30-day and one-year mortality (one-year: operations to
# CONFIG$d1y_last_year), renal failure, stroke with deficit, gastrointestinal complication.
# Per outcome, all models in the same patients (complete data for outcome and covariates):
#   1. Univariable: each variable alone (centre: likelihood-ratio test over all centres).
#   2. Multivariable A: SCP + age + sex + EuroSCORE II + redo (all variables except centre).
#   3. Multivariable B: SCP + only the variables with univariable p < .05 (SCP always kept).
#   Sensitivity S1: model A + centre (fixed effect).
#   Sensitivity S2: model A with cluster-robust (CR2) standard errors by centre.
# Main inference: model-based standard errors (no correction for centre).
# Output: results/complete_case/paper4_uni_multi/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper4_uni_multi"; options(width = 230)
log_msg("Start artikel4_uni_multi")
d0 <- copy(analysis_datasets()[[1]])
need <- c("seg_ad", "sacp_group", "year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "d1y", "renal", "stroke_def", "gi")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel4_uni_multi: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(grp = group_of(d0, "D1"), iso = !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
ta <- d0[grp == "Acute" & seg_ad %in% TRUE & sacp_group %in% c("Antegrade", "None")]
if (nrow(ta) < 50) stop("artikel4_uni_multi: fewer than 50 operations with SCP recorded. Nothing was written.")
ta[, `:=`(scp = as.integer(sacp_group == "Antegrade"), age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs),
          centrum = factor(as.character(centrum)))]
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen",
          stroke_def = "Beroerte met restverschijnselen", gi = "Gastro-intestinale complicatie")
VARS <- c(scp = "Antegrade SCP (vs geen)", age10 = "Leeftijd, per 10 jaar", female = "Vrouw", logit_es2 = "EuroSCORE II (logit, per eenheid)",
          redo = "Eerdere hartchirurgie (redo)")
D1Y_LAST <- CONFIG$d1y_last_year
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
orci <- function(b, se) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))
fitg <- function(y, terms, x) suppressWarnings(glm(as.formula(paste(y, "~", paste(terms, collapse = " + "))), binomial, x))
coefs <- function(m, terms, robust = FALSE, x = NULL) {
  if (robust) { r <- tryCatch(clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"), error = function(e) NULL)
    if (is.null(r)) return(data.table(term = terms, est = "-", p = "-"))
    r <- r[r$Coef %in% terms, ]; tq <- qt(.975, r$df_Satt)
    return(data.table(term = r$Coef, est = sprintf("%.2f (%.2f-%.2f)", exp(r$beta), exp(r$beta - tq * r$SE), exp(r$beta + tq * r$SE)), p = fp(r$p_Satt))) }
  s <- summary(m)$coefficients; s <- s[rownames(s) %in% terms, , drop = FALSE]
  data.table(term = rownames(s), est = orci(s[, 1], s[, 2]), p = fp(s[, 4])) }
pr <- function(x) capture.output(print(x, nrows = 1000, row.names = FALSE, justify = "left"))

run_pop <- function(x0, label) {
  out <- c(sprintf("######## %s: %d patienten, %d centra, %s ########", label, nrow(x0), uniqueN(x0$centrum), paste(range(x0$year), collapse = "-")), "")
  for (v in names(OUTS)) {
    x <- x0[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]
    x <- x[complete.cases(x[, c(names(VARS), "centrum"), with = FALSE])]; x[, centrum := droplevels(centrum)]
    ev <- sum(x[[v]] == 1)
    out <- c(out, sprintf("==== %s: %d patienten, %d events (antegrade SCP %s; geen SCP %s) ====", OUTS[[v]], nrow(x), ev,
                          sprintf("%d/%d (%.1f%%)", sum(x[scp == 1][[v]] == 1), sum(x$scp == 1), 100 * mean(x[scp == 1][[v]] == 1)),
                          sprintf("%d/%d (%.1f%%)", sum(x[scp == 0][[v]] == 1), sum(x$scp == 0), 100 * mean(x[scp == 0][[v]] == 1))))
    if (ev < 10) { out <- c(out, "Minder dan 10 events: geen modellen.", ""); next }
    # univariable
    U <- rbindlist(lapply(names(VARS), function(t) cbind(Variabele = VARS[[t]], coefs(fitg(v, t, x), t)[, .(`OR univariabel (95% BI)` = est, `p univariabel` = p)])))
    m0 <- fitg(v, "1", x); mc <- fitg(v, "centrum", x)
    pc <- tryCatch(anova(m0, mc, test = "LRT")$`Pr(>Chi)`[2], error = function(e) NA_real_)
    U <- rbind(U, data.table(Variabele = sprintf("Centrum (%d centra; LR-toets)", nlevels(x$centrum)), `OR univariabel (95% BI)` = "-", `p univariabel` = fp(pc)))
    pu <- sapply(names(VARS), function(t) { s <- summary(fitg(v, t, x))$coefficients; if (t %in% rownames(s)) s[t, 4] else NA_real_ })
    # multivariable A, B, S1, S2
    tA <- names(VARS); mA <- fitg(v, tA, x)
    tB <- unique(c("scp", names(VARS)[!is.na(pu) & pu < .05])); mB <- fitg(v, tB, x)
    mS1 <- fitg(v, c(tA, "centrum"), x)
    A <- coefs(mA, tA); B <- coefs(mB, tB); S1 <- coefs(mS1, tA); S2 <- coefs(mA, tA, robust = TRUE, x = x)
    M <- data.table(Variabele = VARS[tA], term = tA)
    M <- merge(M, A[, .(term, `A: alle variabelen` = est, `p A` = p)], by = "term", all.x = TRUE, sort = FALSE)
    M <- merge(M, B[, .(term, `B: significant univariabel` = est, `p B` = p)], by = "term", all.x = TRUE, sort = FALSE)
    M <- merge(M, S1[, .(term, `S1: A + centrum` = est, `p S1` = p)], by = "term", all.x = TRUE, sort = FALSE)
    M <- merge(M, S2[, .(term, `S2: A met CR2` = est, `p S2` = p)], by = "term", all.x = TRUE, sort = FALSE)
    M <- M[match(tA, term)][, term := NULL]
    for (cl in names(M)) M[is.na(get(cl)), (cl) := "-"]
    out <- c(out, "Univariabel", pr(U), "", "Multivariabel (OR, 95% BI)", pr(M),
      sprintf("Model B bevat: %s. Events per variabele in model A: %.1f.", paste(VARS[tB], collapse = ", "), ev / length(tA)), "")
    write_out(cbind(Populatie = label, Uitkomst = OUTS[[v]], U), SUB, paste0("univariabel_", v, "_", if (grepl("^HOOFD", label)) "hoofd" else "sens"))
    write_out(cbind(Populatie = label, Uitkomst = OUTS[[v]], M), SUB, paste0("multivariabel_", v, "_", if (grepl("^HOOFD", label)) "hoofd" else "sens"))
  }
  out
}
out <- c(sprintf("ARTIKEL 4: SCP BIJ ACUTE TYPE A-DISSECTIE, UNIVARIABELE EN MULTIVARIABELE ANALYSE - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
         "Hoofdinferentie: modelgebaseerde standaardfouten zonder correctie voor centrum. S1: plus centrum als vast effect. S2: model A met CR2 per centrum.", "")
out <- c(out, run_pop(ta[iso == TRUE], "HOOFDANALYSE, ZONDER GELIJKTIJDIGE CABG/MITRALIS/TRICUSPIDALIS/PULMONALIS"))
out <- c(out, run_pop(ta, "SENSITIVITEITSANALYSE, ALLE BOOGOPERATIES"))
out <- c(out, sprintf("Complete case per uitkomst; alle modellen per uitkomst in dezelfde patienten. Eenjaarssterfte t/m operatiejaar %d.", D1Y_LAST))
f_out <- file.path(out_dir(SUB), "overzicht_artikel4_uni_multi.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
