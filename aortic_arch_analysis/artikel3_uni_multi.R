# =============================================================================
# artikel3_uni_multi.R  (standalone; run after run_all.R)   Paper 3.
# Perfusion strategy and outcome after open aortic arch surgery: univariable and
# multivariable logistic regression, acute and non-acute (D1) separately.
# Population: arch operations without concomitant CABG or mitral, tricuspid or pulmonary
# valve surgery; MAIN 2013-2024, SENSITIVITY 2018-2024; patients with a recorded nadir
# temperature and arrest information (complete case).
# Candidate variables: nadir temperature (per 2 C colder), circulatory arrest (yes/no),
# duration of circulatory arrest (per 10 min; 0 without arrest), age (per 10 years), female
# sex, EuroSCORE II (logit), previous cardiac surgery (redo), centre.
# Outcomes: in-hospital, 30-day and one-year mortality (one-year: operations to
# CONFIG$d1y_last_year), renal failure, stroke with deficit, gastrointestinal complication;
# and re-intervention for bleeding/tamponade (reinterv_30d = 10, any approach) if present.
# Per outcome, all models in the same patients:
#   1. Univariable: each variable alone (centre: likelihood-ratio test over all centres).
#   2. Multivariable A: all variables except centre.
#   3. Multivariable B: only the variables with univariable p < .05 (the three perfusion
#      variables are always kept).
#   Sensitivity S1: model A + centre (fixed effect).
#   Sensitivity S2: model A with cluster-robust (CR2) standard errors by centre.
#   Sensitivity S3: model A with deep hypothermia (<=20 C) instead of temperature per 2 C.
# Main inference: model-based standard errors (no correction for centre).
# Output: results/complete_case/paper3_uni_multi/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper3_uni_multi"; options(width = 230)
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
rc <- grep("^reinterv_30d$", names(ta), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(ta[[rc]]))); v[v %in% -1] <- NA; ta[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen",
          stroke_def = "Beroerte met restverschijnselen", gi = "Gastro-intestinale complicatie")
if ("rethor" %in% names(ta)) OUTS <- c(OUTS, rethor = "Reinterventie voor bloeding/tamponade")
PERF <- c("cold2", "arrest", "dur10")
VARS <- c(cold2 = "Nadirtemperatuur, per 2 C kouder", arrest = "Circulatiestilstand (ja)", dur10 = "Duur stilstand, per 10 min (0 zonder stilstand)", age10 = "Leeftijd, per 10 jaar", female = "Vrouw", logit_es2 = "EuroSCORE II (logit, per eenheid)",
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
    x <- x[complete.cases(x[, c(names(VARS), "deep", "centrum"), with = FALSE])]; x[, centrum := droplevels(centrum)]
    ev <- sum(x[[v]] == 1)
    out <- c(out, sprintf("==== %s: %d patienten, %d events (%.1f%%) ====", OUTS[[v]], nrow(x), ev, 100 * ev / nrow(x)))
    if (ev < 10) { out <- c(out, "Minder dan 10 events: geen modellen.", ""); next }
    # univariable
    U <- rbindlist(lapply(names(VARS), function(t) cbind(Variabele = VARS[[t]], coefs(fitg(v, t, x), t)[, .(`OR univariabel (95% BI)` = est, `p univariabel` = p)])))
    m0 <- fitg(v, "1", x); mc <- fitg(v, "centrum", x)
    pc <- tryCatch(anova(m0, mc, test = "LRT")$`Pr(>Chi)`[2], error = function(e) NA_real_)
    U <- rbind(U, data.table(Variabele = sprintf("Centrum (%d centra; LR-toets)", nlevels(x$centrum)), `OR univariabel (95% BI)` = "-", `p univariabel` = fp(pc)))
    pu <- sapply(names(VARS), function(t) { s <- summary(fitg(v, t, x))$coefficients; if (t %in% rownames(s)) s[t, 4] else NA_real_ })
    # multivariable A, B, S1, S2
    tA <- names(VARS); mA <- fitg(v, tA, x)
    tB <- unique(c(PERF, names(VARS)[!is.na(pu) & pu < .05])); mB <- fitg(v, tB, x)
    mS1 <- fitg(v, c(tA, "centrum"), x)
    tD <- c("deep", setdiff(tA, "cold2")); S3 <- coefs(fitg(v, tD, x), "deep")
    A <- coefs(mA, tA); B <- coefs(mB, tB); S1 <- coefs(mS1, tA); S2 <- coefs(mA, tA, robust = TRUE, x = x)
    M <- data.table(Variabele = VARS[tA], term = tA)
    M <- merge(M, A[, .(term, `A: alle variabelen` = est, `p A` = p)], by = "term", all.x = TRUE, sort = FALSE)
    M <- merge(M, B[, .(term, `B: significant univariabel` = est, `p B` = p)], by = "term", all.x = TRUE, sort = FALSE)
    M <- merge(M, S1[, .(term, `S1: A + centrum` = est, `p S1` = p)], by = "term", all.x = TRUE, sort = FALSE)
    M <- merge(M, S2[, .(term, `S2: A met CR2` = est, `p S2` = p)], by = "term", all.x = TRUE, sort = FALSE)
    M <- M[match(tA, term)][, term := NULL]
    M <- rbind(M, data.table(Variabele = "S3: diepe hypothermie (<=20 C) i.p.v. per 2 C", `A: alle variabelen` = if (nrow(S3)) S3$est else "-", `p A` = if (nrow(S3)) S3$p else "-"), fill = TRUE)
    for (cl in names(M)) M[is.na(get(cl)), (cl) := "-"]
    out <- c(out, "Univariabel", pr(U), "", "Multivariabel (OR, 95% BI)", pr(M),
      sprintf("Model B bevat: %s. Events per variabele in model A: %.1f.", paste(VARS[tB], collapse = ", "), ev / length(tA)), "")
    tag <- gsub("[^A-Za-z0-9]+", "_", label)
    write_out(cbind(Populatie = label, Uitkomst = OUTS[[v]], U), SUB, paste0("univariabel_", v, "_", tag))
    write_out(cbind(Populatie = label, Uitkomst = OUTS[[v]], M), SUB, paste0("multivariabel_", v, "_", tag))
  }
  out
}
out <- c(sprintf("ARTIKEL 3: PERFUSIESTRATEGIE EN UITKOMST, UNIVARIABELE EN MULTIVARIABELE ANALYSE (D1, zonder gelijktijdige CABG/mitralis/tricuspidalis/pulmonalis) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
         "Hoofdinferentie: modelgebaseerde standaardfouten zonder correctie voor centrum. S1: plus centrum als vast effect. S2: model A met CR2 per centrum. S3: model A met diepe hypothermie in plaats van temperatuur per 2 C.", "")
P1 <- max(CONFIG$study_years)
for (P0 in c(min(CONFIG$study_years), 2018L)) for (g in group_labels("D1"))
  out <- c(out, run_pop(ta[grp == g & year >= P0 & year <= P1], sprintf("%s %s %d-%d", if (P0 == min(CONFIG$study_years)) "HOOFDANALYSE" else "SENSITIVITEITSANALYSE", toupper(g), P0, P1)))
out <- c(out, sprintf("Complete case per uitkomst; alle modellen per uitkomst in dezelfde patienten. Eenjaarssterfte t/m operatiejaar %d.", D1Y_LAST))
f_out <- file.path(out_dir(SUB), "overzicht_artikel3_uni_multi.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
