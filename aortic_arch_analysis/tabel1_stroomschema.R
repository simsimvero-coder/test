# =============================================================================
# tabel1_stroomschema.R  (standalone; run after run_all.R)   Papers 2 and 3.
# Flow of patients and baseline table for the cohort of isolated arch operations
# (without concomitant CABG or mitral, tricuspid or pulmonary valve surgery), groups D1.
#   1. Flow: study cohort -> classifiable as acute / non-acute -> isolated arch operations,
#      for 2013-2024 and 2018-2024, with the number left out per reason.
#   2. Table 1: patient, operative and perfusion characteristics and crude outcomes,
#      acute versus non-acute, per period, with P values (Wilcoxon / chi-square) and the
#      number of missing values per variable.
# (The steps before the study cohort - records in the extract, exclusions upstream - are in
#  the flow table of the main pipeline.)  Output: results/table1_flow/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "table1_flow"; options(width = 200)
log_msg("Start tabel1_stroomschema")
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
d0 <- copy(analysis_datasets()[[1]])
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir"); miss <- setdiff(need, names(d0))
if (length(miss)) stop("tabel1_stroomschema: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
d0[, `:=`(grp = group_of(d0, "D1"), x_cabg = is1(conc_cabg), x_mitral = is1(mklepchir), x_tricuspid = is1(tklepchir), x_pulmonary = is1(pklepchir), opmort = any1(dzh, d30))]
d0[, isolated := !(x_cabg | x_mitral | x_tricuspid | x_pulmonary)]
if (!"stroke_any" %in% names(d0)) d0[, stroke_any := any1(stroke_def, stroke_nodef)]
d0[, `:=`(deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)), arrest = as.integer(circ_arrest_b),
          ca_dur = fifelse(circ_arrest_b == 1 & ca_min > 0, as.numeric(ca_min), NA_real_), cpb = fifelse(ecc_min > 0, as.numeric(ecc_min), NA_real_),
          clamp = fifelse(aox_min > 0, as.numeric(aox_min), NA_real_))]
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
# ---- 1. flow ----
FLOW <- rbindlist(lapply(c(PMIN, 2018L), function(p0) { x <- d0[year >= p0 & year <= P1]; cl <- x[!is.na(grp)]
  data.table(Periode = sprintf("%d-%d", p0, P1), Stap = c("Studiecohort (open boogoperaties)", "  niet in te delen als acuut of niet-acuut", "Ingedeeld (D1)", "  met CABG",
      "  met mitralisklepchirurgie", "  met tricuspidalisklepchirurgie", "  met pulmonalisklepchirurgie", "  een of meer van deze (buiten de analyse)", "Geisoleerde boogoperaties (analyse)",
      "  waarvan acuut", "  waarvan niet-acuut", "Centra"),
    n = c(nrow(x), nrow(x) - nrow(cl), nrow(cl), sum(cl$x_cabg), sum(cl$x_mitral), sum(cl$x_tricuspid), sum(cl$x_pulmonary), sum(!cl$isolated), sum(cl$isolated),
          sum(cl$isolated & cl$grp == "Acute"), sum(cl$isolated & cl$grp != "Acute"), uniqueN(cl[isolated == TRUE]$centrum))) }))
# ---- 2. table 1 ----
CONT <- c(age = "Leeftijd (jaar)", euroscore2 = "EuroSCORE II (%)", lvef = "LVEF (%)", egfr = "eGFR", temp_min = "Nadirtemperatuur (C)", ca_dur = "Duur circulatiestilstand (min)",
          cpb = "ECC-duur (min)", clamp = "Klemtijd (min)", los = "Opnameduur (dagen)")
BIN <- c(female = "Vrouw", prior_cs = "Eerdere hartoperatie", root_inv = "Wortel", desc_inv = "Descendens", hybrid_fet = "FET / hybride", conc_valve = "Aortaklepchirurgie",
         deep = "Diepe hypothermie (<=20 C)", arrest = "Circulatiestilstand", opmort = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte",
         stroke_def = "Beroerte met restverschijnselen", stroke_any = "Beroerte, alle", renal = "Nierfalen", gi = "GI-complicatie", vent24 = "Beademing >24 uur")
CONT <- CONT[names(CONT) %in% names(d0)]; BIN <- BIN[names(BIN) %in% names(d0)]
end_of <- function(v) if (v == "d1y") min(CONFIG$d1y_last_year, P1) else P1
T1 <- rbindlist(lapply(c(PMIN, 2018L), function(p0) { x <- d0[year >= p0 & year <= P1 & !is.na(grp) & isolated == TRUE]; x[, a := grp == "Acute"]
  med <- function(z) if (all(is.na(z))) "-" else sprintf("%.1f [%.1f-%.1f]", median(z, na.rm = TRUE), quantile(z, .25, na.rm = TRUE), quantile(z, .75, na.rm = TRUE))
  pct <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%d (%.1f)", sum(z == 1), 100 * mean(z == 1)) }
  rbind(data.table(Periode = sprintf("%d-%d", p0, P1), Kenmerk = "Patienten", Acuut = as.character(sum(x$a)), `Niet-acuut` = as.character(sum(!x$a)), P = "", `Ontbreekt (acuut / niet-acuut)` = ""),
    rbindlist(lapply(names(CONT), function(v) data.table(Periode = sprintf("%d-%d", p0, P1), Kenmerk = CONT[[v]], Acuut = med(x[a == TRUE][[v]]), `Niet-acuut` = med(x[a == FALSE][[v]]),
      P = fp(tryCatch(wilcox.test(x[[v]] ~ x$a)$p.value, error = function(e) NA_real_)), `Ontbreekt (acuut / niet-acuut)` = sprintf("%d / %d", sum(is.na(x[a == TRUE][[v]])), sum(is.na(x[a == FALSE][[v]])))))),
    rbindlist(lapply(names(BIN), function(v) { y <- x[year <= end_of(v)]
      data.table(Periode = sprintf("%d-%d", p0, P1), Kenmerk = paste0(BIN[[v]], ", n (%)"), Acuut = pct(y[a == TRUE][[v]]), `Niet-acuut` = pct(y[a == FALSE][[v]]),
        P = fp(tryCatch(suppressWarnings(chisq.test(table(y$a, y[[v]]))$p.value), error = function(e) NA_real_)), `Ontbreekt (acuut / niet-acuut)` = sprintf("%d / %d", sum(is.na(y[a == TRUE][[v]])), sum(is.na(y[a == FALSE][[v]])))) }))) }))
write_out(FLOW, SUB, "flow"); write_out(T1, SUB, "table1")
pr <- function(x) capture.output(print(x, nrows = 500, row.names = FALSE, class = FALSE))
out <- c(sprintf("STROOMSCHEMA EN TABEL 1 (geisoleerde boogoperaties, D1) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "", "1. Stroomschema", pr(FLOW), "", "2. Tabel 1", pr(T1))
f_out <- file.path(out_dir(SUB), "overzicht_tabel1.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
