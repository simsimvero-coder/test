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
