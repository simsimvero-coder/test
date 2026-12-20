# =============================================================================
# artikel3a_stilstand_check.R  (standalone, ONE file; run after run_all.R)   Paper 3a (non-acute, D1).
# DESCRIPTIVE ONLY (no models). Inconsistent arrest registration: circulatory arrest = no, but arrest duration > 0.
# Compares these patients with (a) arrest = yes with duration and (b) arrest = no without duration, for
# 2013-2024 and 2018-2024, isolated arch and all arch operations: counts, duration, nadir temperature, ECC/clamp times,
# centres (anonymous, counts only), procedure, outcomes. Also arrest = yes with duration 0 or missing.
# Raw data are not changed. Output (aggregated only, max. 110 characters wide):
#   results/complete_case/paper3a_stilstand_check/overzicht_stilstand_check.txt (+ CSV)
# Run: source(file.choose()) and choose this file.
# =============================================================================
# Find the project folder automatically (folder that contains R/00_config.R), also when this script was opened from the inbox
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  .cand <- c(if (!is.null(.of)) dirname(normalizePath(.of)), getwd())
  .cand <- unique(unlist(lapply(.cand, function(p) { r <- p; while (dirname(p) != p) { p <- dirname(p); r <- c(r, p) }; r })))
  .hit <- .cand[file.exists(file.path(.cand, "R", "00_config.R"))]
  if (!length(.hit)) { cat("Projectmap zoeken op Z: (kan even duren)...\n")
    .f <- tryCatch(list.files("Z:/", pattern = "^00_config\\.R$", recursive = TRUE, full.names = TRUE), error = function(e) character(0))
    .f <- .f[basename(dirname(.f)) == "R"]; .hit <- dirname(dirname(.f)) }
  if (!length(.hit)) { cat("Projectmap niet gevonden: kies in het venster run_v36.R in de projectmap.\n"); .hit <- dirname(file.choose()) }
  # keep only project copies with the current functions (group_of), newest first; skip old copies
  .ok <- vapply(.hit, function(p) any(grepl("^group_of <- function", readLines(file.path(p, "R", "functions.R"), warn = FALSE))), logical(1))
  if (any(.ok)) .hit <- .hit[.ok]
  .hit <- .hit[order(file.mtime(file.path(.hit, "R", "functions.R")), decreasing = TRUE)]
  if (length(.hit) > 1) cat("Meerdere projectmappen gevonden; gebruikt de nieuwste:", .hit[1], "\n")
  setwd(.hit[1]); cat("Projectmap:", getwd(), "\n")
}
source("R/00_config.R"); source("R/functions.R")
if (!exists("group_of")) stop("Deze projectmap is een oude kopie (geen group_of). Typ setwd(dirname(file.choose())), kies run_v36.R in de juiste projectmap en draai het script opnieuw.")
suppressMessages(library(data.table)); options(width = 110)
SUB <- "paper3a_stilstand_check"
d0 <- copy(analysis_datasets()[[1]])
need <- c("year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min")
miss <- setdiff(need, names(d0)); if (length(miss)) stop("Variabele(n) niet in de data: ", paste(miss, collapse = ", "))
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(grp = group_of(d0, "D1"), conc = as.integer(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
d0 <- d0[grp %in% "Non-acute"]
d0[, cat := fcase(circ_arrest_b %in% 1 & ca_min > 0, "A. stilstand ja, duur > 0",
                  circ_arrest_b %in% 1, "B. stilstand ja, duur 0/ontbrekend",
                  circ_arrest_b %in% 0 & ca_min > 0, "C. STILSTAND NEE, DUUR > 0",
                  circ_arrest_b %in% 0, "D. stilstand nee, geen duur",
                  default = "E. stilstand onbekend")]
OUTS <- c(dzh = "dzh", d30 = "d30", d1y = "d1y", stroke_def = "stroke_def", renal = "renal", vent24 = "vent24"); OUTS <- OUTS[OUTS %in% names(d0)]
LAB <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", stroke_def = "Beroerte", renal = "Nierfalen", vent24 = "Beademing >24u")
EXTRA <- intersect(c("ecc_min", "aox_min", "root_inv", "desc_inv", "hybrid_fet", "urgentie"), names(d0))
med <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%.0f [%.0f-%.0f]", median(z), quantile(z, .25), quantile(z, .75)) }
pct <- function(z) { z <- z[!is.na(z)]; if (!length(z)) "-" else sprintf("%d/%d (%.1f%%)", sum(z == 1), length(z), 100 * mean(z == 1)) }
pr <- function(x) capture.output(print(x, nrows = 1000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 3a - CONTROLE REGISTRATIE CIRCULATIESTILSTAND (beschrijvend) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
         "Categorie C = stilstand 'nee' maar wel een duur > 0 ingevuld (nu genegeerd: telt als geen stilstand).", "")
for (P0 in c(min(CONFIG$study_years), 2018L)) for (iso in c(TRUE, FALSE)) {
  x <- d0[year >= P0 & year <= max(CONFIG$study_years) & (conc == 0L | !iso)]
  lab <- sprintf("%s | %d-%d", if (iso) "GEISOLEERD" else "ALLE BOOG", P0, max(CONFIG$study_years)); tag <- paste0(if (iso) "geisoleerd" else "alleboog", "_", P0)
  # 1. counts per category
  T1 <- x[, .(n = .N, Centra = uniqueN(centrum)), by = .(Categorie = cat)][order(Categorie)]
  # 2. characteristics per category (A, C, D)
  T2 <- rbindlist(lapply(c("A. stilstand ja, duur > 0", "C. STILSTAND NEE, DUUR > 0", "D. stilstand nee, geen duur"), function(k) { y <- x[cat == k]
    r <- data.table(Categorie = substr(k, 1, 1), n = nrow(y), `Duur` = med(y$ca_min), `Nadir C` = med(y$temp_min),
                    `Nadir <=20` = pct(as.integer(y$temp_min <= 20)), `Nadir >28` = pct(as.integer(y$temp_min > 28)))
    if ("ecc_min" %in% EXTRA) r[, `ECC min` := med(y$ecc_min)]; if ("aox_min" %in% EXTRA) r[, `Klem min` := med(y$aox_min)]; r }))
  T3 <- rbindlist(lapply(c("A. stilstand ja, duur > 0", "C. STILSTAND NEE, DUUR > 0", "D. stilstand nee, geen duur"), function(k) { y <- x[cat == k]
    r <- data.table(Categorie = substr(k, 1, 1), `Gelijktijdig` = pct(y$conc))
    for (v in intersect(c("root_inv", "desc_inv", "hybrid_fet"), EXTRA)) r[, (v) := pct(y[[v]])]
    r }))
  T3b <- rbindlist(lapply(c("A. stilstand ja, duur > 0", "C. STILSTAND NEE, DUUR > 0", "D. stilstand nee, geen duur"), function(k) { y <- x[cat == k]
    r <- data.table(Categorie = substr(k, 1, 1)); for (o in names(OUTS)) r[, (LAB[[o]]) := pct(y[[o]])]; r }))
  # 3. duration distribution in category C
  xc <- x[cat == "C. STILSTAND NEE, DUUR > 0"]
  T4 <- xc[, .(n = .N), by = .(`Duur (min)` = cut(ca_min, c(0, 5, 10, 20, 30, 45, 60, Inf), right = TRUE))][order(`Duur (min)`)]
  T5 <- xc[, .(n = .N), by = .(`Nadir (C)` = cut(temp_min, c(-Inf, 20, 24, 28, 32, Inf), right = TRUE))][order(`Nadir (C)`)]
  # 4. spread over centres (anonymous: sorted counts only, no identifiers)
  cc <- sort(as.integer(table(droplevels(factor(xc$centrum)))), decreasing = TRUE)
  ca <- x[cat == "A. stilstand ja, duur > 0", .N, by = centrum]; cb <- xc[, .N, by = centrum]
  share <- merge(cb, ca, by = "centrum", all.x = TRUE, suffixes = c("_C", "_A"))[, pc := 100 * N_C / (N_C + fifelse(is.na(N_A), 0L, N_A))]
  T6 <- data.table(`Centra met cat. C` = length(cc), `Aantal per centrum (aflopend, anoniem)` = paste(cc, collapse = ", "),
                   `% C binnen centrum (min-med-max)` = if (nrow(share)) sprintf("%.0f-%.0f-%.0f", min(share$pc), median(share$pc), max(share$pc)) else "-")
  T7 <- xc[, .(n = .N), by = .(Jaar = year)][order(Jaar)]
  for (nm in c("T1", "T2", "T3", "T3b", "T4", "T5", "T6", "T7")) write_out(get(nm), SUB, paste0(nm, "_", tag))
  out <- c(out, strrep("=", 110), lab, strrep("=", 110), "1. Aantallen per registratiecategorie", pr(T1), "",
           "2. Duur, temperatuur en perfusietijden (mediaan [IQR]) - A: stilstand ja | C: nee maar duur > 0 | D: nee", pr(T2), "",
           "3. Ingreep", pr(T3), "", "3b. Uitkomsten", pr(T3b[, seq_len(min(4, ncol(T3b))), with = FALSE]), if (ncol(T3b) > 4) pr(T3b[, c(1, 5:ncol(T3b)), with = FALSE]), "", "4. Categorie C: verdeling duur", pr(T4), "", "5. Categorie C: verdeling nadirtemperatuur", pr(T5), "",
           "6. Categorie C: spreiding over centra (anoniem)", pr(T6), "", "7. Categorie C: per operatiejaar", pr(T7), "")
}
f <- file.path(out_dir(SUB), "overzicht_stilstand_check.txt"); writeLines(out, f); cat(out, sep = "\n"); cat("\nKLAAR:", normalizePath(f), "\n")
