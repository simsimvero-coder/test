# artikel3a_missing_nadir.R  - descriptive: missing nadir temperature by year and by centre (counts only, no centre names).
# Non-acute, circulatory arrest (same recoding as artikel3a_temperatuur_vragen.R). Run: source(file.choose()). Takes seconds.
# ---- find the project folder: the folder with R/00_config.R AND data/derived/cohort.rds (where run_v36.R has run) ----
# Looks in the working directory and the folder of this script, their parent folders (3 levels up) and their
# sub-folders (up to 5 levels down; newest copy if several). If not found: a window opens; choose ANY file in the project folder (e.g. run_v36.R).
.zoek <- function(d) {
  if (is.null(d) || is.na(d) || !nzchar(d) || !dir.exists(d)) return(NULL)
  d <- normalizePath(d, winslash = "/", mustWork = FALSE); up <- d
  for (.k in 1:3) up <- c(up, dirname(up[length(up)]))
  ok <- function(z) file.exists(file.path(z, "R", "00_config.R")) & file.exists(file.path(z, "data", "derived", "cohort.rds"))
  for (u in unique(up)) if (ok(u)) return(u)
  hit <- character(0)
  for (u in unique(up)[1:min(3, length(unique(up)))]) {   # breadth-first, max. 5 levels down, max. 4000 folders
    lv <- u; seen <- 0
    for (.k in 1:5) { lv <- unlist(lapply(lv, function(z) tryCatch(list.dirs(z, recursive = FALSE), error = function(e) character(0))))
      lv <- lv[!grepl("/(\\.git|results|data|alle_data|figuren_artikel[0-9])$", lv)]; seen <- seen + length(lv)
      hit <- c(hit, lv[ok(lv)]); if (!length(lv) || seen > 20000) break }
    if (length(hit)) break }
  if (length(hit)) hit[which.max(file.mtime(file.path(hit, "data", "derived", "cohort.rds")))] else NULL }
.of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
.proj <- NULL; for (.d in c(getwd(), if (!is.null(.of)) dirname(.of))) { .proj <- .zoek(.d); if (!is.null(.proj)) break }
.n <- 0
while (is.null(.proj) && .n < 3) { .n <- .n + 1
  message("Projectmap met data/derived/cohort.rds niet gevonden. Kies in het venster run_v36.R in de projectmap waarin de pipeline al gedraaid heeft.")
  .f <- tryCatch(file.choose(), error = function(e) NA_character_); if (is.na(.f)) break
  .proj <- .zoek(dirname(.f)) }
if (is.null(.proj)) stop("Geen projectmap met R/00_config.R en data/derived/cohort.rds gevonden. Start opnieuw en kies run_v36.R in de map waarin de pipeline al gedraaid heeft.")
setwd(.proj); message("Projectmap: ", .proj)
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table)); options(width = 150)
d <- copy(analysis_datasets()[[1]])[acute %in% 0L]
d[, arrest := as.integer(circ_arrest_b)]; d[arrest %in% 0L & !is.na(ca_min) & ca_min > 5, arrest := 1L]   # same recoding as the main script
d <- d[arrest %in% 1L]
d[, `:=`(mis_t = is.na(temp_min), mis_e = is.na(logit_es2), centrum = as.character(centrum))]
pr <- function(x) print(x, row.names = FALSE)
cat("\nONTBREKENDE NADIRTEMPERATUUR, NON-ACUUT MET CIRCULATIESTILSTAND (alleen aantallen; geen centrumnamen)\n\n")
cat("1. Per operatiejaar\n")
pr(d[, .(n = .N, `nadir ontbreekt` = sum(mis_t), `% ontbreekt` = round(100 * mean(mis_t), 1), `ES II ontbreekt` = sum(mis_e),
         `centra met >=1 pt` = uniqueN(centrum), `centra zonder enige nadir` = uniqueN(centrum) - uniqueN(centrum[!mis_t])), by = year][order(year)])
cen <- d[, .(n = .N, pm = 100 * mean(mis_t), pm18 = 100 * mean(mis_t[year >= 2018]), n18 = sum(year >= 2018)), by = centrum]
cut4 <- function(p) cut(p, c(-Inf, 0, 10, 50, 99.999, Inf), labels = c("0%", "0.1-10%", "10.1-50%", "50.1-99.9%", "100%"))
cat("\n2. Verdeling van de centra naar % ontbrekende nadir (aantal centra; aantal patienten)\n")
a <- cen[, .(`centra 2013-2024` = .N, `pt 2013-2024` = sum(n)), by = .(`% ontbreekt` = cut4(pm))]
b <- cen[n18 > 0, .(`centra 2018-2024` = .N, `pt 2018-2024` = sum(n18)), by = .(`% ontbreekt` = cut4(pm18))]
pr(merge(a, b, by = "% ontbreekt", all = TRUE)[order(`% ontbreekt`)])
cat("\n3. Aandeel van alle ontbrekende nadirs dat uit de 3 centra met de meeste ontbrekende waarden komt (geen namen):",
    if (sum(d$mis_t) == 0) "-" else sprintf("%.0f%%", 100 * sum(sort(d[, sum(mis_t), by = centrum]$V1, decreasing = TRUE)[1:3]) / sum(d$mis_t)), "\n")
cat("\n4. Per periode\n")
pr(d[, .(n = .N, `% nadir ontbreekt` = round(100 * mean(mis_t), 1), `operatieve sterfte % (nadir bekend)` = round(100 * mean(pmax(dzh, d30, na.rm = TRUE)[!mis_t], na.rm = TRUE), 1),
         `operatieve sterfte % (nadir ontbreekt)` = round(100 * mean(pmax(dzh, d30, na.rm = TRUE)[mis_t], na.rm = TRUE), 1)), by = .(periode = ifelse(year >= 2018, "2018-2024", "2013-2017"))][order(periode)])
cat("\nKLAAR.\n")
