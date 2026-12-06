# Builds nieuwe_analyses.R: one file that contains the five analysis scripts changed or added
# after the review of v36, writes them into the project folder and runs them.
import pathlib
root = pathlib.Path(__file__).resolve().parent.parent
scripts = ["temp_arrest.R", "temperatuur_sec.R", "knikpunt_check.R", "temperatuur_uitkomst.R", "volume.R"]
head = r'''# =============================================================================
# nieuwe_analyses.R - ONE file with all analyses added or changed after the review of v36.
# It contains five scripts, writes them into the project folder (an existing, different
# version is first copied to the folder oude_scripts_<date>), runs each in a fresh R
# process, and puts all overviews together in alle_nieuwe_resultaten.txt.
#   temp_arrest.R            temperature and outcome with and without circulatory arrest;
#                            four strategies at 24 and 28 C                      (once)
#   temperatuur_sec.R        perfusion and outcome: crude / adjusted / plus centre  (once)
#   knikpunt_check.R         volume breakpoint: leave-one-centre-out, permutation,
#                            bootstrap under the linear null model               (once)
#   temperatuur_uitkomst.R   temperature and outcome, main model           (D1, D2, D3)
#   volume.R                 volume and outcome                            (D1, D2, D3)
# Needs: the v36 project folder in which run_v36.R has been run (data/derived exists).
# Use in RGui:   source(file.choose())   and choose this file.
#   SNEL <- TRUE     before sourcing: skip volume.R (the slow one)
#   OPNIEUW <- TRUE  before sourcing: also rerun what already finished
# After an interruption: source the file again; finished parts are skipped.
# =============================================================================
local({ of <- NULL; for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile; if (!is.null(of)) break }
  if (!is.null(of) && file.exists(file.path(dirname(normalizePath(of)), "R", "00_config.R"))) setwd(dirname(normalizePath(of))) })
if (!file.exists(file.path("R", "00_config.R"))) {
  map <- if (.Platform$OS.type == "windows" && interactive()) utils::choose.dir(caption = "Kies de projectmap (waarin run_v36.R en de map R staan)") else NA
  if (is.na(map) || !file.exists(file.path(map, "R", "00_config.R"))) stop("Projectmap niet gevonden: zet dit bestand in de map met run_v36.R en de map R.")
  setwd(map)
}
if (!file.exists(file.path("data", "derived", "cohort.rds"))) stop("data/derived/cohort.rds ontbreekt: draai eerst run_v36.R in deze map.")
if (!any(grepl("group_of <- function", readLines(file.path("R", "functions.R"), warn = FALSE))))
  stop("R/functions.R is niet de versie van v36 (de groepsdefinities ontbreken). Gebruik de map van v36.")
cat("==== Nieuwe analyses na review v36 ====\nProjectmap:", getwd(), "\n")
Sys.setenv(ARCH_STRICT = "0", ARCH_METHODS = "complete_case", ARCH_MISSING = "complete_case", ARCH_VOLUME_BOOT = Sys.getenv("ARCH_VOLUME_BOOT", "500"))
.na_flag <- function(n) { v <- exists(n, envir = globalenv()) && isTRUE(get(n, envir = globalenv())); if (exists(n, envir = globalenv())) rm(list = n, envir = globalenv()); v }
.na_snel <- .na_flag("SNEL"); .na_fresh <- .na_flag("OPNIEUW")
.na_code <- list()
'''
tail = r'''
# ---- write the scripts into the project folder --------------------------------------------
.na_backup <- paste0("oude_scripts_", format(Sys.time(), "%Y%m%d_%H%M"))
for (.f in names(.na_code)) {
  .new <- strsplit(sub("^\n", "", .na_code[[.f]]), "\n", fixed = TRUE)[[1]]
  if (file.exists(.f) && !identical(readLines(.f, warn = FALSE), .new)) {
    dir.create(.na_backup, showWarnings = FALSE); file.copy(.f, file.path(.na_backup, .f))
    cat("  oude versie bewaard:", file.path(.na_backup, .f), "\n")
  }
  writeLines(.new, .f)
}
# ---- run ---------------------------------------------------------------------------------------
.na_jobs <- rbind(data.frame(script = c("temp_arrest.R", "temperatuur_sec.R", "knikpunt_check.R"), def = "D1", stringsAsFactors = FALSE),
                  expand.grid(script = c("temperatuur_uitkomst.R", if (!.na_snel) "volume.R"), def = c("D1", "D2", "D3"), stringsAsFactors = FALSE))
dir.create(file.path("results", "logs"), recursive = TRUE, showWarnings = FALSE)
.na_md5 <- unname(tools::md5sum(file.path("data", "derived", "cohort.rds")))
.na_st <- character(nrow(.na_jobs)); .na_min <- numeric(nrow(.na_jobs))
for (.i in seq_len(nrow(.na_jobs))) {
  .s <- .na_jobs$script[.i]; .d <- .na_jobs$def[.i]; .tag <- paste0(sub("\\.R$", "", .s), "_", .d)
  .done <- file.path("results", "logs", paste0("nieuw_done_", .tag, ".txt")); .lg <- file.path("results", "logs", paste0("nieuw_", .tag, ".log"))
  .key <- paste(.na_md5, unname(tools::md5sum(.s)))
  cat("\n(", .i, "/", nrow(.na_jobs), ") ", .s, " [", .d, "] ... ", sep = ""); flush.console()
  if (!.na_fresh && file.exists(.done) && identical(readLines(.done, warn = FALSE)[1], .key)) { .na_st[.i] <- "ok (was al klaar)"; cat(.na_st[.i], "\n"); next }
  Sys.setenv(ARCH_GROUPDEF = .d); .t <- Sys.time()
  .rc <- system2(file.path(R.home("bin"), "Rscript"), shQuote(.s), stdout = .lg, stderr = .lg)
  .na_min[.i] <- round(as.numeric(difftime(Sys.time(), .t, units = "mins")), 1)
  .na_st[.i] <- if (.rc == 0) "ok" else paste0("FAILED (exit ", .rc, ")")
  if (.rc == 0) writeLines(.key, .done)
  cat(.na_st[.i], " (", .na_min[.i], " min)\n", sep = "")
  if (.rc != 0) cat(tail(readLines(.lg, warn = FALSE), 8), sep = "\n")
}
# ---- collect the overviews -----------------------------------------------------------------------
.na_pat <- "(temp_arrest|temperature_outcome_sec|breakpoint_check|temperature_outcome_D[123]|volume_D[123])[/\\\\]overzicht.*\\.txt$"
.na_all <- list.files("results", pattern = "^overzicht.*\\.txt$", recursive = TRUE, full.names = TRUE)
.na_all <- sort(.na_all[grepl(.na_pat, .na_all)])
.na_out <- "alle_nieuwe_resultaten.txt"
writeLines(c(paste("Nieuwe analyses na review v36 -", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
             capture.output(print(cbind(.na_jobs, status = .na_st, minuten = .na_min), row.names = FALSE)), "",
             unlist(lapply(.na_all, function(f) c(strrep("#", 110), paste("#", f), strrep("#", 110), readLines(f, warn = FALSE), "", "")))), .na_out)
cat("\n============ KLAAR ============\n"); print(cbind(.na_jobs, status = .na_st, minuten = .na_min), row.names = FALSE)
cat("\nAlle overzichten samen in:", normalizePath(.na_out), "\n")
if (interactive()) try(file.show(.na_out), silent = TRUE)
'''
parts = [head]
for s in scripts:
    code = (root / s).read_text()
    assert ')-----"' not in code
    parts.append(f'.na_code[["{s}"]] <- r"-----(\n{code})-----"\n')
parts.append(tail)
(root / "nieuwe_analyses.R").write_text("".join(parts))
print("written", sum(len(p) for p in parts), "characters")
