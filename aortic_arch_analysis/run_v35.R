# =============================================================================
# run_v35.R - version 35: runs EVERYTHING in one go.
#   Part 1  the main pipeline (run_all.R: scripts 00-17 and 09; complete case)
#   Part 2  all standalone analyses, each in a fresh R process:
#           paper 1: review_checks, sens_2018, cox_no_euroscore, period_cr2,
#                    sens_strict_groups
#           paper 2: volume (strict acute/elective groups, Davies test)
#           paper 3: centre_perfusion, perfusie_uitkomst, perfusie_alle_data,
#                    temperatuur_uitkomst
# Definitions are those of v34 (nothing recoded); v35 only adds analyses.
# A failing script in part 2 does not stop the others; the status of every
# script is printed at the end and saved in results/logs/v35_status.csv.
#
# Use in RGui:   source(file.choose())   and choose this file.
# Options (set before sourcing):
#   ALLEEN_NIEUW <- TRUE     skip part 1 (the main pipeline has already been run)
#   START <- "05"            resume part 1 at a script (see run_all.R)
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  map <- if (.Platform$OS.type == "windows" && interactive()) utils::choose.dir(caption = "Kies de map aortic_arch_analysis") else NA
  if (is.na(map) || !file.exists(file.path(map, "R", "00_config.R")))
    stop("Zet de werkmap op de projectmap (aortic_arch_analysis): R/00_config.R is niet gevonden.")
  setwd(map)
}
VERSION <- "v35"
cat("==== Aortic arch analysis", VERSION, "====\nProjectmap:", getwd(), "\n")
Sys.setenv(ARCH_METHODS = "complete_case", ARCH_MISSING = "complete_case",
           ARCH_VOLUME_BOOT = Sys.getenv("ARCH_VOLUME_BOOT", "500"))
.v35_t0 <- Sys.time()
.v35_skip <- exists("ALLEEN_NIEUW", envir = globalenv()) && isTRUE(get("ALLEEN_NIEUW", envir = globalenv()))
if (exists("ALLEEN_NIEUW", envir = globalenv())) rm("ALLEEN_NIEUW", envir = globalenv())

# ---- Part 1: main pipeline ------------------------------------------------------------------
.v35_main <- "skipped (ALLEEN_NIEUW)"
if (!.v35_skip) {
  cat("\n\n############  Part 1: main pipeline (run_all.R)  ############\n")
  .v35_main <- tryCatch({ source("run_all.R"); "ok" }, error = function(e) paste("FAILED:", conditionMessage(e)))
}
.v35_derived <- file.path(Sys.getenv("ARCH_DERIVED", "data/derived"), "cohort.rds")
if (!file.exists(.v35_derived))
  stop("Part 1 did not produce ", .v35_derived, " (", .v35_main, "). Part 2 cannot run. See results/logs/.")

# ---- Part 2: standalone analyses --------------------------------------------------------------
.v35_scripts <- c("review_checks.R", "sens_2018.R", "cox_no_euroscore.R", "period_cr2.R", "sens_strict_groups.R",
                  "volume.R", "centre_perfusion.R", "perfusie_uitkomst.R", "perfusie_alle_data.R", "temperatuur_uitkomst.R")
.v35_res <- Sys.getenv("ARCH_RESULTS", "results")
dir.create(file.path(.v35_res, "logs"), recursive = TRUE, showWarnings = FALSE)
.v35_rscript <- file.path(R.home("bin"), "Rscript")
.v35_status <- data.frame(script = c("run_all.R (main pipeline)", .v35_scripts), status = c(.v35_main, rep(NA_character_, length(.v35_scripts))),
                          minutes = NA_real_, log = c("results/logs/", file.path(.v35_res, "logs", paste0("v35_", sub("\\.R$", ".log", .v35_scripts)))),
                          stringsAsFactors = FALSE)
for (.i in seq_along(.v35_scripts)) {
  .s <- .v35_scripts[.i]; .lg <- .v35_status$log[.i + 1]
  cat("\n\n############  Part 2 (", .i, "/", length(.v35_scripts), "): ", .s, "  ############\n", sep = ""); flush.console()
  .t <- Sys.time()
  .rc <- if (!file.exists(.s)) NA else system2(.v35_rscript, shQuote(.s), stdout = .lg, stderr = .lg)
  .v35_status$minutes[.i + 1] <- round(as.numeric(difftime(Sys.time(), .t, units = "mins")), 1)
  .v35_status$status[.i + 1] <- if (is.na(.rc)) "FAILED: file not found" else if (.rc == 0) "ok" else paste0("FAILED (exit ", .rc, ")")
  cat(.s, ": ", .v35_status$status[.i + 1], " (", .v35_status$minutes[.i + 1], " min)\n", sep = "")
  if (!identical(.v35_status$status[.i + 1], "ok") && file.exists(.lg)) cat(tail(readLines(.lg, warn = FALSE), 8), sep = "\n")
}

# ---- Summary ------------------------------------------------------------------------------------
write.csv(.v35_status, file.path(.v35_res, "logs", "v35_status.csv"), row.names = FALSE)
cat("\n\n============ ", VERSION, " KLAAR - ", round(as.numeric(difftime(Sys.time(), .v35_t0, units = "mins"))), " min ============\n", sep = "")
print(.v35_status[, c("script", "status", "minutes")], row.names = FALSE)
cat("\nOverzichten:\n")
for (.f in sort(list.files(.v35_res, pattern = "^overzicht_.*\\.txt$", recursive = TRUE, full.names = TRUE))) cat("  ", .f, "\n")
if (any(.v35_status$status != "ok" & !grepl("^skipped", .v35_status$status)))
  cat("\nLET OP: niet alles is gelukt. Zie de kolom 'status' hierboven en de logbestanden in ", file.path(.v35_res, "logs"), "\n", sep = "")
