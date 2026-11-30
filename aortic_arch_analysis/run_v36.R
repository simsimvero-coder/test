# =============================================================================
# run_v36.R - version 36: runs EVERYTHING in one go.
#   Part 1  the main pipeline (run_all.R: scripts 00-17 and 09; complete case)
#   Part 2  all standalone analyses, each in a fresh R process:
#           paper 1: review_checks, sens_2018, cox_no_euroscore, period_cr2,
#                    sens_strict_groups, dissectie_groepen (chronic dissection, infection)
#           paper 2: volume (strict acute/elective groups, Davies test)
#           paper 3: centre_perfusion, perfusie_uitkomst, perfusie_alle_data,
#                    temperatuur_uitkomst
# Variable definitions are those of v34 (nothing recoded). New in v36: complete case
# only (imputation disabled); the run stops when the main pipeline fails; three
# estimands, selection-versus-adjustment and FTR sensitivity for paper 1
# (paper1_v36.R); collinearity and data checks (checks_v36.R); primary outcome of
# papers 2 and 3 = one-year mortality; thresholds exploratory; all output under
# results/complete_case/. Chronic dissection and infection: excluded, counted only.
# Group definitions: every group-dependent analysis of part 2 is run three times,
#   D1 acute = urgentie 30/40 or dissection code; non-acute = rest (paper 1);
#   D2 acute = urgentie 30/40 (dissection or aneurysm); elective = urgentie 10 without dissection code;
#   D3 acute = urgentie 30/40 and dissection code;      elective = urgentie 10 without dissection code;
# with output in results/complete_case/<analysis>_D1, _D2 and _D3.
# A failing script in part 2 does not stop the others; the status of every
# script is printed at the end and saved in results/logs/v36_status.csv.
#
# Use in RGui:   source(file.choose())   and choose this file.
# Options (set before sourcing):
#   ALLEEN_NIEUW <- TRUE     skip part 1 (the main pipeline has already been run)
#   OPNIEUW <- TRUE          forget an interrupted run and start from scratch
# After an interruption (e.g. the workspace shut down): just source this file again.
# The data file and options are remembered and completed steps are not repeated.
#   START <- "05"            resume part 1 at a script (see run_all.R)
# =============================================================================
# Project folder = the folder this script is in (works with source(file.choose()))
local({
  of <- NULL; for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile; if (!is.null(of)) break }
  here <- if (is.null(of)) NA_character_ else dirname(normalizePath(of))
  # Always work in the folder of THIS script, also when R is still in another (older) project folder
  if (!is.na(here) && file.exists(file.path(here, "run_all.R"))) setwd(here)
  # Files uploaded one by one (all in one folder): restore the sub-folders the project expects.
  # Each file is moved only when it lies loose in the project folder; files already in place stay.
  mv <- function(files, dir) for (f in files) if (file.exists(f) && !file.exists(file.path(dir, f))) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    if (file.rename(f, file.path(dir, f))) cat("  verplaatst:", f, "->", dir, "\n") }
  if (file.exists("run_all.R")) {
    mv(c("00_config.R", "functions.R"), "R")
    mv(c("GeslachtCodes.csv", "LeeftijdOp31DecemberCodes.csv", "MeasureCodes.csv", "Observations.csv",
         "PeriodenCodes.csv", "Properties.csv"), file.path("data", "external", "cbs_37360ned"))
    mv("03759ned_TabelIndeling.csv", file.path("data", "external", "cbs_03759ned"))
  }
  cbs <- file.path("data", "external", "cbs_37360ned", "Observations.csv")
  if (file.exists(file.path("R", "00_config.R")) && !file.exists(cbs))
    stop("De CBS-bestanden ontbreken. Zet de 7 csv-bestanden (Observations.csv, MeasureCodes.csv, PeriodenCodes.csv, ",
         "GeslachtCodes.csv, LeeftijdOp31DecemberCodes.csv, Properties.csv, 03759ned_TabelIndeling.csv) in deze map: ", getwd(),
         " en start opnieuw.")
})
if (!file.exists(file.path("R", "00_config.R"))) {
  map <- if (.Platform$OS.type == "windows" && interactive()) utils::choose.dir(caption = "Kies de map waarin run_v36.R staat") else NA
  if (is.na(map) || !file.exists(file.path(map, "R", "00_config.R")))
    stop("De projectmap is niet gevonden. Typ:  setwd(dirname(file.choose()))  , kies run_v36.R, en typ daarna:  source(\"run_v36.R\")")
  setwd(map)
}
VERSION <- "v36"
cat("==== Aortic arch analysis", VERSION, "====\nProjectmap:", getwd(), "\n")
Sys.setenv(ARCH_METHODS = "complete_case", ARCH_MISSING = "complete_case",
           ARCH_VOLUME_BOOT = Sys.getenv("ARCH_VOLUME_BOOT", "500"))
.v36_t0 <- Sys.time()
.v36_run_id <- format(.v36_t0, "v36_%Y%m%d_%H%M%S")
# Resume after an interruption: settings and completed steps are remembered in the project folder.
# To start completely from scratch:  OPNIEUW <- TRUE  before sourcing this file.
.v36_fresh <- exists("OPNIEUW", envir = globalenv()) && isTRUE(get("OPNIEUW", envir = globalenv()))
if (exists("OPNIEUW", envir = globalenv())) rm("OPNIEUW", envir = globalenv())
.v36_logs <- file.path(Sys.getenv("ARCH_RESULTS", "results"), "logs")
if (.v36_fresh) unlink(c("v36_instellingen.rds", file.path(.v36_logs, "pipeline_progress.txt"),
                         list.files(.v36_logs, pattern = "^v36_done_", full.names = TRUE)))
if (file.exists("v36_instellingen.rds")) local({
  st <- readRDS("v36_instellingen.rds")
  for (k in names(st)) if (!nzchar(Sys.getenv(k)) && nzchar(st[[k]])) do.call(Sys.setenv, setNames(list(st[[k]]), k))
  cat("Eerdere instellingen teruggezet (dataset en opties).\n")
})
Sys.setenv(ARCH_AUTORESUME = "1")
# Data file: found automatically on the desktop (name in R/00_config.R); otherwise ask for it once
local({
  source(file.path("R", "00_config.R"), local = TRUE)
  if (!file.exists(CONFIG$raw_data_path) && !file.exists(file.path(CONFIG$derived_dir, "cohort.rds")) && interactive()) {
    cat("Dataset niet gevonden op het bureaublad (", RAW_FILE_NAME, "). Kies het Excel-bestand in het venster.\n", sep = "")
    Sys.setenv(ARCH_RAW_DATA = normalizePath(file.choose(), winslash = "/"))
  }
  cat("Dataset:", if (nzchar(Sys.getenv("ARCH_RAW_DATA"))) Sys.getenv("ARCH_RAW_DATA") else CONFIG$raw_data_path, "\n")
  saveRDS(list(ARCH_RAW_DATA = Sys.getenv("ARCH_RAW_DATA"), ARCH_ALLOW_NO_INCL = Sys.getenv("ARCH_ALLOW_NO_INCL")), "v36_instellingen.rds")
})
.v36_skip <- exists("ALLEEN_NIEUW", envir = globalenv()) && isTRUE(get("ALLEEN_NIEUW", envir = globalenv()))
if (exists("ALLEEN_NIEUW", envir = globalenv())) rm("ALLEEN_NIEUW", envir = globalenv())

# ---- Part 1: main pipeline ------------------------------------------------------------------
.v36_main <- "skipped (ALLEEN_NIEUW)"
if (!.v36_skip) {
  cat("\n\n############  Part 1: main pipeline (run_all.R)  ############\n")
  .v36_main <- tryCatch({ source("run_all.R"); "ok" }, error = function(e) paste("FAILED:", conditionMessage(e)))
}
# v36: never continue on results of an earlier run when the main pipeline failed
if (!.v36_skip && !identical(.v36_main, "ok"))
  stop("Main pipeline failed; the standalone analyses are not run. ", .v36_main, "\nSee results/logs/.")
.v36_derived <- file.path(Sys.getenv("ARCH_DERIVED", "data/derived"), "cohort.rds")
if (!file.exists(.v36_derived))
  stop("Part 1 did not produce ", .v36_derived, " (", .v36_main, "). Part 2 cannot run. See results/logs/.")

# ---- Part 2: standalone analyses --------------------------------------------------------------
.v36_fixed <- c("checks_v36.R", "review_checks.R", "sens_2018.R", "cox_no_euroscore.R", "period_cr2.R", "paper1_v36.R", "dissectie_groepen.R")      # paper 1 definition only
.v36_bydef <- c("sens_strict_groups.R", "volume.R", "centre_perfusion.R", "perfusie_uitkomst.R",
                "perfusie_alle_data.R", "temperatuur_uitkomst.R")                                # once per group definition
.v36_jobs <- rbind(data.frame(script = .v36_fixed, def = "D1", stringsAsFactors = FALSE),
                   expand.grid(script = .v36_bydef, def = c("D1", "D2", "D3"), stringsAsFactors = FALSE))
.v36_jobs <- .v36_jobs[!(.v36_jobs$script == "sens_strict_groups.R" & .v36_jobs$def == "D1"), ]   # D1 is the primary analysis itself
.v36_res <- Sys.getenv("ARCH_RESULTS", "results")
dir.create(file.path(.v36_res, "logs"), recursive = TRUE, showWarnings = FALSE)
.v36_rscript <- file.path(R.home("bin"), "Rscript")
.v36_status <- data.frame(script = c("run_all.R (main pipeline)", .v36_jobs$script), definition = c("D1", .v36_jobs$def),
                          status = c(.v36_main, rep(NA_character_, nrow(.v36_jobs))), minutes = NA_real_,
                          log = c("results/logs/", file.path(.v36_res, "logs", paste0("v36_", sub("\\.R$", "", .v36_jobs$script), "_", .v36_jobs$def, ".log"))),
                          stringsAsFactors = FALSE)
.v36_md5 <- unname(tools::md5sum(.v36_derived))
for (.i in seq_len(nrow(.v36_jobs))) {
  .s <- .v36_jobs$script[.i]; .lg <- .v36_status$log[.i + 1]
  .dn <- file.path(.v36_res, "logs", paste0("v36_done_", sub("\\.R$", "", .s), "_", .v36_jobs$def[.i], ".txt"))
  if (file.exists(.dn) && identical(readLines(.dn, warn = FALSE)[1], .v36_md5)) {      # finished in an earlier, interrupted run
    .v36_status$status[.i + 1] <- "ok"; .v36_status$minutes[.i + 1] <- 0
    cat("\nPart 2 (", .i, "/", nrow(.v36_jobs), "): ", .s, " [", .v36_jobs$def[.i], "] was al klaar - overgeslagen\n", sep = ""); next
  }
  Sys.setenv(ARCH_GROUPDEF = .v36_jobs$def[.i])
  cat("\n\n############  Part 2 (", .i, "/", nrow(.v36_jobs), "): ", .s, " [", .v36_jobs$def[.i], "]  ############\n", sep = ""); flush.console()
  .t <- Sys.time()
  .rc <- if (!file.exists(.s)) NA else system2(.v36_rscript, shQuote(.s), stdout = .lg, stderr = .lg)
  .v36_status$minutes[.i + 1] <- round(as.numeric(difftime(Sys.time(), .t, units = "mins")), 1)
  .v36_status$status[.i + 1] <- if (is.na(.rc)) "FAILED: file not found" else if (.rc == 0) "ok" else paste0("FAILED (exit ", .rc, ")")
  if (identical(.v36_status$status[.i + 1], "ok")) writeLines(.v36_md5, .dn)
  cat(.s, " [", .v36_jobs$def[.i], "]: ", .v36_status$status[.i + 1], " (", .v36_status$minutes[.i + 1], " min)\n", sep = "")
  if (!identical(.v36_status$status[.i + 1], "ok") && file.exists(.lg)) cat(tail(readLines(.lg, warn = FALSE), 8), sep = "\n")
}

# ---- Summary ------------------------------------------------------------------------------------
.v36_status$run_id <- .v36_run_id
.v36_status$cohort_md5 <- unname(tools::md5sum(.v36_derived))
.v36_status$r_version <- R.version.string
write.csv(.v36_status, file.path(.v36_res, "logs", "v36_status.csv"), row.names = FALSE)
cat("\n\n============ ", VERSION, " KLAAR - ", round(as.numeric(difftime(Sys.time(), .v36_t0, units = "mins"))), " min ============\n", sep = "")
print(.v36_status[, c("script", "definition", "status", "minutes")], row.names = FALSE)
cat("\nOverzichten:\n")
for (.f in sort(list.files(.v36_res, pattern = "^overzicht_.*\\.txt$", recursive = TRUE, full.names = TRUE))) cat("  ", .f, "\n")
if (any(.v36_status$status != "ok" & !grepl("^skipped", .v36_status$status)))
  cat("\nLET OP: niet alles is gelukt. Zie de kolom 'status' hierboven en de logbestanden in ", file.path(.v36_res, "logs"), "\n", sep = "")
