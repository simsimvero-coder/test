# =============================================================================
# run_all.R — runs the complete pipeline, each script in a fresh R process
# (clean session per step), stopping at the first failure.
#
# Usage (from this folder):   Rscript run_all.R
# Optional environment variables: ARCH_RAW_DATA, ARCH_RESULTS, ARCH_DERIVED,
# ARCH_M (imputations), ARCH_NSIM, ARCH_CORES, ARCH_GLMM_FALLBACK (see R/00_config.R).
# Scripts 04-09 run twice (multiple imputation and complete case); script 10 compares them.
#
# Resume after a stop (earlier results are kept and reused):
#   START <- "05"; source("run_all.R")              # from 05 [imputation] onwards
#   START <- "04 complete_case"; source("run_all.R") # from 04 [complete case] onwards
# =============================================================================

if (!file.exists("R/00_config.R")) stop("Run this script from the project folder (aortic_arch_analysis/).")

methods <- trimws(strsplit(Sys.getenv("ARCH_METHODS", "complete_case"), ",")[[1]])
required <- c("data.table", "ggplot2", "lme4", "survival", "splines", if ("imputation" %in% methods) "mice", "ordinal",
              "clubSandwich", "sandwich", "MASS", "patchwork", "scales", "writexl", "readxl", "haven", "parallel")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install the missing R packages first: ", paste(missing, collapse = ", "))

shared   <- c("00_check_environment.R", "01_data_validation.R", "02_cohort_descriptives.R", "03_volume_trends.R",
              "07_population_survival.R", "12_group_comparisons.R")
adjusted <- c("04_clinical_outcomes.R", "05_organ_protection.R", "06_survival_analysis.R",
              "08_sensitivity_analyses.R", "11_centre_practice_outcomes.R", "13_volume_outcome.R", "14_volume_elbow.R", "15_additional_analyses.R", "16_paper1_extra.R", "17_figures_paper1.R", "09_tables_figures.R")
# Adjusted analyses run twice: multiple imputation and complete-case analysis
# ARCH_METHODS selects the methods (default: complete case only; see R/00_config.R)
methods <- intersect(c("imputation", "complete_case"), methods)
if (!length(methods)) stop("ARCH_METHODS must contain imputation and/or complete_case")
steps <- c(lapply(shared, function(s) list(script = s, method = methods[1])),
           unlist(lapply(methods, function(m)
             lapply(adjusted, function(s) list(script = s, method = m))), recursive = FALSE),
           if (length(methods) == 2 && file.exists("10_compare_missing_data_methods.R")) list(list(script = "10_compare_missing_data_methods.R", method = "imputation")))

# Optional resume point (see top); removed afterwards so a later run starts from the beginning
start_at <- if (exists("START", envir = globalenv())) get("START", envir = globalenv()) else ""
if (exists("START", envir = globalenv())) rm("START", envir = globalenv())
first <- 1L
if (nzchar(start_at)) {
  parts <- strsplit(trimws(start_at), "[ ]+")[[1]]
  hit <- which(startsWith(vapply(steps, `[[`, "", "script"), parts[1]) &
               (length(parts) < 2 | vapply(steps, `[[`, "", "method") == parts[2]))
  if (!length(hit)) stop("START = '", start_at, "' does not match a script (e.g. \"05\" or \"04 complete_case\").")
  first <- hit[1]
  if (!file.exists(file.path(Sys.getenv("ARCH_DERIVED", "data/derived"), "cohort.rds")))
    stop("No earlier results found in this folder: run without START first.")
  message("Resuming at ", steps[[first]]$script, " [", steps[[first]]$method, "]; earlier steps are not re-run.")
}

# Automatic resume (ARCH_AUTORESUME = 1, set by run_v36.R): after an interruption the pipeline continues
# after the last completed step, provided the data file and the code version are the same.
.prog_file <- file.path(Sys.getenv("ARCH_RESULTS", "results"), "logs", "pipeline_progress.txt")
.raw <- Sys.getenv("ARCH_RAW_DATA")
.sig <- paste(if (nzchar(.raw)) .raw else "default data file",
              if (nzchar(.raw) && file.exists(.raw)) paste(file.size(.raw), format(file.mtime(.raw), "%Y%m%d%H%M%S")) else "",
              if (file.exists("VERSION")) readLines("VERSION", warn = FALSE)[1] else "", length(steps), sep = " | ")
if (first == 1L && identical(Sys.getenv("ARCH_AUTORESUME"), "1") && file.exists(.prog_file)) {
  pg <- readLines(.prog_file, warn = FALSE)
  if (length(pg) >= 2 && identical(pg[1], .sig) &&
      file.exists(file.path(Sys.getenv("ARCH_DERIVED", "data/derived"), "cohort.rds"))) {
    done <- suppressWarnings(as.integer(pg[-1])); done <- done[!is.na(done)]
    k <- 0L; while ((k + 1L) %in% done) k <- k + 1L          # last step of the unbroken series 1..k
    if (k >= 2L) { first <- k + 1L
      message("Hervatten: stappen 1-", k, " van ", length(steps), " waren al klaar en worden niet opnieuw gedraaid.") }
  }
}
if (first == 1L) { dir.create(dirname(.prog_file), recursive = TRUE, showWarnings = FALSE); writeLines(.sig, .prog_file) }

# macOS: keep the computer awake while the pipeline runs (stops automatically afterwards)
if (Sys.info()[["sysname"]] == "Darwin" && nzchar(Sys.which("caffeinate")))
  system2("caffeinate", c("-i", "-w", Sys.getpid()), wait = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
timing <- data.frame(script = vapply(steps, `[[`, "", "script"),
                     method = vapply(steps, `[[`, "", "method"), seconds = NA_real_, status = NA_character_)
timing$method[timing$script %in% c(shared, "10_compare_missing_data_methods.R")] <- "-"
for (i in seq_along(steps)) {
  st <- steps[[i]]
  if (i < first) { timing$status[i] <- "skipped (already done)"; next }
  Sys.setenv(ARCH_MISSING = st$method)      # inherited by the child R process
  message("\n==== ", st$script, if (st$script %in% adjusted) paste0("  [", st$method, "]") else "", " ====")
  t0 <- Sys.time()
  rc <- system2(rscript, shQuote(st$script))   # system2 quotes the command itself
  timing$seconds[i] <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  timing$status[i] <- if (rc == 0) "ok" else paste("failed (exit", rc, ")")
  if (rc == 0) cat(i, "\n", file = .prog_file, append = TRUE)
  if (rc != 0) {
    print(timing)
    stop("Pipeline stopped: ", st$script, " failed. See results/logs/.\nAfter a fix, resume with:  START <- \"",
         substr(st$script, 1, 2), if (st$script %in% adjusted) paste0(" ", st$method) else "", "\"; source(\"run_all.R\")")
  }
}
print(timing)
res <- Sys.getenv("ARCH_RESULTS", "results")
write.csv(timing, file.path(res, "logs", "pipeline_timing.csv"), row.names = FALSE)
message("Pipeline complete. Reports: ", paste(file.path(res, methods, "analysis_report.md"), collapse = ", "),
        if (length(methods) == 2) paste(" and", file.path(res, "comparison_missing_data", "MI_vs_CC_summary.md")) else "")
