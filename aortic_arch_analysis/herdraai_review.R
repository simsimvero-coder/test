# =============================================================================
# herdraai_review.R - reruns the scripts changed after the review of v36:
#   volume.R (per definition): one-year mortality in section 8 restricted to operations up to
#     2023; monotone curve criterion; Satterthwaite df reported.
#   temperatuur_uitkomst.R (per definition): Satterthwaite intervals for the spline contrasts;
#     df and number of informative centres for the main model.
#   temperatuur_sec.R: df and informative centres.
#   knikpunt_check.R: bootstrap under the linear null model.
#   temp_arrest.R (new): temperature and outcome with and without circulatory arrest.
# Each script runs in a fresh R process; a failing script does not stop the others.
# Use in RGui:  source(file.choose())  and choose this file.
#   SNEL <- TRUE before sourcing skips volume.R (the slow one).
# =============================================================================
local({ of <- NULL; for (i in rev(seq_len(sys.nframe()))) { of <- sys.frame(i)$ofile; if (!is.null(of)) break }
  if (!is.null(of) && file.exists(file.path(dirname(normalizePath(of)), "run_all.R"))) setwd(dirname(normalizePath(of))) })
if (!file.exists(file.path("R", "00_config.R"))) stop("Projectmap niet gevonden: zet dit bestand in de map met run_all.R")
Sys.setenv(ARCH_METHODS = "complete_case", ARCH_MISSING = "complete_case", ARCH_VOLUME_BOOT = Sys.getenv("ARCH_VOLUME_BOOT", "500"))
.snel <- exists("SNEL", envir = globalenv()) && isTRUE(get("SNEL", envir = globalenv()))
if (exists("SNEL", envir = globalenv())) rm("SNEL", envir = globalenv())
.jobs <- rbind(data.frame(script = c("temp_arrest.R", "knikpunt_check.R", "temperatuur_sec.R"), def = "D1", stringsAsFactors = FALSE),
               expand.grid(script = c("temperatuur_uitkomst.R", if (!.snel) "volume.R"), def = c("D1", "D2", "D3"), stringsAsFactors = FALSE))
dir.create(file.path("results", "logs"), recursive = TRUE, showWarnings = FALSE)
.st <- character(nrow(.jobs))
for (.i in seq_len(nrow(.jobs))) {
  Sys.setenv(ARCH_GROUPDEF = .jobs$def[.i])
  .lg <- file.path("results", "logs", paste0("review_", sub("\\.R$", "", .jobs$script[.i]), "_", .jobs$def[.i], ".log"))
  cat("\n(", .i, "/", nrow(.jobs), ") ", .jobs$script[.i], " [", .jobs$def[.i], "] ... ", sep = ""); flush.console()
  .t <- Sys.time(); .rc <- system2(file.path(R.home("bin"), "Rscript"), shQuote(.jobs$script[.i]), stdout = .lg, stderr = .lg)
  .st[.i] <- if (.rc == 0) "ok" else paste0("FAILED (exit ", .rc, ")")
  cat(.st[.i], " (", round(as.numeric(difftime(Sys.time(), .t, units = "mins")), 1), " min)\n", sep = "")
  if (.rc != 0) cat(tail(readLines(.lg, warn = FALSE), 6), sep = "\n")
}
cat("\n============ KLAAR ============\n"); print(cbind(.jobs, status = .st), row.names = FALSE)
