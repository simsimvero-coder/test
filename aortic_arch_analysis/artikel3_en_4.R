# =============================================================================
# artikel3_en_4.R  (standalone; run after run_all.R)
# Runs, in one go:
#   1. artikel3_correctie_stilstand.R  (paper 3: temperature adjusted for circulatory arrest,
#      arrest duration adjusted for temperature, CR2 and naive, splines, curves,
#      re-intervention check)
#   2. artikel4_scp_telling.R          (paper 4: selective cerebral perfusion in acute type A
#      dissection, counts)
#   3. artikel4_scp_analyse.R          (paper 4: research questions 1-3: use of SCP, SCP and
#      outcome, SCP and perfusion strategy including mediation)
# Each script writes its own output folder; all overviews are also combined in
# results/complete_case/artikel3_en_4/overzicht_artikel3_en_4.txt
# If one script stops with an error, the other still runs and the error is reported.
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
SCRIPTS <- c("artikel3_correctie_stilstand.R", "artikel4_scp_telling.R", "artikel4_scp_analyse.R")
OVERVIEWS <- c(file.path("paper3_arrest_adjusted", "overzicht_artikel3_correctie_stilstand.txt"),
               file.path("paper4_scp_counts", "overzicht_artikel4_scp.txt"),
               file.path("paper4_scp_analysis", "overzicht_artikel4_scp_analyse.txt"))
miss <- SCRIPTS[!file.exists(SCRIPTS)]
if (length(miss)) stop("Put these script(s) in the project folder first: ", paste(miss, collapse = ", "), ". Nothing was run.")
status <- character()
for (s in SCRIPTS) {
  t0 <- Sys.time(); cat("\n==========", s, "==========\n")
  env <- new.env(); env$file.show <- function(...) invisible(NULL)   # only the combined overview is opened
  r <- tryCatch({ source(s, local = env, echo = FALSE); "ok" }, error = function(e) paste("FOUT:", conditionMessage(e)))
  status <- c(status, sprintf("%-34s %s (%.1f min)", s, r, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
source("R/00_config.R"); source("R/functions.R")
out <- c(sprintf("ARTIKEL 3 EN 4 - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "", "STATUS", status, "")
for (i in seq_along(OVERVIEWS)) {
  f <- file.path(out_dir(dirname(OVERVIEWS[i])), basename(OVERVIEWS[i]))
  out <- c(out, if (file.exists(f)) c(readLines(f), "") else c(paste("Geen uitvoer voor", SCRIPTS[i]), ""))
}
f_out <- file.path(out_dir("artikel3_en_4"), "overzicht_artikel3_en_4.txt")
writeLines(out, f_out); cat("\n", status, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
