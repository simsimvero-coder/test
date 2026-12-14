# =============================================================================
# artikel3_delier.R  (standalone; run after run_all.R)   Paper 3.
# Delirium (variable delier; recorded only from handbook v22.2.0, operations from July 2022):
# the same analyses as artikel3_mediatie_curven.R (A strategy contrasts S6/S5, B curves per degree
# and per minute with OR vs 20 C / 24 C / 30 min, C duration groups), four ways (naive, CR2, centre
# fixed effect, centre fixed effect + CR2 = MAIN), groups D1 (acute, non-acute), without and with
# concomitant surgery; operations 2022-2024 only; records without a delirium value are excluded
# (complete case). No mediation. Output: results/complete_case/paper3_delier/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
if (!file.exists("artikel3_mediatie_curven.R")) stop("artikel3_mediatie_curven.R must be in the project folder: ", getwd())
.old <- options(a3.delier = TRUE)
tryCatch(source("artikel3_mediatie_curven.R", encoding = "UTF-8"), finally = options(.old))
