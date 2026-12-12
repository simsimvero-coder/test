# Builds artikel2_strikt.R: one file with volume.R and knikpunt_check.R for the strict cohort of paper 2.
import pathlib
root = pathlib.Path(__file__).resolve().parent.parent
scripts = ["volume.R", "knikpunt_check.R", "artikel2_extra.R"]
head = r'''# =============================================================================
# artikel2_strikt.R - ONE file: paper 2 (volume and outcome) in the STRICT cohort,
# i.e. without patients who also had coronary artery bypass grafting or mitral,
# tricuspid or pulmonary valve surgery. Centre volume is counted over these same
# isolated arch operations (ARCH_VOL_ALL=1 before sourcing: over all arch operations). It contains volume.R and knikpunt_check.R, writes them into
# the project folder (an existing, different version is first copied to the folder
# oude_scripts_<date>), runs each in a fresh R process and puts the overviews together
# in artikel2_strikt_resultaten.txt.
#   1. volume.R          D1 (primary definition)
#   2. knikpunt_check.R  breakpoint: leave-one-centre-out, bootstrap under the linear null
#   3. artikel2_extra.R  2013-2024, non-acute volume as predictor for acute, absolute risks
#   4. volume.R          D2          5. volume.R  D3     (sensitivity definitions)
# The results file starts with a short summary (SAMENVATTING).
# Earlier results in the full cohort are NOT overwritten (they stay in volume_D1 and volume_strict_D1 etc.).
# Needs: the v36 project folder in which run_v36.R has been run (data/derived exists).
# Use in RGui:   source(file.choose())   and choose this file.
#   SNEL <- TRUE     before sourcing: only steps 1 to 3 (definition D1)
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
cat("==== Artikel 2 in het strikte cohort ====\nProjectmap:", getwd(), "\n")
Sys.setenv(ARCH_STRICT = "1", ARCH_METHODS = "complete_case", ARCH_MISSING = "complete_case", ARCH_VOLUME_BOOT = Sys.getenv("ARCH_VOLUME_BOOT", "500"))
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
.na_jobs <- data.frame(script = c("volume.R", "knikpunt_check.R", "artikel2_extra.R", if (!.na_snel) c("volume.R", "volume.R")),
                       def = c("D1", "D1", "D1", if (!.na_snel) c("D2", "D3")), stringsAsFactors = FALSE)
dir.create(file.path("results", "logs"), recursive = TRUE, showWarnings = FALSE)
.na_md5 <- unname(tools::md5sum(file.path("data", "derived", "cohort.rds")))
.na_st <- character(nrow(.na_jobs)); .na_min <- numeric(nrow(.na_jobs))
for (.i in seq_len(nrow(.na_jobs))) {
  .s <- .na_jobs$script[.i]; .d <- .na_jobs$def[.i]; .tag <- paste0(sub("\\.R$", "", .s), "_", .d)
  .done <- file.path("results", "logs", paste0("strikt_done_", .tag, ".txt")); .lg <- file.path("results", "logs", paste0("strikt_", .tag, ".log"))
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
.na_pat <- "(volume_extra|breakpoint_check_isolated|volume_isolated_D[123])[/\\\\]overzicht.*\\.txt$"
.na_all <- list.files("results", pattern = "^overzicht.*\\.txt$", recursive = TRUE, full.names = TRUE)
.na_all <- sort(.na_all[grepl(.na_pat, .na_all)])
.na_out <- "artikel2_strikt_resultaten.txt"
# ---- short summary (definition D1, volume = operations in the same group per centre per year) ---------
.na_sum <- tryCatch({
  suppressMessages(library(data.table)); .ow <- options(width = 200); rd <- function(...) { f <- file.path(...); if (file.exists(f)) fread(f) else NULL }
  vd <- file.path("results", "complete_case", "volume_isolated_D1"); bd <- file.path("results", "breakpoint_check_isolated")
  lab <- c(opmort = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", ftr = "Failure to rescue")
  VOL <- "Centre-year volume, same group"; f2 <- function(a, b, c) ifelse(is.na(a), "-", sprintf("%.2f (%.2f-%.2f)", a, b, c)); fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
  ord <- function(x) x[order(match(group, c("Acute", "Non-acute", "Elective")), match(outcome, names(lab)))]
  pr <- function(x) if (is.null(x) || !nrow(x)) "(nog niet beschikbaar)" else capture.output(print(x, nrows = 200, row.names = FALSE, class = FALSE))
  ex <- rd(vd, "strict_cohort_exclusions.csv"); li <- rd(vd, "linear_models.csv"); sp <- rd(vd, "spline_tests.csv"); sg <- rd(vd, "segmented_model.csv"); bc <- rd(bd, "C_bootstrap_linear_null.csv")
  t1 <- if (!is.null(ex)) ex[, .(Groep = group, Patienten = patients, `Buiten analyse` = left_out, `%` = pct_left_out, Geanalyseerd = analysed)]
  t2 <- if (!is.null(li)) ord(li[volume == VOL & outcome %in% names(lab)])[, .(Groep = group, Uitkomst = lab[outcome], n, Overl. = events,
          `%` = sprintf("%.1f", 100 * events / n), `OR per 10 (hoofd)` = f2(or_per_10, lower, upper), P = fp(p_cr2),
          `Random intercept` = f2(or_per_10_ri, ri_lower, ri_upper), `P ` = fp(ri_p), `Zonder centrum` = f2(or_per_10, naive_lower, naive_upper), `P  ` = fp(p_naive_centre_ignored))]
  t3 <- if (!is.null(sg)) { x <- sg[volume == VOL & outcome %in% names(lab)]
    if (!is.null(sp)) x <- merge(x, sp[volume == VOL & knots == 3, .(group, outcome, p_nl = p_nonlinear_cr2)], by = c("group", "outcome"), all.x = TRUE) else x[, p_nl := NA_real_]
    if (!is.null(bc)) x <- merge(x, bc[definition == "D1", .(group, outcome, pb = p_bootstrap_linear_null, pb0 = p_bootstrap_centre_ignored)], by = c("group", "outcome"), all.x = TRUE) else x[, `:=`(pb = NA_real_, pb0 = NA_real_)]
    ord(x)[, .(Groep = group, Uitkomst = lab[outcome], `Niet-lin. P` = fp(p_nl), `Knikpunt` = sprintf("%.0f (%.0f-%.0f)", breakpoint, bp_low, bp_high),
               `OR/10 onder knik` = f2(or_per_10_below, below_lower, below_upper), `OR/10 boven knik` = f2(or_per_10_above, above_lower, above_upper),
               `Knik P` = fp(pb), `Knik P zonder centrum` = fp(pb0), `Davies P` = fp(p_davies))] }
  c(strrep("=", 110), "SAMENVATTING ARTIKEL 2 - volume en uitkomst, 2018-2024", strrep("=", 110),
    "Cohort: geisoleerde boogoperaties (zonder CABG of mitralis-, tricuspidalis- of pulmonalisklepchirurgie).",
    "Groepen: definitie D1 (acuut = spoed/redding of dissectiecode; niet-acuut = de rest).",
    "Volume: aantal van deze operaties in dezelfde groep, per centrum per jaar. OR per 10 = per 10 operaties per jaar meer.",
    "Gecorrigeerd voor leeftijd, geslacht, EuroSCORE II, eerdere hartoperatie en jaar. Eenjaarssterfte: operaties t/m 2023.", "",
    "---- 1. Cohort ----", pr(t1), "",
    "---- 2. Rechtlijnig verband: wordt de sterfte lager bij meer volume? (OR onder 1 = lagere sterfte) ----",
    "     Hoofdanalyse = rekening gehouden met de centra (CR2). Daarnaast: random intercept per centrum, en centrum genegeerd.", pr(t2), "",
    "---- 3. Vorm van het verband: is er een knik? ----",
    "     Knik P = hoofdtoets (rekening gehouden met centrum). Operatieve sterfte = in het ziekenhuis of binnen 30 dagen.",
    "     Knikpunt met 95%-interval; de intervallen van de OR gelden gegeven het geschatte knikpunt.", pr(t3), "",
    "Meer detail (2013-2024, niet-acuut volume als voorspeller voor acuut, absolute risico's) staat in het eerste overzicht hieronder.", "", "")
}, error = function(e) c("SAMENVATTING niet gemaakt: ", conditionMessage(e), ""))
writeLines(c(paste("Artikel 2, strikt cohort -", format(Sys.time(), "%Y-%m-%d %H:%M")), "", .na_sum,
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
(root / "artikel2_strikt.R").write_text("".join(parts))
print("written", sum(len(p) for p in parts), "characters")
