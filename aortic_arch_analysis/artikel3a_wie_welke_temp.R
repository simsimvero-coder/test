# =============================================================================
# artikel3a_wie_welke_temp.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, non-acute, 01-01-2027
# Which patients received which nadir temperature? Patients WITH circulatory arrest, 2013-2024 and 2018-2024, complete case.
# A: linear mixed model nadir (C) ~ patient and procedure characteristics + random intercept per hospital: difference in nadir per
#    characteristic (C, 95% CI, p) and the share of the variation in nadir that lies between hospitals (ICC), with and without predictors.
# B: logistic (multilevel) models for nadir <=20 C versus >20 C and nadir >25 C versus <=25 C: OR per characteristic.
# No outcomes are used. Output: results/complete_case/paper3a_wie_welke_temp/. Run: source(file.choose()); press Enter between parts.
# =============================================================================
# =============================================================================
# artikel3a_per_graad.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, non-acute, 01-01-2027
# Descriptive table per 1 C band of nadir temperature (<=17, 17.1-18, ..., 29.1-30, >30): number of patients, median duration of
# arrest, median EuroSCORE II, % concomitant CABG/valve, and for every outcome events/n (%). No models. Same population and
# complete-case selection as artikel3a_temperatuur_vergelijkingen_alles.R; 2013-2024 and 2018-2024; with arrest, without arrest, all.
# Part B: type of operation/characteristics per band (arrest only) with p across bands and p 20.1-25 vs 25.1-28.
# Output: results/complete_case/paper3a_per_graad/resultaten_per_graad.txt. Run: source(file.choose()); press Enter between parts.
# =============================================================================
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
suppressMessages(library(data.table)); options(width = 150)
SUB <- "paper3a_wie_welke_temp"; HERC_MIN <- 5; BREEDTE <- 140; MIN_GRP <- 20
log_msg("Start artikel3a_wie_welke_temp")
d0 <- copy(analysis_datasets()[[1]])
if (is.function(getOption("a3g.hook"))) d0 <- getOption("a3g.hook")(d0)   # test option only
need <- c("year", "centrum", "acute", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "renal")
miss <- setdiff(need, names(d0)); if (length(miss)) stop("variabele(n) niet in de data: ", paste(miss, collapse = ", "), ". Er is niets geschreven.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0 <- d0[acute %in% 0L]
d0[, jaar_c := year - 2018L]   # operation year (linear), centred at 2018
d0[, `:=`(conc = as.integer(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)), arrest = as.integer(circ_arrest_b),
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)))]
d0[, herc := as.integer(arrest %in% 0L & !is.na(ca_min) & ca_min > HERC_MIN)]; N_HERC <- sum(d0$herc); d0[herc == 1L, arrest := 1L]
d0[, cadur := fifelse(arrest %in% 1L & !is.na(ca_min) & ca_min > 0, as.numeric(ca_min), NA_real_)]
d0[, dur10 := fifelse(arrest %in% 0L, 0, cadur / 10)]   # duration of circulatory arrest per 10 min (0 without arrest; NA if arrest duration unknown)
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
STK <- if ("stroke_comp" %in% names(d0)) "stroke_comp" else "stroke_def"
if (!"stroke_any" %in% names(d0)) d0[, stroke_any := get(STK)]
compo <- function(cols) { m <- as.matrix(d0[, cols, with = FALSE]); apply(m, 1, function(r) if (any(r == 1, na.rm = TRUE)) 1L else if (anyNA(r)) NA_integer_ else 0L) }
d0[, operm := compo(c("dzh", "d30"))]
if ("delirium" %in% names(d0)) d0[, delier := fifelse(year >= 2022L, suppressWarnings(as.integer(as.character(delirium))), NA_integer_)]   # registered from 1 July 2022
CMAJ <- intersect(c("stroke_any", "renal", "gi"), names(d0)); d0[, comp_major := compo(CMAJ)]
# groups: no arrest (any temperature) versus arrest by nadir temperature
GL <- c("geen stilstand", "stilstand <=20 C", "stilstand 20.1-25 C", "stilstand 25.1-30 C", "stilstand >30 C")
d0[, grp := factor(fcase(arrest %in% 0L, GL[1], arrest %in% 1L & temp_min <= 20, GL[2], arrest %in% 1L & temp_min <= 25, GL[3],
                         arrest %in% 1L & temp_min <= 30, GL[4], arrest %in% 1L & temp_min > 30, GL[5], default = NA_character_), GL)]
OUTA <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", operm = "Operatieve sterfte (ziekenhuis of 30 dagen)",
          d1y = "Eenjaarssterfte (operaties t/m laatste jaar met follow-up)", renal = "Nierfalen",
          gi = "GI-complicatie (NHR: type onbekend, GI-bloeding of overig; darmischemie niet apart geregistreerd)", stroke_any = "Beroerte (elk)",
          rethor = "Interventie voor bloeding/tamponade binnen 30 dagen (incl. percutaan)", delier = "Delier (alleen operaties vanaf 2022)")
OUTA <- OUTA[names(OUTA) %in% names(d0)]; D1Y_LAST <- CONFIG$d1y_last_year

suppressMessages(library(lme4)); BREEDTE <- 140; OUT <- character(0)
P <- function(...) { for (l in c(...)) { ind <- nchar(l) - nchar(sub("^ +", "", l)); w <- strwrap(l, width = BREEDTE, indent = ind, exdent = ind + 4); if (!length(w)) w <- ""; OUT <<- c(OUT, w); cat(w, sep = "\n") } }
pauze <- function() if (interactive()) invisible(readline("Foto's gemaakt? Druk op Enter voor het volgende deel: "))
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
num <- function(v) suppressWarnings(as.numeric(as.character(v)))
PRED <- c(age10 = "leeftijd (per 10 jaar)", female = "vrouw", es2log = "EuroSCORE II (per verdubbeling)", redo = "redo", nonelective = "urgent",
          conc = "CABG/klep", root_inv = "wortel", desc_inv = "descendens", hybrid_fet = "hybride", other_cardiac = "overige hartchirurgie",
          endocarditis_b = "endocarditis", jaar_c = "operatiejaar (per jaar)")
d0[, es2log := log2(100 * plogis(logit_es2))]
PRED <- PRED[names(PRED) %in% names(d0)]
P(sprintf("ARTIKEL 3a - WIE KREEG WELKE NADIRTEMPERATUUR? - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "Alleen patienten MET circulatiestilstand; complete case. Geen uitkomsten gebruikt.",
  sprintf("Kenmerken: %s.", paste(PRED, collapse = ", ")),
  "DEEL A: lineair multilevel model nadir (C) ~ kenmerken + random intercept ziekenhuis: verschil in nadir (C) per kenmerk (positief = warmer gekoeld).",
  "ICC = deel van de variatie in nadir dat tussen ziekenhuizen ligt (leeg model en na correctie voor de kenmerken).",
  "DEEL B: logistisch multilevel model nadir <=20 C (vs >20) en nadir >25 C (vs <=25): OR per kenmerk.", "")
for (p0 in c(min(CONFIG$study_years), 2018L)) { lab <- sprintf("%d-%d", p0, max(CONFIG$study_years))
  xa <- d0[year >= p0 & year <= max(CONFIG$study_years) & arrest %in% 1L]
  for (v in names(PRED)) xa[, (v) := num(get(v))]
  x <- xa[complete.cases(xa[, c(names(PRED), "centrum", "temp_min"), with = FALSE])]; x[, centrum := droplevels(factor(centrum))]
  P(sprintf("==== DEEL A. VERSCHIL IN NADIR PER KENMERK (%s; %d van %d patienten met stilstand; %d ziekenhuizen) ====", lab, nrow(x), nrow(xa), uniqueN(x$centrum)))
  m0 <- lmer(temp_min ~ 1 + (1 | centrum), x); m1 <- lmer(as.formula(paste("temp_min ~", paste(names(PRED), collapse = " + "), "+ (1 | centrum)")), x)
  icc <- function(m) { v <- as.data.frame(VarCorr(m))$vcov; v[1] / sum(v) }
  b <- fixef(m1); se <- sqrt(diag(as.matrix(vcov(m1)))); z <- b / se
  for (v in names(PRED)) P(sprintf("  %s: %+.2f C (%.2f tot %.2f) p %s", PRED[[v]], b[v], b[v] - 1.96 * se[v], b[v] + 1.96 * se[v], fp(2 * pnorm(-abs(z[v])))))
  P(sprintf("  Gemiddelde nadir %.1f C (SD %.1f). ICC ziekenhuis: leeg model %.2f; met kenmerken %.2f. Spreiding ziekenhuisgemiddelden (ruw): %.1f tot %.1f C.",
            mean(x$temp_min), sd(x$temp_min), icc(m0), icc(m1), min(x[, mean(temp_min), by = centrum]$V1), max(x[, mean(temp_min), by = centrum]$V1)))
  r2 <- 1 - sum(residuals(lm(as.formula(paste("temp_min ~", paste(names(PRED), collapse = " + "))), x))^2) / sum((x$temp_min - mean(x$temp_min))^2)
  r2c <- 1 - sum(residuals(lm(as.formula(paste("temp_min ~", paste(names(PRED), collapse = " + "), "+ centrum")), x))^2) / sum((x$temp_min - mean(x$temp_min))^2)
  P(sprintf("  Verklaarde variatie (R2, gewone regressie): alleen kenmerken %.2f; kenmerken + ziekenhuis %.2f.", r2, r2c), ""); pauze()
  P(sprintf("==== DEEL B. KANS OP DIEP (<=20 C) EN WARM (>25 C) KOELEN PER KENMERK (%s) ====", lab))
  for (uit in list(list(l = "nadir <=20 C", f = x$temp_min <= 20), list(l = "nadir >25 C", f = x$temp_min > 25))) {
    x[, Y := as.integer(uit$f)]
    m <- suppressMessages(glmer(as.formula(paste("Y ~", paste(names(PRED), collapse = " + "), "+ (1 | centrum)")), x, binomial, control = glmerControl(optimizer = "bobyqa")))
    b <- fixef(m); se <- sqrt(diag(as.matrix(vcov(m, use.hessian = FALSE))))
    P(sprintf("  %s (%d/%d = %.1f%%):", uit$l, sum(x$Y), nrow(x), 100 * mean(x$Y)))
    for (v in names(PRED)) P(sprintf("    %s: OR %.2f (%.2f-%.2f) p %s", PRED[[v]], exp(b[v]), exp(b[v] - 1.96 * se[v]), exp(b[v] + 1.96 * se[v]), fp(2 * pnorm(-abs(b[v] / se[v]))))) }
  P(""); pauze() }
f_out <- file.path(out_dir(SUB), "resultaten_wie_welke_temp.txt"); writeLines(OUT, f_out); cat("\nKLAAR. Resultaten ook in:", normalizePath(f_out), "\n")
