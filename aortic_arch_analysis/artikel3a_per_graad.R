# =============================================================================
# artikel3a_per_graad.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, non-acute, 01-01-2027
# Descriptive table per 1 C band of nadir temperature (<=17, 17.1-18, ..., 29.1-30, >30): number of patients, median duration of
# arrest, median EuroSCORE II, % concomitant CABG/valve, and for every outcome events/n (%). No models. Same population and
# complete-case selection as artikel3a_temperatuur_vergelijkingen_alles.R; 2013-2024 and 2018-2024; with arrest, without arrest, all.
# Part B: type of operation/characteristics per band (arrest only) with p across bands and p 20.1-25 vs 25.1-28.
# Part C: 'clean' group per band: arrest, no CABG/valve, root, descending, hybrid, other cardiac surgery or endocarditis.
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
SUB <- "paper3a_per_graad"; HERC_MIN <- 5; BREEDTE <- 140; MIN_GRP <- 20
log_msg("Start artikel3a_per_graad")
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

BREEDTE <- 140; OUT <- character(0)
P <- function(...) { for (l in c(...)) { ind <- nchar(l) - nchar(sub("^ +", "", l)); w <- strwrap(l, width = BREEDTE, indent = ind, exdent = ind + 4); if (!length(w)) w <- ""; OUT <<- c(OUT, w); cat(w, sep = "\n") } }
BL <- c("<=17", sprintf("%d.1-%d", 17:29, 18:30), ">30")
band <- function(t) { mid <- sprintf("%d.1-%d", as.integer(ceiling(t)) - 1L, as.integer(ceiling(t))); factor(fifelse(t <= 17, BL[1], fifelse(t > 30, BL[length(BL)], mid)), BL) }
KORT <- c(dzh = "zh-sterfte", d30 = "30d-sterfte", operm = "operatieve sterfte", d1y = "1j-sterfte", renal = "nierfalen", gi = "GI", stroke_any = "beroerte",
          rethor = "bloeding", delier = "delier")
cell <- function(z, v) { y <- z[[v]]; if (v == "d1y") y <- y[z$year <= D1Y_LAST]; y <- y[!is.na(y)]; if (!length(y)) "-" else sprintf("%d/%d (%.1f%%)", sum(y == 1), length(y), 100 * mean(y == 1)) }
pauze <- function() if (interactive()) invisible(readline("Foto's gemaakt? Druk op Enter voor het volgende deel: "))
P(sprintf("ARTIKEL 3a - UITKOMSTEN PER GRAAD NADIRTEMPERATUUR - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "Alleen beschrijvend (geen modellen). Banden: <=17, 17.1-18, ..., 29.1-30, >30 C (zelfde grenzen als de drempels >X vs <=X). Complete case zoals in de vergelijkingsscripts.",
  "Per band: n | mediane duur stilstand (min) | mediane EuroSCORE II (%) | % CABG/klep | per uitkomst events/n (%). Eenjaarssterfte alleen operaties t/m laatste jaar met follow-up; delier alleen vanaf 2022.", "")
for (p0 in c(min(CONFIG$study_years), 2018L)) { lab <- sprintf("%d-%d", p0, max(CONFIG$study_years))
  xa <- d0[year >= p0 & year <= max(CONFIG$study_years) & !is.na(arrest)]
  x <- xa[complete.cases(xa[, c("age10", "female", "logit_es2", "redo", "centrum", "temp_min"), with = FALSE])]; x[, bd := band(temp_min)]
  for (pop in list(list(l = "met stilstand", s = x$arrest == 1L), list(l = "zonder stilstand", s = x$arrest == 0L), list(l = "alle patienten", s = rep(TRUE, nrow(x))))) {
    xs <- x[pop$s]
    P(sprintf("==== %s, %s (n %d) ====", lab, toupper(pop$l), nrow(xs)))
    for (b in BL) { z <- xs[bd == b]; if (!nrow(z)) { P(sprintf("  %s C: n 0", b)); next }
      P(sprintf("  %s C: n %d | duur %s | ES II %.1f | CABG/klep %.0f%% | %s", b, nrow(z), if (all(is.na(z$cadur))) "-" else sprintf("%.0f", median(z$cadur, na.rm = TRUE)),
                median(100 * plogis(z$logit_es2)), 100 * mean(z$conc == 1, na.rm = TRUE), paste(sprintf("%s %s", KORT[names(OUTA)], sapply(names(OUTA), function(v) cell(z, v))), collapse = " | "))) }
    P(""); pauze() } }
# ---- DEEL B: kenmerken / type ingreep per graad (alleen met stilstand), met p over de banden ----------------
PV <- c(conc = "CABG/klep", conc_cabg = "CABG", aortic_valve = "aortaklep", root_inv = "wortel", asc_inv = "ascendens", desc_inv = "descendens",
        hybrid_fet = "hybride", other_cardiac = "overige hartchir.", redo = "redo", nonelective = "urgent", female = "vrouw", endocarditis_b = "endocarditis")
PV <- PV[names(PV) %in% names(d0)]
pband <- function(z, g) { ok <- !is.na(z) & !is.na(g); tb <- table(droplevels(g[ok]), z[ok] == 1); if (ncol(tb) < 2) return(NA)
  tryCatch(if (min(suppressWarnings(chisq.test(tb))$expected) < 5) fisher.test(tb, simulate.p.value = TRUE, B = 5000)$p.value else chisq.test(tb)$p.value, error = function(e) NA) }
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
CLEAN <- intersect(c("conc", "root_inv", "desc_inv", "hybrid_fet", "other_cardiac", "endocarditis_b"), names(d0))
for (p0 in c(min(CONFIG$study_years), 2018L)) { lab <- sprintf("%d-%d", p0, max(CONFIG$study_years))
  xa <- d0[year >= p0 & year <= max(CONFIG$study_years) & arrest %in% 1L]
  x <- xa[complete.cases(xa[, c("age10", "female", "logit_es2", "redo", "centrum", "temp_min"), with = FALSE])]; x[, bd := band(temp_min)]
  P(sprintf("==== DEEL B. TYPE INGREEP EN KENMERKEN PER GRAAD, MET STILSTAND (%s; n %d) ====", lab, nrow(x)),
    "Per variabele: aantal/n (%) per band; p = chi-kwadraat (of Fisher, gesimuleerd) over alle banden; daarnaast p met alleen banden 20.1-25 vs 25.1-28.")
  for (v in names(PV)) { z <- suppressWarnings(as.numeric(as.character(x[[v]])))
    cells <- sapply(BL, function(b) { a <- z[x$bd == b]; a <- a[!is.na(a)]; if (!length(a)) "-" else sprintf("%s %d/%d (%.0f%%)", b, sum(a == 1), length(a), 100 * mean(a == 1)) })
    mid <- x$bd %in% BL[5:12]; g2 <- factor(ifelse(x$bd %in% BL[5:9], "20.1-25", "25.1-28"))[mid]
    P(sprintf("  %s: %s | p alle banden %s | p 20.1-25 vs 25.1-28 %s", PV[[v]], paste(cells, collapse = " | "), fp(pband(z, x$bd)), fp(pband(z[mid], g2)))) }
  z <- 100 * plogis(x$logit_es2); P(sprintf("  EuroSCORE II mediaan per band: %s | p (Kruskal-Wallis) %s", paste(sapply(BL, function(b) { a <- z[x$bd == b]; if (!length(a)) sprintf("%s -", b) else sprintf("%s %.1f", b, median(a)) }), collapse = " | "),
                                    fp(tryCatch(kruskal.test(z ~ droplevels(x$bd))$p.value, error = function(e) NA))), "")
  pauze()
  # ---- DEEL C: 'schone' groep: geisoleerde boog met stilstand (geen CABG/klep, wortel, descendens, hybride, overige hartchir., endocarditis) ----
  cl <- x[Reduce(`&`, lapply(CLEAN, function(v) { z <- suppressWarnings(as.numeric(as.character(x[[v]]))); !is.na(z) & z == 0 }))]
  P(sprintf("==== DEEL C. SCHONE GROEP PER GRAAD, MET STILSTAND (%s): zonder %s (n %d van %d) ====", lab, paste(PV[CLEAN[CLEAN %in% names(PV)]], collapse = ", "), nrow(cl), nrow(x)))
  for (b in BL) { z <- cl[bd == b]; if (!nrow(z)) { P(sprintf("  %s C: n 0", b)); next }
    P(sprintf("  %s C: n %d | duur %s | ES II %.1f | %s", b, nrow(z), if (all(is.na(z$cadur))) "-" else sprintf("%.0f", median(z$cadur, na.rm = TRUE)),
              median(100 * plogis(z$logit_es2)), paste(sprintf("%s %s", KORT[names(OUTA)], sapply(names(OUTA), function(v) cell(z, v))), collapse = " | "))) }
  P(""); pauze() }
f_out <- file.path(out_dir(SUB), "resultaten_per_graad.txt"); writeLines(OUT, f_out); cat("\nKLAAR. Resultaten ook in:", normalizePath(f_out), "\n")
