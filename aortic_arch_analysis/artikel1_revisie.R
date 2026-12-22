# =============================================================================
# artikel1_revisie.R  (standalone, ONE file; run after run_v36.R / run_all.R)   Paper 1 (national benchmark), revision.
# Answers the co-author feedback of December 2026. Analysis cohort of paper 1 (open arch surgery, 2013-2024, acute and
# non-acute; no new exclusions).
#  A  What is an arch operation in this cohort: aortic approach, bypass, arch pathology codes, segments involved,
#     FET/hybrid, pathology group, by presentation (counts and %, with 95% CI).
#  B  BENCHMARK: every outcome with 95% CI, by presentation and overall, 2013-2024 and 2018-2024: events/N, % with
#     Wilson 95% CI and with a centre-bootstrap 95% CI (clustering within centres); length of stay median with 95% CI.
#  C  Survival with 95% CI: Kaplan-Meier at 30 days, 1, 3 and 5 years; 5-year survival conditional on 30-day survival;
#     relative survival (Ederer II) read from the pipeline results (07_population), when present.
#  D  LOW-RISK BENCHMARK (non-acute): composition of the non-acute group (redo, urgent, concomitant valve, CABG, other)
#     with 95% CI, and outcomes with 95% CI in
#       L1 elective, primary (no previous cardiac surgery), isolated (no concomitant valve incl. aortic valve, CABG or
#          other cardiac surgery)
#       L2 as L1, but aortic valve surgery allowed (root/valve often integral to proximal repair)
#       L3 elective and primary, concomitant surgery allowed
#     plus trends: by period (2013-2016, 2017-2020, 2021-2024) and odds ratio per year (unadjusted and adjusted for age,
#     sex and EuroSCORE II; CR2, Satterthwaite), 2013-2024 and 2018-2024.
#  E  ACUTE TYPE A DISSECTION (pathology acute dissection), for comparison with Timmermans et al. (ICVTS 2025;
#     2018-2021): number per year and per million inhabitants (Poisson, rate ratio per year), in-hospital and 30-day
#     mortality per year with 95% CI, odds ratio per year 2018-2021, 2018-2024 and 2013-2024 (unadjusted and adjusted).
# Complete case per analysis. No centre is named or ranked.
# Output: results/complete_case/benchmark_revisie/  (CSV and kern_artikel1_revisie.txt)
# Run in RGui: source(file.choose()) and choose this file.
# =============================================================================
# ---- find the project folder: the folder with R/00_config.R AND data/derived/cohort.rds (where run_v36.R has run) ----
.zoek <- function(d) {
  if (is.null(d) || is.na(d) || !nzchar(d) || !dir.exists(d)) return(NULL)
  d <- normalizePath(d, winslash = "/", mustWork = FALSE); up <- d
  for (.k in 1:3) up <- c(up, dirname(up[length(up)]))
  ok <- function(z) file.exists(file.path(z, "R", "00_config.R")) & file.exists(file.path(z, "data", "derived", "cohort.rds"))
  for (u in unique(up)) if (ok(u)) return(u)
  hit <- character(0)
  for (u in unique(up)[1:min(3, length(unique(up)))]) {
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
suppressMessages({ library(data.table); library(survival) })
if (!requireNamespace("clubSandwich", quietly = TRUE)) stop("Pakket clubSandwich ontbreekt.")
SUB <- "benchmark_revisie"; options(width = 200); set.seed(CONFIG$seed); NB <- 2000
P1 <- max(CONFIG$study_years); P0 <- min(CONFIG$study_years); D1Y_LAST <- CONFIG$d1y_last_year
log_msg("Start artikel1_revisie")
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])
need <- c("acute", "centrum", "year", "dzh", "d30", "d1y", "stroke_def", "stroke_nodef", "renal", "gi", "time_d", "status", "age", "female", "logit_es2", "prior_cs", "urgentie")
miss <- setdiff(need, names(d0)); if (length(miss)) stop("Variabele(n) niet in de data: ", paste(miss, collapse = ", "), ". Niets geschreven.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
has <- function(v) v %in% names(d0)
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
d0[, `:=`(grp = fcase(acute %in% 1L, "Acute", acute %in% 0L, "Non-acute", default = NA_character_), centrum = as.character(centrum))]
d0 <- d0[!is.na(grp)]
if (!has("comp_primary")) d0[, comp_primary := any1(dzh, stroke_def, stroke_nodef, renal, gi)]
if (!has("major_compl")) d0[, major_compl := any1(stroke_def, renal, gi)]
d0[, ftr := fifelse(major_compl %in% 1, dzh, NA_integer_)]
d0[, stroke_any2 := any1(stroke_def, stroke_nodef)]
VALVES <- intersect(c("aortic_valve", "aklepchir", "mklepchir", "tklepchir", "pklepchir"), names(d0))
d0[, `:=`(valve_any = as.integer(Reduce(`|`, lapply(VALVES, function(v) is1(get(v))))),
          valve_noav = as.integer(Reduce(`|`, lapply(intersect(VALVES, c("mklepchir", "tklepchir", "pklepchir")), function(v) is1(get(v))))),
          cabg = as.integer(is1(if (has("conc_cabg")) conc_cabg else NA)), other = as.integer(if (has("other_cardiac")) is1(other_cardiac) else FALSE),
          redo = as.integer(is1(prior_cs)), urgent = as.integer(urgentie %in% 20), elective = as.integer(urgentie %in% 10))]
OUTS <- c(comp_primary = "Primair samengesteld (sterfte zh, beroerte, nierfalen, GI)", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte (t/m 2023)",
          stroke_def = "Beroerte met restverschijnselen", stroke_nodef = "Beroerte zonder restverschijnselen / TIA", stroke_any2 = "Beroerte totaal",
          renal = "Nierfalen", gi = "Gastro-intestinale complicatie", vent24 = "Beademing >24 uur", reintub = "Reintubatie", icu_readm = "Heropname IC",
          major_compl = "Major complicatie", ftr = "Failure to rescue (zh-sterfte na major complicatie)")
OUTS <- OUTS[names(OUTS) %in% names(d0)]
RHS <- covar_terms(c("age", "female", "logit_es2"), specs)

fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sub("^0\\.", ".", sprintf("%.3f", p))))
wil <- function(x, n) { if (!n) return(c(NA, NA, NA)); p <- x / n; z <- 1.96; c0 <- p + z^2 / (2 * n); s <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)); c(p, (c0 - s) / (1 + z^2 / n), (c0 + s) / (1 + z^2 / n)) }
fpc <- function(v) ifelse(is.na(v[1]), "-", sprintf("%.1f (%.1f-%.1f)", 100 * v[1], 100 * v[2], 100 * v[3]))
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
wo <- function(x, name) if (!is.null(x) && nrow(x)) write_out(x, SUB, name)
DIAG <- list(); safe <- function(expr, what) tryCatch(expr, error = function(e) { DIAG[[length(DIAG) + 1]] <<- data.table(Analyse = what, Melding = conditionMessage(e)); NULL })
# proportion with Wilson CI and centre-bootstrap percentile CI
rate_row <- function(d, v, lab) { z <- d[!is.na(get(v))]; if (!nrow(z)) return(NULL); x <- sum(z[[v]]); n <- nrow(z); w <- wil(x, n)
  cs <- z[, .(x = sum(get(v)), n = .N), by = centrum]; bt <- replicate(NB, { i <- sample(nrow(cs), nrow(cs), TRUE); sum(cs$x[i]) / sum(cs$n[i]) })
  data.table(Uitkomst = lab, `Events/N` = sprintf("%d/%d", x, n), `% (Wilson 95% CI)` = fpc(w), `% (centrum-bootstrap 95% CI)` = fpc(c(w[1], quantile(bt, c(.025, .975))))) }
med_row <- function(x, lab) { x <- x[!is.na(x)]; if (length(x) < 10) return(NULL); b <- replicate(NB, median(sample(x, replace = TRUE)))
  data.table(Uitkomst = lab, `Events/N` = sprintf("n=%d", length(x)), `% (Wilson 95% CI)` = sprintf("mediaan %.0f (95%% CI %.0f-%.0f); IQR %.0f-%.0f", median(x), quantile(b, .025), quantile(b, .975), quantile(x, .25), quantile(x, .75)), `% (centrum-bootstrap 95% CI)` = "-") }
bench <- function(d) { d1 <- d; rbindlist(c(lapply(names(OUTS), function(v) rate_row(if (v == "d1y") d1[year <= D1Y_LAST] else d1, v, OUTS[[v]])),
                                             list(if (has("los")) med_row(d$los, "Opnameduur (dagen)")))) }
# odds ratio per calendar year, CR2 Satterthwaite (unadjusted and adjusted for age, sex, EuroSCORE II)
trend <- function(d, v, y0, y1, adj) { z <- d[year >= y0 & year <= y1 & !is.na(get(v))]; if (adj) z <- z[complete.cases(z[, c("age", "female", "logit_es2"), with = FALSE])]
  if (sum(z[[v]]) < 5 || uniqueN(z$year) < 3) return("-")
  z[, yr := year - y0]; m <- glm(as.formula(paste(v, "~ yr", if (adj) paste("+", paste(RHS, collapse = " + ")))), binomial, z)
  r <- tryCatch(clubSandwich::coef_test(m, vcov = "CR2", cluster = z$centrum, test = "Satterthwaite"), error = function(e) NULL); if (is.null(r)) return("-")
  r <- r[r$Coef == "yr", ]; q <- qt(.975, r$df_Satt); sprintf("%.2f (%.2f-%.2f) p %s", exp(r$beta), exp(r$beta - q * r$SE), exp(r$beta + q * r$SE), fp(r$p_Satt)) }

kern <- c(sprintf("ARTIKEL 1 - REVISIE (NATIONALE BENCHMARK) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
          sprintf("Analysecohort artikel 1, %d-%d. Percentages met Wilson-95%% CI en centrum-bootstrap-95%% CI (%d replicaties). Trends: OR per jaar, CR2 (Satterthwaite).", P0, P1, NB), "")

# A. definition of an arch operation
A <- list()
tab <- function(v, lab) if (has(v)) { z <- d0[, .N, by = .(grp, waarde = as.character(get(v)))]; z[, `% (95% CI)` := mapply(function(x, n) fpc(wil(x, n)), N, ave(N, grp, FUN = sum))]
  cbind(Kenmerk = lab, z[order(grp, waarde)]) }
A1 <- rbindlist(Filter(Negate(is.null), list(tab("aotachir_benadering", "Aortachirurgische benadering (code)"), tab("ECC", "Extracorporele circulatie (code)"),
          tab("aortaboog_path", "Pathologie aortaboog (code)"), tab("path3", "Pathologiegroep"), tab("root_inv", "Aortawortel betrokken"), tab("asc_inv", "Ascendens betrokken"),
          tab("desc_inv", "Descendens betrokken"), tab("hybrid_fet", "FET / hybride"), tab("circ_arrest_b", "Circulatiestilstand"))), fill = TRUE)
wo(A1, "A_definitie_boogoperatie")
kern <- c(kern, "A. WAT IS EEN BOOGOPERATIE IN DIT COHORT (per presentatie; % met 95% CI)",
          "   Codes: zie NHR-handboek. Het register heeft geen veld voor hemiboog versus totale boog; de selectie 'boog' is door de NHR gemaakt (incl_cohort).", pr(A1), "")

# B. benchmark
for (pp in list(c(P0, P1), c(2018L, P1))) {
  for (g in c("Non-acute", "Acute", "Alle")) { d <- if (g == "Alle") d0 else d0[grp == g]; d <- d[year >= pp[1] & year <= pp[2]]
    B <- safe(bench(d), "bench"); tg <- sprintf("%s_%d", gsub("-", "", g), pp[1]); wo(B, paste0("B_benchmark_", tg))
    kern <- c(kern, sprintf("B. BENCHMARK %s, %d-%d (n=%d)", toupper(g), pp[1], pp[2], nrow(d)), pr(B), "") } }

# C. survival
for (g in c("Non-acute", "Acute", "Alle")) { d <- (if (g == "Alle") d0 else d0[grp == g])[!is.na(time_d) & !is.na(status)]; d[, ty := pmax(time_d, .5) / 365.25]
  sf <- survfit(Surv(ty, status) ~ 1, d, conf.type = "log-log"); s <- summary(sf, times = c(30 / 365.25, 1, 3, 5), extend = TRUE)
  d30 <- d[ty > 30 / 365.25]; s2 <- summary(survfit(Surv(ty, status) ~ 1, d30, conf.type = "log-log"), times = 5, extend = TRUE)
  C <- data.table(Tijdstip = c("30 dagen", "1 jaar", "3 jaar", "5 jaar", "5 jaar | levend op dag 30"), `Overleving % (95% CI)` = c(sprintf("%.1f (%.1f-%.1f)", 100 * s$surv, 100 * s$lower, 100 * s$upper), sprintf("%.1f (%.1f-%.1f)", 100 * s2$surv, 100 * s2$lower, 100 * s2$upper)),
                  `Aantal at risk` = c(s$n.risk, s2$n.risk))
  wo(C, paste0("C_overleving_", gsub("-", "", g))); kern <- c(kern, sprintf("C. OVERLEVING %s (n=%d; Kaplan-Meier, log-log 95%% CI)", toupper(g), nrow(d)), pr(C), "") }
fr <- file.path(out_dir("07_population"), "relative_survival_ederer2.csv")
if (file.exists(fr)) { rs <- fread(fr); rs <- rs[group %in% c("All", "Acute", "Non-acute") & abs(end - 1) < 1e-6 | group %in% c("All", "Acute", "Non-acute") & end %in% c(3, 5)]
  rs <- rs[, .(Groep = group, `Jaar` = end, `Relatieve overleving % (95% CI)` = sprintf("%.1f (%.1f-%.1f)", 100 * relative, 100 * lower, 100 * upper))]
  wo(rs, "C_relatieve_overleving"); kern <- c(kern, "C2. RELATIEVE OVERLEVING (Ederer II; uit 07_population)", pr(rs), "")
} else kern <- c(kern, "C2. Relatieve overleving: bestand 07_population/relative_survival_ederer2.csv niet gevonden.", "")

# D. low-risk benchmark (non-acute)
na <- d0[grp == "Non-acute"]
D1 <- rbindlist(lapply(list(c("redo", "Eerdere hartchirurgie (reoperatie)"), c("urgent", "Urgent (urgentie 20)"), c("valve_any", "Concomitante klepchirurgie (incl. aortaklep)"),
                            c("valve_noav", "Concomitante mitralis/tricuspidalis/pulmonalis"), c("cabg", "Concomitante CABG"), c("other", "Overige concomitante hartchirurgie")),
                       function(z) data.table(Kenmerk = z[2], `n/N` = sprintf("%d/%d", sum(na[[z[1]]], na.rm = TRUE), sum(!is.na(na[[z[1]]]))), `% (95% CI)` = fpc(wil(sum(na[[z[1]]], na.rm = TRUE), sum(!is.na(na[[z[1]]])))))))
wo(D1, "D_samenstelling_nonacuut")
kern <- c(kern, sprintf("D. LAAG-RISICO BENCHMARK. Samenstelling non-acuut (n=%d)", nrow(na)),
          sprintf("   Klepvariabelen gebruikt: %s; overige hartchirurgie: %s.", paste(VALVES, collapse = ", "), if (has("other_cardiac")) "other_cardiac" else "NIET in de data (niet gebruikt)"),
          if (!any(c("aortic_valve", "aklepchir") %in% VALVES)) "   LET OP: geen aortaklepvariabele in de data; L1 en L2 zijn dan gelijk." , pr(D1), "")
LR <- list(L1 = list(f = quote(elective == 1 & redo == 0 & valve_any == 0 & cabg == 0 & other == 0), lab = "L1 electief, primair, geisoleerd (geen klep incl. aortaklep, CABG of overig)"),
           L2 = list(f = quote(elective == 1 & redo == 0 & valve_noav == 0 & cabg == 0 & other == 0), lab = "L2 als L1, aortaklep toegestaan"),
           L3 = list(f = quote(elective == 1 & redo == 0), lab = "L3 electief en primair, concomitant toegestaan"))
PER <- list(c(2013, 2016), c(2017, 2020), c(2021, 2024))
for (ln in names(LR)) { s <- na[eval(LR[[ln]]$f)]
  B <- safe(bench(s), "bench laagrisico"); wo(B, paste0("D_benchmark_", ln))
  kern <- c(kern, sprintf("%s: n=%d (%.1f%% van non-acuut), %d centra", LR[[ln]]$lab, nrow(s), 100 * nrow(s) / nrow(na), uniqueN(s$centrum)), pr(B))
  TR <- rbindlist(lapply(intersect(c("comp_primary", "dzh", "d30", "stroke_any2", "d1y"), names(OUTS)), function(v) {
    pe <- vapply(PER, function(p) { z <- s[year >= p[1] & year <= min(p[2], if (v == "d1y") D1Y_LAST else P1) & !is.na(get(v))]; sprintf("%s %s", sprintf("%d/%d", sum(z[[v]]), nrow(z)), fpc(wil(sum(z[[v]]), nrow(z)))) }, "")
    data.table(Uitkomst = OUTS[[v]], `2013-2016` = pe[1], `2017-2020` = pe[2], `2021-2024` = pe[3],
               `OR/jaar 2013-24 ongecorr.` = trend(s, v, P0, if (v == "d1y") D1Y_LAST else P1, FALSE), `OR/jaar 2013-24 gecorr.` = trend(s, v, P0, if (v == "d1y") D1Y_LAST else P1, TRUE),
               `OR/jaar 2018-24 gecorr.` = trend(s, v, 2018, if (v == "d1y") D1Y_LAST else P1, TRUE)) }))
  wo(TR, paste0("D_trend_", ln)); kern <- c(kern, "  Trend (events/N, % met 95% CI per periode; OR per jaar met 95% CI)", pr(TR), "") }

# E. acute type A dissection
if (has("path3")) {
  ad <- d0[grp == "Acute" & path3 %in% "Acute dissection"]
  E1 <- ad[, .(N = .N), by = year][order(year)]
  pop <- NULL; pth <- CONFIG$population_path
  if (!is.null(pth) && file.exists(pth)) { ln <- readLines(pth, warn = FALSE); rows <- grep('"Nederland";', ln, value = TRUE, fixed = TRUE, useBytes = TRUE)
    if (length(rows)) { pa <- lapply(strsplit(rows, ";", fixed = TRUE), function(x) gsub('"', "", x)); pop <- data.table(year = as.integer(vapply(pa, `[`, "", 2)), pop = suppressWarnings(as.numeric(gsub(",", ".", vapply(pa, `[`, "", 8))))) } }
  if (!is.null(pop)) { E1 <- merge(E1, pop, by = "year", all.x = TRUE); E1[, `Per miljoen` := sprintf("%.1f", 1e6 * N / pop)] }
  rr <- function(y0, y1) { z <- E1[year >= y0 & year <= y1]; m <- if (!is.null(pop) && !anyNA(z$pop)) glm(N ~ I(year - y0) + offset(log(pop)), quasipoisson, z) else glm(N ~ I(year - y0), quasipoisson, z)
    e <- summary(m)$coefficients[2, ]; q <- qt(.975, m$df.residual); sprintf("%.3f (%.3f-%.3f) p %s", exp(e[1]), exp(e[1] - q * e[2]), exp(e[1] + q * e[2]), fp(e[4])) }
  mort <- ad[, .(`Zh-sterfte % (95% CI)` = { z <- .SD[!is.na(dzh)]; sprintf("%d/%d %s", sum(z$dzh), nrow(z), fpc(wil(sum(z$dzh), nrow(z)))) },
                 `30-d sterfte % (95% CI)` = { z <- .SD[!is.na(d30)]; sprintf("%d/%d %s", sum(z$d30), nrow(z), fpc(wil(sum(z$d30), nrow(z)))) }), by = year][order(year)]
  E1 <- merge(E1, mort, by = "year"); wo(E1, "E_typeA_per_jaar")
  E2 <- rbindlist(lapply(list(c(2018, 2021), c(2018, P1), c(P0, P1), c(2015, P1)), function(p) data.table(Periode = sprintf("%d-%d", p[1], p[2]),
          `Rate ratio aantal per jaar (per miljoen)` = safe(rr(p[1], p[2]), "rr"), `Zh-sterfte OR/jaar ongecorr.` = trend(ad, "dzh", p[1], p[2], FALSE), `Zh-sterfte OR/jaar gecorr.` = trend(ad, "dzh", p[1], p[2], TRUE),
          `30-d sterfte OR/jaar gecorr.` = trend(ad, "d30", p[1], p[2], TRUE))))
  wo(E2, "E_typeA_trends")
  kern <- c(kern, sprintf("E. ACUTE TYPE A DISSECTIE (pathologie acute dissectie; n=%d). Vergelijking: Timmermans et al. ICVTS 2025 (2018-2021; zh-sterfte 20.4%% -> 13.9%%)", nrow(ad)),
            pr(E1[, !"pop"]), "", "Trends (rate ratio aantal per jaar; OR per jaar, 95% CI)", "   NB rate ratio over 2018-2021 rust op 4 jaren.", pr(E2), "")
}
DG <- rbindlist(DIAG); if (nrow(DG)) { wo(DG, "diagnostiek"); kern <- c(kern, "DIAGNOSTIEK", pr(DG)) }
f_kern <- file.path(out_dir(SUB), "kern_artikel1_revisie.txt"); writeLines(kern, f_kern); cat(kern, sep = "\n")
cat("\nKLAAR. Kerntabellen (hierboven):", normalizePath(f_kern), "\n  CSV-bestanden in:", normalizePath(out_dir(SUB)), "\n")
