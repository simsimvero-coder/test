# =============================================================================
# artikel3a_stilstand_groepen.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, non-acute, 31-12-2026
# Question: how do patients WITHOUT circulatory arrest compare with patients WITH arrest at <=20, 20.1-25, 25.1-30 (and >30) C?
# Population: all non-acute arch operations (isolated + concomitant CABG/valve), with and without arrest; 2013-2024 and 2018-2024.
# Reference: no arrest. Logistic models: M1 unadjusted; M2 EuroSCORE II; M3 age, sex, EuroSCORE II; M4 age, sex, EuroSCORE II,
# previous cardiac surgery; M4+RI = M4 + random intercept per hospital. Global likelihood ratio test per model, OR versus no arrest,
# arrest groups versus <=20 C and standardised risk (M4+RI). Groups with < 20 patients are described but not modelled.
# Outcomes: in-hospital, 30-day, operative (in-hospital or 30 days) and 1-year mortality, renal failure, GI complication
# (bowel ischaemia is not recorded separately in the NHR), any stroke, intervention for bleeding/tamponade within 30 days,
# delirium (operations from 2022). All analyses for 2013-2024 and 2018-2024.
# Within arrest: <=20 vs 20.1-25 vs 25.1-30 C - characteristics (procedure, EuroSCORE II, ...) with p-values and outcomes (M1-M4, M4+RI).
# Output: results/complete_case/paper3a_stilstand_groepen/. Run: source(file.choose()); a few minutes.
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
if (!requireNamespace("lme4", quietly = TRUE)) stop("Het package lme4 ontbreekt. Er is niets geschreven.")
SUB <- "paper3a_stilstand_groepen"; HERC_MIN <- 5; BREEDTE <- 140; MIN_GRP <- 20
log_msg("Start artikel3a_stilstand_groepen")
d0 <- copy(analysis_datasets()[[1]])
if (is.function(getOption("a3g.hook"))) d0 <- getOption("a3g.hook")(d0)   # test option only
need <- c("year", "centrum", "acute", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "renal")
miss <- setdiff(need, names(d0)); if (length(miss)) stop("variabele(n) niet in de data: ", paste(miss, collapse = ", "), ". Er is niets geschreven.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0 <- d0[acute %in% 0L]
d0[, `:=`(conc = as.integer(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)), arrest = as.integer(circ_arrest_b),
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)))]
d0[, herc := as.integer(arrest %in% 0L & !is.na(ca_min) & ca_min > HERC_MIN)]; N_HERC <- sum(d0$herc); d0[herc == 1L, arrest := 1L]
d0[, cadur := fifelse(arrest %in% 1L & !is.na(ca_min) & ca_min > 0, as.numeric(ca_min), NA_real_)]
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
COV2 <- c("age10", "female", "logit_es2", "redo")
MODS <- list(`1` = list(cov = character(0), ri = FALSE), `2` = list(cov = "logit_es2", ri = FALSE), `3` = list(cov = c("age10", "female", "logit_es2"), ri = FALSE),
             `4` = list(cov = COV2, ri = FALSE), `4+RI` = list(cov = COV2, ri = TRUE), `5` = list(cov = c(COV2, "centrum"), ri = FALSE))   # M5 = M4 + centre as fixed effect
P1 <- max(CONFIG$study_years); PERIODS <- list(list(p0 = min(CONFIG$study_years), lab = "2013-2024"), list(p0 = 2018L, lab = "2018-2024"))

# ---- helpers (as in artikel3a_primair_nieuw.R) -------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fo <- function(e, se) if (!is.finite(se) || abs(e) > 8 || se > 4) "niet schatbaar" else sprintf("%.2f (%.2f-%.2f)", exp(e), exp(e - 1.96 * se), exp(e + 1.96 * se))
DIAG <- list(); CTX <- ""
diag_add <- function(type, msg) DIAG[[length(DIAG) + 1]] <<- data.table(Context = CTX, Type = type, Melding = substr(paste(msg, collapse = " "), 1, 300))
safe <- function(expr, what) tryCatch(expr, error = function(e) { diag_add(paste("mislukt:", what), conditionMessage(e)); NULL })
fitm <- function(f, x, ri) withCallingHandlers({
    if (!ri) glm(as.formula(f), binomial, x) else
      suppressMessages(lme4::glmer(as.formula(paste(f, "+ (1 | centrum)")), data = x, family = binomial,
                                   control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))) },
  warning = function(w) { diag_add("waarschuwing", paste(conditionMessage(w), "|", f)); invokeRestart("muffleWarning") })
cf <- function(m) if (inherits(m, "glm")) coef(m) else lme4::fixef(m)
vc <- function(m) { V <- withCallingHandlers(as.matrix(if (inherits(m, "glm")) vcov(m) else vcov(m, use.hessian = FALSE)), warning = function(w) { if (!grepl("differ by", conditionMessage(w))) diag_add("vcov", conditionMessage(w)); invokeRestart("muffleWarning") }); dimnames(V) <- list(names(cf(m)), names(cf(m))); V }
Xf <- function(m) if (inherits(m, "glm")) model.matrix(m) else lme4::getME(m, "X")
lrp <- function(m0, m1) { s <- as.numeric(2 * (logLik(m1) - logLik(m0))); df <- attr(logLik(m1), "df") - attr(logLik(m0), "df"); pchisq(max(s, 0), df, lower.tail = FALSE) }
rhs <- function(...) { z <- c(...); if (length(z)) paste(z, collapse = " + ") else "1" }
P <- function(...) { for (l in c(...)) { ind <- nchar(l) - nchar(sub("^ +", "", l)); w <- strwrap(l, width = BREEDTE, indent = ind, exdent = ind + 4); if (!length(w)) w <- ""; OUT <<- c(OUT, w) } }
odat <- function(x, v) { z <- x[!is.na(get(v))]; if (v == "d1y") z <- z[year <= D1Y_LAST]; z[, centrum := droplevels(centrum)]; z }
lin <- function(m, w) { b <- cf(m); V <- vc(m); w <- w[names(w) %in% names(b)]; if (!length(w)) return(list(txt = "-", p = NA))
  e <- sum(w * b[names(w)]); se <- sqrt(as.numeric(t(w) %*% V[names(w), names(w)] %*% w)); t <- fo(e, se); list(txt = t, p = if (t == "niet schatbaar") NA else 2 * pnorm(-abs(e / se))) }

# group comparison for one outcome: OR versus no arrest (models 2 and 3), global p, arrest groups versus <=20 C, standardised risk
grpcomp <- function(v, x) {
  x <- x[!is.na(grp)]; keep <- names(which(table(x$grp) >= MIN_GRP)); x <- x[grp %in% keep]; x[, grp := droplevels(grp)]
  if (!GL[1] %in% levels(x$grp) || nlevels(x$grp) < 2 || sum(x[[v]] == 1) < 10) return(NULL)
  ct <- x[, .(n = .N, ev = sum(get(v) == 1)), by = grp][order(grp)]
  M <- lapply(MODS, function(mm) fitm(paste(v, "~", rhs("grp", mm$cov)), x, mm$ri)); names(M) <- names(MODS)
  m3 <- M[["4+RI"]]; m30 <- fitm(paste(v, "~", rhs(COV2)), x, TRUE)
  L <- levels(x$grp)[-1]; tn <- paste0("grp", L)
  vs0 <- sapply(seq_along(L), function(i) paste0(L[i], ": ", paste(sapply(names(M), function(k) { z <- lin(M[[k]], setNames(1, tn[i])); sprintf("M%s %s p %s", k, z$txt, fp(z$p)) }), collapse = " | ")))
  globs <- sapply(names(M), function(k) { m0 <- fitm(paste(v, "~", rhs(MODS[[k]]$cov)), x, MODS[[k]]$ri); sprintf("M%s %s", k, fp(lrp(m0, M[[k]]))) })
  vs20 <- if (GL[2] %in% L) sapply(setdiff(L, GL[2]), function(l) { z <- lin(m3, setNames(c(1, -1), c(paste0("grp", l), paste0("grp", GL[2]))))
    sprintf("%s vs <=20 C %s p %s", l, z$txt, fp(z$p)) }) else character(0)
  b <- cf(m3); X <- Xf(m3); gc <- grep("^grp", names(b), value = TRUE); ns <- setdiff(names(b), gc); l0 <- as.numeric(X[, ns, drop = FALSE] %*% b[ns])
  sr <- sapply(levels(x$grp), function(l) { add <- if (l == GL[1]) 0 else b[paste0("grp", l)]; 100 * mean(plogis(l0 + add)) })
  list(n = sprintf("%d pt, %d events, %d centra", nrow(x), sum(x[[v]] == 1), uniqueN(x$centrum)),
       ruw = paste(sprintf("%s %d/%d (%.1f%%)", ct$grp, ct$ev, ct$n, 100 * ct$ev / ct$n), collapse = " | "),
       std = paste(sprintf("%s %.1f%%", names(sr), sr), collapse = " | "), glob = paste(globs, collapse = " | "), vs0 = vs0, vs20 = vs20) }


# ---- within arrest: <=20 vs 20.1-25 vs 25.1-30 C -------------------------------------------------------------------
AG <- GL[2:4]
CONT <- c(age = "Leeftijd (jaar)", es2pct = "EuroSCORE II (%)", egfr = "eGFR", lvef = "LVEF (%)", bmi = "BMI", ca_min = "Duur stilstand (min)",
          ecc_min = "ECC-duur (min)", aox_min = "Aortaklemtijd (min)", temp_min = "Nadirtemperatuur (C)", year = "Operatiejaar")
BINV <- c(female = "Vrouw", redo = "Eerdere hartchirurgie", nonelective = "Urgent (vs electief)", conc = "Gelijktijdige CABG/klep (een van beide)",
          conc_cabg = "CABG", aortic_valve = "Aortaklepchirurgie", mklepchir = "Mitralisklepchirurgie", tklepchir = "Tricuspidalisklepchirurgie",
          pklepchir = "Pulmonalisklepchirurgie", root_inv = "Wortel betrokken (aorta ascendens code 10/20)", asc_inv = "Aorta ascendens betrokken",
          desc_inv = "Aorta descendens betrokken", hybrid_fet = "Hybride benadering (aortachirurgie benadering code 30)", other_cardiac = "Overige hartchirurgie",
          endocarditis_b = "Endocarditis")
chartab <- function(x) { x <- copy(x); x[, es2pct := 100 * plogis(logit_es2)]; g <- droplevels(x$grp); L <- levels(g); rows <- character(0)
  for (v in names(CONT)) { if (!v %in% names(x) || all(is.na(x[[v]]))) next; z <- as.numeric(x[[v]])
    s <- sapply(L, function(l) { a <- z[g == l]; sprintf("%.1f (%.1f-%.1f) [ontbr. %d]", median(a, na.rm = TRUE), quantile(a, .25, na.rm = TRUE), quantile(a, .75, na.rm = TRUE), sum(is.na(a))) })
    p <- tryCatch(kruskal.test(z ~ g)$p.value, error = function(e) NA)
    rows <- c(rows, sprintf("  %s, mediaan (IQR): %s | p %s", CONT[[v]], paste(sprintf("%s %s", L, s), collapse = " | "), fp(p))) }
  for (v in names(BINV)) { if (!v %in% names(x) || all(is.na(x[[v]]))) next; z <- suppressWarnings(as.numeric(as.character(x[[v]])))
    s <- sapply(L, function(l) { a <- z[g == l]; sprintf("%d/%d (%.1f%%)", sum(a == 1, na.rm = TRUE), sum(!is.na(a)), 100 * mean(a == 1, na.rm = TRUE)) })
    tb <- table(g[!is.na(z)], z[!is.na(z)] == 1)
    p <- tryCatch(if (ncol(tb) < 2) NA else if (min(suppressWarnings(chisq.test(tb))$expected) < 5) fisher.test(tb, simulate.p.value = TRUE, B = 5000)$p.value else chisq.test(tb)$p.value, error = function(e) NA)
    rows <- c(rows, sprintf("  %s: %s | p %s", BINV[[v]], paste(sprintf("%s %s", L, s), collapse = " | "), fp(p))) }
  if ("path5" %in% names(x)) { z <- as.character(x$path5); tb <- table(g, z, useNA = "no")
    for (k in colnames(tb)) rows <- c(rows, sprintf("  Pathologie %s: %s", k, paste(sprintf("%s %d (%.1f%%)", L, tb[, k], 100 * tb[, k] / rowSums(tb)), collapse = " | ")))
    p <- tryCatch(suppressWarnings(chisq.test(tb))$p.value, error = function(e) NA); rows <- c(rows, sprintf("  Pathologie: p %s", fp(p))) }
  rows }
ingrp <- function(v, x) {
  x <- x[grp %in% AG]; x[, grp := factor(as.character(grp), AG)]; if (sum(x[[v]] == 1) < 10 || min(table(x$grp)) < MIN_GRP) return(NULL)
  ct <- x[, .(n = .N, ev = sum(get(v) == 1)), by = grp][order(grp)]
  M <- lapply(MODS, function(mm) fitm(paste(v, "~", rhs("grp", mm$cov)), x, mm$ri)); names(M) <- names(MODS)
  globs <- sapply(names(M), function(k) { m0 <- fitm(paste(v, "~", rhs(MODS[[k]]$cov)), x, MODS[[k]]$ri); sprintf("M%s %s", k, fp(lrp(m0, M[[k]]))) })
  t2 <- paste0("grp", AG[2]); t3 <- paste0("grp", AG[3])
  CON <- list(setNames(1, t2), setNames(1, t3), setNames(c(1, -1), c(t3, t2))); CL <- c(sprintf("%s vs %s", AG[2], AG[1]), sprintf("%s vs %s", AG[3], AG[1]), sprintf("%s vs %s", AG[3], AG[2]))
  cr <- sapply(seq_along(CON), function(i) paste0(CL[i], ": ", paste(sapply(names(M), function(k) { z <- lin(M[[k]], CON[[i]]); sprintf("M%s %s p %s", k, z$txt, fp(z$p)) }), collapse = " | ")))
  list(n = sprintf("%d pt, %d events, %d centra", nrow(x), sum(x[[v]] == 1), uniqueN(x$centrum)), ruw = paste(sprintf("%s %d/%d (%.1f%%)", ct$grp, ct$ev, ct$n, 100 * ct$ev / ct$n), collapse = " | "),
       glob = paste(globs, collapse = " | "), cr = cr) }

# ---- run --------------------------------------------------------------------------------------------------
OUT <- character(0)
P(sprintf("ARTIKEL 3a - GEEN STILSTAND VERSUS STILSTAND PER NADIRTEMPERATUUR - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "Populatie: alle non-acute boogoperaties (geisoleerd + CABG/klep), met en zonder circulatiestilstand (stilstand 'nee' met duur > 5 min = 'ja'). Complete case.",
  "Groepen: geen stilstand (elke temperatuur) | stilstand <=20 C | stilstand 20.1-25 C | stilstand 25.1-30 C | stilstand >30 C (alleen geanalyseerd bij >= 20 patienten).",
  "Referentie: geen stilstand. Logistische regressie: M1 = zonder correctie; M2 = EuroSCORE II (logit); M3 = leeftijd, geslacht, EuroSCORE II; M4 = leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie; M4+RI = M4 + random intercept per ziekenhuis (multilevel); M5 = M4 + centrum als vast effect (vergelijking binnen ziekenhuizen).",
  "Globale p = likelihood ratio toets van de groepen per model. Gestandaardiseerd risico en vergelijking binnen stilstand uit M4+RI (gemiddeld ziekenhuis). Let op: patienten zonder stilstand ondergaan doorgaans een andere (minder uitgebreide) ingreep.", "")
for (PP in PERIODS) {
  CTX <- PP$lab; log_msg(PP$lab); xa <- d0[year >= PP$p0 & year <= P1 & !is.na(arrest)]
  x <- xa[complete.cases(xa[, c(COV2, "centrum", "temp_min"), with = FALSE])]; x[, centrum := droplevels(centrum)]
  P(sprintf("######## %s ########", PP$lab),
    sprintf("Inclusie: %d van %d patienten (%.1f%%); ontbrekend: nadir %d, EuroSCORE II %d.", nrow(x), nrow(xa), 100 * nrow(x) / nrow(xa), sum(is.na(xa$temp_min)), sum(is.na(xa$logit_es2))))
  ds <- x[!is.na(grp), .(n = .N, nadir = sprintf("%.1f (%.1f-%.1f)", median(temp_min), quantile(temp_min, .25), quantile(temp_min, .75)),
                        duur = if (all(is.na(cadur))) "-" else sprintf("%.0f", median(cadur, na.rm = TRUE)), cabg = sprintf("%.0f%%", 100 * mean(conc == 1)),
                        lft = sprintf("%.1f", mean(age)), es2 = sprintf("%.1f", median(100 * plogis(logit_es2))), jaar = sprintf("%.0f", median(year))), by = grp][order(grp)]
  P("Kenmerken per groep (n | mediane nadir (IQR) | mediane duur stilstand min | % CABG/klep | gem. leeftijd | mediane EuroSCORE II % | mediaan operatiejaar):",
    paste0("  ", sprintf("%s: n %d | nadir %s | duur %s | CABG/klep %s | leeftijd %s | ES II %s | jaar %s", ds$grp, ds$n, ds$nadir, ds$duur, ds$cabg, ds$lft, ds$es2, ds$jaar)), "")
  for (v in names(OUTA)) { CTX <- paste(PP$lab, v); r <- safe(grpcomp(v, odat(x, v)), "groepen")
    if (is.null(r)) { P(sprintf("%s: niet schatbaar (te weinig events of patienten)", OUTA[[v]]), ""); next }
    P(sprintf("%s (%s)", toupper(OUTA[[v]]), r$n), paste0("  globale p: ", r$glob), paste0("  ruw: ", r$ruw), paste0("  gestandaardiseerd risico (M4+RI): ", r$std),
      "  OR versus geen stilstand:", paste0("    ", r$vs0), if (length(r$vs20)) c("  binnen stilstand (M4+RI):", paste0("    ", r$vs20)) else NULL, "") }
  # within arrest only
  xs <- x[grp %in% AG]; xs[, centrum := droplevels(centrum)]
  P(sprintf("==== BINNEN STILSTAND: <=20 vs 20.1-25 vs 25.1-30 C (%s; %d patienten met stilstand; >30 C buiten beschouwing) ====", PP$lab, nrow(xs)),
    "Kenmerken per groep (Kruskal-Wallis voor continue variabelen; chi-kwadraat of Fisher (gesimuleerd) voor categorische):")
  P(safe(chartab(xs), "kenmerken")); P("")
  for (v in names(OUTA)) { CTX <- paste(PP$lab, "binnen", v); r <- safe(ingrp(v, odat(xs, v)), "binnen stilstand")
    if (is.null(r)) { P(sprintf("%s: niet schatbaar", OUTA[[v]]), ""); next }
    P(sprintf("%s, binnen stilstand (%s)", toupper(OUTA[[v]]), r$n), paste0("  globale p: ", r$glob), paste0("  ruw: ", r$ruw), "  OR:", paste0("    ", r$cr), "") }
}
DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek")
P("DIAGNOSTIEK:", if (nrow(DG)) paste(DG[, .N, by = Type][, sprintf("%s %d", Type, N)], collapse = " | ") else "geen meldingen")
f_out <- file.path(out_dir(SUB), "resultaten_stilstand_groepen.txt"); writeLines(OUT, f_out)
cat(OUT, sep = "\n"); cat("\nKLAAR. Resultaten ook in:", normalizePath(f_out), "\n")
