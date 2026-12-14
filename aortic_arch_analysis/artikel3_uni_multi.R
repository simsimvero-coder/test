# =============================================================================
# artikel3_uni_multi.R  (standalone; run after run_all.R)   Paper 3.
# Perfusion strategy and outcome after open aortic arch surgery: univariable and
# multivariable logistic regression, acute and non-acute (D1) separately.
# Population: arch operations without concomitant CABG or mitral, tricuspid or pulmonary
# valve surgery; MAIN 2013-2024, SENSITIVITY 2018-2024. Per outcome one common sample:
# patients with recorded nadir temperature, arrest (yes/no), arrest duration (if arrest),
# age, sex, EuroSCORE II, redo and centre (complete case). Duration and interaction models
# use the patients with circulatory arrest within that sample.
#
# Every estimate is given four ways:
#   Naief          logistic regression, model-based standard errors, centre ignored
#   CR2            same model, cluster-robust (CR2) standard errors by centre, Satterthwaite df
#   Centrum vast   centre as fixed effect, model-based standard errors
#   Centrum vast + CR2   centre as fixed effect with CR2 standard errors  (MAIN ANALYSIS)
#
# Variables: nadir temperature (per 2 C colder), deep hypothermia (<=20 C vs warmer),
# circulatory arrest (yes/no), arrest duration (per 10 min), perfusion strategy, age (per 10
# years), female sex, EuroSCORE II (logit), redo, centre. Strategy two ways:
#   S6  arrest yes/no x temperature category (deep <=20, moderate 20.1-28, mild >28 C):
#       six groups, reference arrest with moderate hypothermia;
#   SN  no arrest (any temperature) as reference versus arrest with deep, moderate, mild.
# Multivariable models (A: all covariates; B: only covariates with univariable p < .05 in the
# main analysis; perfusion terms always kept):
#   T   temperature (total effect): temperature per 2 C + arrest yes/no + covariates   (A, B)
#   Td  as T with deep hypothermia instead of temperature per 2 C                      (A, B)
#   T2  direct effect: T + arrest duration (0 without arrest)                          (A)
#   D   arrest duration: duration + temperature per 2 C + covariates, arrest patients  (A, B)
#   S6  strategy, six groups + covariates                                              (A, B)
#   SN  arrest per temperature category versus no arrest + covariates                  (A, B)
#   I   interaction: duration x deep hypothermia + covariates, arrest patients; OR per
#       10 min at <=20 C and at >20 C and the p for interaction                         (A)
# Outcomes: in-hospital, 30-day and one-year mortality (one-year: operations to
# CONFIG$d1y_last_year), renal failure, stroke with deficit, gastrointestinal complication;
# re-intervention for bleeding/tamponade (reinterv_30d = 10, any approach) if present.
# Models only with >= 10 events; a group without events (separation) is reported as not
# estimable. Exploratory; no adjustment for multiple testing.
# Output: results/complete_case/paper3_uni_multi/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper3_uni_multi"; options(width = 250)
log_msg("Start artikel3_uni_multi")
d0 <- copy(analysis_datasets()[[1]])
need <- c("year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "d1y", "renal", "stroke_def", "gi")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel3_uni_multi: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(grp = group_of(d0, "D1"), iso = !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
ta <- d0[iso == TRUE & !is.na(grp)]
ta[, `:=`(cold2 = -temp_min / 2, deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)), arrest = as.integer(circ_arrest_b),
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)))]
ta[, dur10 := fifelse(arrest %in% 0, 0, fifelse(arrest %in% 1 & ca_min > 0, ca_min / 10, NA_real_))]
ta[, tcat := fcase(temp_min <= 20, "diep (<=20 C)", temp_min > 20 & temp_min <= 28, "matig (20.1-28 C)", temp_min > 28, "mild (>28 C)")]
# S6: arrest (yes/no) x temperature category, reference arrest with moderate hypothermia
ta[, strat6 := factor(fifelse(is.na(arrest) | is.na(tcat), NA_character_, paste0(fifelse(arrest == 1, "Stilstand, ", "Geen stilstand, "), tcat)),
                      c("Stilstand, matig (20.1-28 C)", "Stilstand, diep (<=20 C)", "Stilstand, mild (>28 C)",
                        "Geen stilstand, diep (<=20 C)", "Geen stilstand, matig (20.1-28 C)", "Geen stilstand, mild (>28 C)"))]
# SN: no arrest (all temperatures) as reference versus arrest per temperature category
ta[, stratN := factor(fcase(arrest %in% 0 & !is.na(tcat), "Geen stilstand", arrest %in% 1 & !is.na(tcat), paste0("Stilstand, ", tcat)),
                      c("Geen stilstand", "Stilstand, diep (<=20 C)", "Stilstand, matig (20.1-28 C)", "Stilstand, mild (>28 C)"))]
rc <- grep("^reinterv_30d$", names(ta), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(ta[[rc]]))); v[v %in% -1] <- NA; ta[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen",
          stroke_def = "Beroerte met restverschijnselen", gi = "Gastro-intestinale complicatie")
if ("rethor" %in% names(ta)) OUTS <- c(OUTS, rethor = "Reinterventie voor bloeding/tamponade")
COVS <- c(age10 = "Leeftijd, per 10 jaar", female = "Vrouw", logit_es2 = "EuroSCORE II (logit, per eenheid)", redo = "Eerdere hartchirurgie (redo)")
LAB <- c(cold2 = "Nadirtemperatuur, per 2 C kouder", deep = "Diepe hypothermie (<=20 C) vs warmer", arrest = "Circulatiestilstand (ja)",
         dur10 = "Duur stilstand, per 10 min", COVS)
D1Y_LAST <- CONFIG$d1y_last_year
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fmt <- function(b, lo, hi) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(lo), exp(hi))
pr <- function(x) capture.output(print(x, nrows = 2000, row.names = FALSE, justify = "left"))
fitg <- function(y, terms, x, fe) suppressWarnings(glm(as.formula(paste(y, "~", paste(c(terms, if (fe) "centrum"), collapse = " + "))), binomial, x))
# estimates of the requested terms: naive and CR2 for one fitted model
est2 <- function(m, x, terms) {
  b <- coef(m); terms <- intersect(terms, names(b)[!is.na(b)])
  s <- summary(m)$coefficients
  nv <- data.table(term = terms, nai = fmt(s[terms, 1], s[terms, 1] - 1.96 * s[terms, 2], s[terms, 1] + 1.96 * s[terms, 2]), p_nai = fp(s[terms, 4]))
  r <- tryCatch(clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"), error = function(e) NULL)
  if (is.null(r)) { nv[, `:=`(cr2 = "-", p_cr2 = "-", p_cr2_num = NA_real_)]; bad <- s[terms, 2] > 5 | abs(s[terms, 1]) > 8; nv[bad, `:=`(nai = "niet schatbaar", p_nai = "-")]; return(nv) }
  r <- r[match(terms, r$Coef), ]; tq <- qt(.975, r$df_Satt)
  nv[, `:=`(cr2 = fmt(r$beta, r$beta - tq * r$SE, r$beta + tq * r$SE), p_cr2 = fp(r$p_Satt), p_cr2_num = r$p_Satt)]
  # separation (a group without or with only events): not estimable
  bad <- s[terms, 2] > 5 | abs(s[terms, 1]) > 8
  nv[bad, `:=`(nai = "niet schatbaar", p_nai = "-", cr2 = "niet schatbaar", p_cr2 = "-", p_cr2_num = NA_real_)]
  nv }
# the four analyses for a set of terms
est4 <- function(y, terms, show, x) {
  a <- est2(fitg(y, terms, x, FALSE), x, show); f <- est2(fitg(y, terms, x, TRUE), x, show)
  out <- data.table(term = show)
  out <- merge(out, a[, .(term, Naief = nai, `p naief` = p_nai, CR2 = cr2, `p CR2` = p_cr2)], by = "term", all.x = TRUE, sort = FALSE)
  out <- merge(out, f[, .(term, `Centrum vast` = nai, `p centrum vast` = p_nai, `Centrum vast + CR2 (HOOFD)` = cr2, `p hoofd` = p_cr2, p_main = p_cr2_num)], by = "term", all.x = TRUE, sort = FALSE)
  out[match(show, term)] }
# OR per 10 min at <=20 C and >20 C from the interaction model (linear combination)
inter <- function(y, x, covs) {
  res <- list()
  for (fe in c(FALSE, TRUE)) {
    m <- fitg(y, c("dur10 * deep", covs), x, fe); b <- coef(m); ok <- !is.na(b)
    Vn <- vcov(m); Vc <- tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) NULL)
    lc <- function(w, V, df) { w <- w[names(b)[ok]]; w[is.na(w)] <- 0; e <- sum(w * b[ok]); se <- sqrt(as.numeric(t(w) %*% V[names(b)[ok], names(b)[ok]] %*% w))
      q <- if (is.null(df)) 1.96 else qt(.975, df); c(fmt(e, e - q * se, e + q * se), fp(2 * (if (is.null(df)) pnorm(-abs(e / se)) else pt(-abs(e / se), df)))) }
    w20 <- setNames(c(1, 1), c("dur10", "dur10:deep")); w0 <- setNames(1, "dur10"); wi <- setNames(1, "dur10:deep")
    G <- nlevels(droplevels(x$centrum)) - 1
    for (k in list(list(lab = if (fe) "Centrum vast" else "Naief", V = Vn, df = NULL), list(lab = if (fe) "Centrum vast + CR2 (HOOFD)" else "CR2", V = Vc, df = G))) {
      if (is.null(k$V)) next
      res[[k$lab]] <- c(lc(w0, k$V, k$df), lc(w20, k$V, k$df), lc(wi, k$V, k$df)[2]) } }
  rbindlist(lapply(names(res), function(n) data.table(Analyse = n, `OR per 10 min bij >20 C` = res[[n]][1], p = res[[n]][2],
    `OR per 10 min bij <=20 C` = res[[n]][3], `p ` = res[[n]][4], `p interactie` = res[[n]][5]))) }
lab_of <- function(t) ifelse(t %in% names(LAB), LAB[t], ifelse(startsWith(t, "strat6"), paste0(sub("^strat6", "", t), " (vs stilstand, matig)"),
                                ifelse(startsWith(t, "stratN"), paste0(sub("^stratN", "", t), " (vs geen stilstand)"), t)))

run_pop <- function(x0, label) {
  out <- c(sprintf("######## %s: %d patienten, %d centra ########", label, nrow(x0), uniqueN(x0$centrum)), "")
  for (v in names(OUTS)) {
    x <- x0[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]
    x <- x[complete.cases(x[, c("cold2", "deep", "arrest", "dur10", "strat6", "stratN", names(COVS), "centrum"), with = FALSE])]; x[, centrum := droplevels(centrum)]
    xa <- x[arrest == 1]; xa[, centrum := droplevels(centrum)]
    ev <- sum(x[[v]] == 1); eva <- sum(xa[[v]] == 1)
    out <- c(out, sprintf("==== %s: %d patienten, %d events (%.1f%%); met stilstand %d patienten, %d events ====", OUTS[[v]], nrow(x), ev, 100 * ev / max(nrow(x), 1), nrow(xa), eva))
    if (ev < 10) { out <- c(out, "Minder dan 10 events: geen modellen.", ""); next }
    S <- x[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1)), by = .(Strategie = strat6)][order(Strategie)]
    # univariable (strategy as one block)
    U <- rbindlist(lapply(c("cold2", "deep", "arrest", "dur10", names(COVS)), function(t) est4(v, t, t, if (t == "dur10") xa else x)))
    Us <- rbind(est4(v, "strat6", grep("^strat6", names(coef(fitg(v, "strat6", x, FALSE))), value = TRUE), x),
                est4(v, "stratN", grep("^stratN", names(coef(fitg(v, "stratN", x, FALSE))), value = TRUE), x))
    U <- rbind(U, Us); pc <- tryCatch(anova(fitg(v, "1", x, FALSE), fitg(v, "centrum", x, FALSE), test = "LRT")$`Pr(>Chi)`[2], error = function(e) NA_real_)
    sig <- U[term %in% names(COVS) & !is.na(p_main) & p_main < .05, term]
    show <- function(T) T[, .(Variabele = lab_of(term), Naief, `p naief`, CR2, `p CR2`, `Centrum vast`, `p centrum vast`, `Centrum vast + CR2 (HOOFD)`, `p hoofd`)]
    out <- c(out, "Uitkomst per strategie (ruw)", pr(S), "", "Univariabel (duur stilstand: patienten met stilstand)", pr(show(U)),
             sprintf("Centrum, LR-toets (univariabel): p=%s. Covariaten met univariabele p < .05 (hoofdanalyse) voor model B: %s.", fp(pc), if (length(sig)) paste(COVS[sig], collapse = ", ") else "geen"), "")
    blocks <- list(
      list(n = "T-A  Temperatuur (totaal effect): temperatuur + stilstand + alle covariaten", t = c("cold2", "arrest", names(COVS)), s = c("cold2", "arrest", names(COVS)), d = x),
      list(n = "T-B  Idem, alleen significante covariaten", t = c("cold2", "arrest", sig), s = c("cold2", "arrest", sig), d = x),
      list(n = "Td-A Diepe hypothermie (totaal effect): diep + stilstand + alle covariaten", t = c("deep", "arrest", names(COVS)), s = c("deep", "arrest"), d = x),
      list(n = "Td-B Idem, alleen significante covariaten", t = c("deep", "arrest", sig), s = c("deep", "arrest"), d = x),
      list(n = "T2-A Direct effect: temperatuur + stilstand + duur + alle covariaten", t = c("cold2", "arrest", "dur10", names(COVS)), s = c("cold2", "arrest", "dur10"), d = x),
      list(n = "D-A  Duur stilstand: duur + temperatuur + alle covariaten (patienten met stilstand)", t = c("dur10", "cold2", names(COVS)), s = c("dur10", "cold2", names(COVS)), d = xa),
      list(n = "D-B  Idem, alleen significante covariaten", t = c("dur10", "cold2", sig), s = c("dur10", "cold2", sig), d = xa),
      list(n = "S6-A Strategie, stilstand ja/nee x temperatuurcategorie (referentie: stilstand matig) + alle covariaten", t = c("strat6", names(COVS)), s = "strat6", d = x),
      list(n = "S6-B Idem, alleen significante covariaten", t = c("strat6", sig), s = "strat6", d = x),
      list(n = "SN-A Stilstand per temperatuurcategorie versus geen stilstand (referentie) + alle covariaten", t = c("stratN", names(COVS)), s = "stratN", d = x),
      list(n = "SN-B Idem, alleen significante covariaten", t = c("stratN", sig), s = "stratN", d = x))
    for (bk in blocks) {
      dd <- bk$d; if (sum(dd[[v]] == 1) < 10) { out <- c(out, bk$n, "Minder dan 10 events.", ""); next }
      sh <- if (length(bk$s) == 1 && bk$s %in% c("strat6", "stratN")) grep(paste0("^", bk$s), names(coef(fitg(v, bk$t, dd, FALSE))), value = TRUE) else bk$s
      M <- est4(v, bk$t, sh, dd)
      out <- c(out, sprintf("%s  [n=%d, events=%d, events per parameter=%.1f]", bk$n, nrow(dd), sum(dd[[v]] == 1), sum(dd[[v]] == 1) / length(bk$t)), pr(show(M)), "")
      write_out(cbind(Populatie = label, Uitkomst = OUTS[[v]], Model = bk$n, show(M)), SUB, paste0("model_", substr(bk$n, 1, 4), "_", v, "_", gsub("[^A-Za-z0-9]+", "_", label)))
    }
    if (eva >= 10 && uniqueN(xa$deep) == 2) {
      I <- inter(v, xa, names(COVS))
      out <- c(out, "I-A  Interactie duur stilstand x diepe hypothermie + alle covariaten (patienten met stilstand)", pr(I), "")
    }
    write_out(cbind(Populatie = label, Uitkomst = OUTS[[v]], show(U)), SUB, paste0("univariabel_", v, "_", gsub("[^A-Za-z0-9]+", "_", label)))
  }
  out }

out <- c(sprintf("ARTIKEL 3: PERFUSIESTRATEGIE EN UITKOMST, UNIVARIABEL EN MULTIVARIABEL (D1, zonder gelijktijdige CABG/mitralis/tricuspidalis/pulmonalis) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "Elke schatting vier keer: naief | CR2 | centrum als vast effect | centrum als vast effect + CR2 (HOOFDANALYSE).",
  "T = temperatuur, totaal effect (zonder duur); T2 = direct effect (met duur); D = duur; S6 = strategie in zes groepen (ref. stilstand matig); SN = stilstand per temperatuur vs geen stilstand; I = interactie. A = alle covariaten; B = covariaten met univariabele p < .05 in de hoofdanalyse.", "")
P1 <- max(CONFIG$study_years)
for (P0 in c(min(CONFIG$study_years), 2018L)) for (g in group_labels("D1"))
  out <- c(out, run_pop(ta[grp == g & year >= P0 & year <= P1], sprintf("%s %s %d-%d", if (P0 == min(CONFIG$study_years)) "HOOFDANALYSE" else "SENSITIVITEITSANALYSE", toupper(g), P0, P1)))
out <- c(out, sprintf("Complete case; per uitkomst dezelfde patienten in alle modellen (duur, interactie: patienten met stilstand). Eenjaarssterfte t/m operatiejaar %d.", D1Y_LAST))
f_out <- file.path(out_dir(SUB), "overzicht_artikel3_uni_multi.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
