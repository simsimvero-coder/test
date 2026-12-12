# =============================================================================
# artikel3_vervolg.R  (standalone; run after run_all.R)   Paper 3, additional analyses.
# Isolated arch operations (ARCH_A3=1), groups of ARCH_GROUPDEF (default D1), adjustment
# for age, sex, logit EuroSCORE II and previous cardiac surgery; CR2 by centre.
#   1. Patients without circulatory arrest: characteristics, timing of death, and the
#      comparison arrest yes/no with and without the deaths within 2 days.
#   2. Deaths between day 30 and one year in patients alive at 30 days, by temperature.
#   3. Warm (nadir > 28 C) and stroke: leave-one-centre-out, and by arrest duration.
#   4. Arrest duration and outcome by temperature (interaction), with standardised risks.
#   5. Temperature analyses restricted to centre-years with at least 90% of temperatures recorded.
#   6. Arrest duration and outcome in subgroups (age, kidney function, previous cardiac
#      surgery, distal extent), with interaction tests.
#   7. Combined distal organ outcome (renal failure or gastro-intestinal complication).
#   8. Broader adjustment as in the literature: main covariates plus kidney function, left
#      ventricular function, urgency, pathology, endocarditis and type of procedure.
# Output: results/paper3_followup/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) setwd(dirname(file.choose()))
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(splines) })
SUB <- "paper3_followup"; options(width = 250)
NB <- as.integer(Sys.getenv("ARCH_CURVE_BOOT", "200")); set.seed(20261212)
log_msg("Start artikel3_vervolg")
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]])[!is.na(acute)]
miss <- setdiff(c("conc_cabg", "mklepchir", "tklepchir", "pklepchir"), names(d0))
if (length(miss)) stop("Variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0 <- d0[!(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir))]
d0[, centrum := as.character(centrum)]
d0[, `:=`(arrest = as.integer(circ_arrest_b), tlow2 = -temp_min / 2, deep = as.integer(temp_min <= 20), warm = as.integer(temp_min > 28),
          cpb = fifelse(ecc_min > 0, ecc_min, NA_real_), ca10 = fifelse(ca_min > 0, ca_min / 10, NA_real_),
          period = cut(year, c(2012, 2016, 2020, 2024), c("2013-2016", "2017-2020", "2021-2024")))]
d0[, cpb30 := cpb / 30]
if (!"stroke_all" %in% names(d0) && "stroke_any" %in% names(d0)) d0[, stroke_all := stroke_any]
if (all(c("renal", "gi") %in% names(d0))) d0[, distal := fifelse(renal == 1 | gi == 1, 1L, fifelse(is.na(renal) | is.na(gi), NA_integer_, 0L))]
if (all(c("d30", "d1y") %in% names(d0))) d0[, late := fifelse(d30 == 0 & !is.na(d1y), as.integer(d1y == 1), NA_integer_)]
if ("time_d" %in% names(d0) && "status" %in% names(d0)) d0[, dead2 := as.integer(!is.na(time_d) & !is.na(status) & status == 1 & time_d <= 2)]
LAB <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", late = "Sterfte dag 31 tot 1 jaar (levend op dag 30)",
         stroke_def = "Beroerte met restverschijnselen", stroke_all = "Beroerte, alle", renal = "Nierfalen", gi = "Gastro-intestinale complicatie",
         distal = "Nierfalen of GI-complicatie", vent24 = "Beademing >24 uur")
LAB <- LAB[names(LAB) %in% names(d0)]
end_of <- function(v) if (v %in% c("d1y", "late")) CONFIG$d1y_last_year else max(CONFIG$study_years)
BASE <- covar_terms(COVARS_M1, specs)
WIDE <- unique(c(setdiff(covar_terms(intersect(COVARS_EXTENDED, names(d0)), specs), BASE), intersect(c("root_inv", "desc_inv", "conc_valve", "hybrid_fet"), names(d0))))
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
med <- function(x) if (all(is.na(x))) "-" else sprintf("%.0f [%.0f-%.0f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pc <- function(x) { x <- x[!is.na(x)]; if (!length(x)) "-" else sprintf("%d/%d (%.1f)", sum(x == 1), length(x), 100 * mean(x == 1)) }
keep <- function(t, x) t[vapply(t, function(z) { v <- all.vars(as.formula(paste("~", z))); all(v %in% names(x)) && all(vapply(v, function(q) uniqueN(x[[q]][!is.na(x[[q]])]) > 1, logical(1))) }, logical(1))]
cc <- function(x, f) x[complete.cases(x[, intersect(c(all.vars(f), "centrum"), names(x)), with = FALSE])]
NAR <- list(or = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
cr2 <- function(f, x, term) tryCatch({ m <- suppressWarnings(glm(f, binomial, x))
  r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r <- r[r$Coef == term, ]; tq <- qt(.975, r$df_Satt)
  list(or = exp(r$beta), lo = exp(r$beta - tq * r$SE), hi = exp(r$beta + tq * r$SE), p = r$p_Satt) }, error = function(e) NAR)
ci <- function(r) if (is.null(r) || is.na(r$or)) "-" else sprintf("%.2f (%.2f-%.2f)", r$or, r$lo, r$hi)
# one exposure, one outcome: patients (centre ignored in the model, CR2) and within centre (centre as fixed effect, CR2)
two <- function(x, v, expo, extra = NULL, minev = 20) { x <- x[!is.na(get(v)) & year <= end_of(v) & !is.na(get(expo))]
  adj <- keep(c(BASE, extra), x); f <- as.formula(paste(v, "~", expo, "+", paste(adj, collapse = " + "))); x <- cc(x, f); ev <- sum(x[[v]] == 1)
  if (ev < minev || uniqueN(x[[expo]]) < 2) return(data.table(n = nrow(x), Events = ev, Patienten = "-", P = "-", `Binnen centrum` = "-", `P ` = "-"))
  a <- cr2(f, x, expo); b <- cr2(update(f, . ~ . + factor(centrum)), x, expo)
  data.table(n = nrow(x), Events = ev, Patienten = ci(a), P = fp(a$p), `Binnen centrum` = ci(b), `P ` = fp(b$p)) }
ptest <- function(a, b, cont) tryCatch(if (cont) wilcox.test(a, b)$p.value else { t <- table(c(rep(0, length(a)), rep(1, length(b))), c(a, b))
  if (min(dim(t)) < 2) NA_real_ else suppressWarnings(if (min(chisq.test(t)$expected) < 5) fisher.test(t)$p.value else chisq.test(t)$p.value) }, error = function(e) NA_real_)
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 3000, row.names = FALSE, justify = "left"))

gg <- group_of(d0, group_def()); GR <- list(); for (l in group_labels(group_def())) GR[[l]] <- d0[gg %in% l]
R1 <- list(); R1b <- list(); R1c <- list(); R2 <- list(); R2b <- list(); R3 <- list(); R3b <- list(); R3c <- list(); R4 <- list(); R4b <- list(); R4c <- list()
R5 <- list(); R5n <- list(); R6 <- list(); R7 <- list(); R8 <- list()
for (g in names(GR)) { d <- GR[[g]]; log_msg(g, ": ", nrow(d), " patients")
  # ---- 1. patients without circulatory arrest ----
  a <- d[arrest == 0]; b <- d[arrest == 1]
  row <- function(lbl, v, cont) if (!v %in% names(d)) NULL else data.table(Groep = g, Kenmerk = lbl, `Geen stilstand` = if (cont) med(a[[v]]) else pc(a[[v]]),
    Stilstand = if (cont) med(b[[v]]) else pc(b[[v]]), P = fp(ptest(a[[v]][!is.na(a[[v]])], b[[v]][!is.na(b[[v]])], cont)))
  a[, `:=`(temp_rec = as.integer(!is.na(temp_min)), clamp0 = as.integer(is.na(aox_min) | aox_min == 0))]; b[, `:=`(temp_rec = as.integer(!is.na(temp_min)), clamp0 = as.integer(is.na(aox_min) | aox_min == 0))]
  R1[[g]] <- rbind(data.table(Groep = g, Kenmerk = "Patienten", `Geen stilstand` = as.character(nrow(a)), Stilstand = as.character(nrow(b)), P = ""),
    row("Leeftijd", "age", TRUE), row("EuroSCORE II", "euroscore2", TRUE), row("Eerdere hartoperatie", "prior_cs", FALSE),
    row("Aortawortel", "root_inv", FALSE), row("Aorta descendens", "desc_inv", FALSE), row("FET / hybride", "hybrid_fet", FALSE), row("Aortaklep", "conc_valve", FALSE),
    row("Temperatuur geregistreerd", "temp_rec", FALSE), row("Nadirtemperatuur (C)", "temp_min", TRUE), row("Nadir > 28 C", "warm", FALSE),
    row("ECC-duur (min)", "cpb", TRUE), row("Klemtijd (min)", "aox_min", TRUE), row("Klemtijd 0 of niet geregistreerd", "clamp0", FALSE),
    row("Overleden binnen 2 dagen", "dead2", FALSE), row("Ziekenhuissterfte", "dzh", FALSE), row("30-dagensterfte", "d30", FALSE), row("Eenjaarssterfte", "d1y", FALSE),
    row("Beroerte met restverschijnselen", "stroke_def", FALSE), row("Nierfalen", "renal", FALSE), row("Beademing >24 uur", "vent24", FALSE),
    data.table(Groep = g, Kenmerk = paste("Periode", levels(d$period)),
      `Geen stilstand` = as.character(as.integer(table(a$period))), Stilstand = as.character(as.integer(table(b$period))), P = ""))
  pcn <- d[!is.na(arrest), .(n = .N, no = sum(arrest == 0)), by = centrum][, pct := 100 * no / n]
  R1b[[g]] <- data.table(Groep = g, Centra = nrow(pcn), `Centra met >= 5 zonder stilstand` = sum(pcn$no >= 5), `% zonder stilstand, laagste` = round(min(pcn$pct), 1),
                         Mediaan = round(median(pcn$pct), 1), Hoogste = round(max(pcn$pct), 1))
  for (v in intersect(c("dzh", "d30", "d1y"), names(LAB))) { d[, noarr := 1L - arrest]
    r1 <- two(d, v, "noarr"); r2 <- if ("dead2" %in% names(d)) two(d[dead2 == 0], v, "noarr") else NULL; r3 <- two(d, v, "noarr", extra = c("cpb30", "root_inv", "desc_inv", "hybrid_fet"))
    R1c[[length(R1c) + 1]] <- rbind(cbind(Groep = g, Uitkomst = LAB[[v]], Analyse = "Geen stilstand versus stilstand", r1),
      if (!is.null(r2)) cbind(Groep = g, Uitkomst = LAB[[v]], Analyse = "Zonder overledenen binnen 2 dagen", r2),
      cbind(Groep = g, Uitkomst = LAB[[v]], Analyse = "Plus ECC-duur en type ingreep", r3)) }
  # ---- 2. late deaths in 30-day survivors ----
  if ("late" %in% names(d)) { dt <- d[!is.na(temp_min)]
    for (e in list(c("deep", "Diepe hypothermie (<=20 C) versus warmer"), c("tlow2", "Nadirtemperatuur, per 2 C kouder"), c("warm", "Nadir > 28 C versus kouder")))
      for (v in c("d30", "late", "d1y")) R2[[length(R2) + 1]] <- cbind(Groep = g, Blootstelling = e[2], Uitkomst = LAB[[v]], two(dt, v, e[1]))
    x <- dt[!is.na(late) & year <= end_of("late")]; x[, cat := fcase(temp_min <= 20, "<=20 C", temp_min <= 24, "20.1-24 C", temp_min <= 28, "24.1-28 C", default = ">28 C")]
    R2b[[g]] <- x[, .(Groep = g, `Levend op dag 30` = .N, `Overleden dag 31 tot 1 jaar` = sum(late == 1), `%` = round(100 * mean(late == 1), 1)), by = .(Categorie = factor(cat, c("<=20 C", "20.1-24 C", "24.1-28 C", ">28 C")))][order(Categorie)]
    R2b[[g]]$`P (chi2)` <- c(fp(tryCatch(suppressWarnings(chisq.test(table(x$cat, x$late))$p.value), error = function(e) NA_real_)), rep("", nrow(R2b[[g]]) - 1)) }
  # ---- 3. warm and stroke: leave one centre out, and by arrest duration ----
  for (v in intersect(c("stroke_def", "stroke_all"), names(LAB))) { x <- d[!is.na(temp_min) & !is.na(get(v))]
    f <- as.formula(paste(v, "~ warm +", paste(keep(BASE, x), collapse = " + "))); x <- cc(x, f)
    if (sum(x[[v]] == 1) >= 20 && sum(x$warm == 1 & x[[v]] == 1) >= 5) { full <- cr2(f, x, "warm"); wc <- x[warm == 1, .N, by = centrum]
      loo <- rbindlist(lapply(unique(x$centrum), function(cn) { r <- cr2(f, x[centrum != cn], "warm"); data.table(or = r$or, lo = r$lo, p = r$p, nw = sum(x$centrum == cn & x$warm == 1)) }))
      R3[[length(R3) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], n = nrow(x), Events = sum(x[[v]] == 1), `Nadir > 28 C` = sum(x$warm == 1), `Centra met >= 5 warm` = sum(wc$N >= 5),
        `Grootste centrum, % van warm` = round(100 * max(wc$N) / sum(wc$N)), `OR warm versus kouder` = ci(full), P = fp(full$p),
        `Laagste OR` = sprintf("%.2f", min(loo$or, na.rm = TRUE)), `Hoogste OR` = sprintf("%.2f", max(loo$or, na.rm = TRUE)),
        `P < .05` = sprintf("%d van %d", sum(loo$p < .05, na.rm = TRUE), nrow(loo)), `OR zonder grootste centrum` = sprintf("%.2f", loo[which.max(nw), or]))
      xa <- x[arrest == 1 & !is.na(ca10)]; xa[, lang := as.integer(ca10 >= 4)]
      R3b[[length(R3b) + 1]] <- xa[, .(Groep = g, Uitkomst = LAB[[v]], n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1)),
        by = .(Temperatuur = ifelse(warm == 1, "> 28 C", "<= 28 C"), Stilstand = ifelse(lang == 1, ">= 40 min", "< 40 min"))][order(Temperatuur, Stilstand)]
      fi <- as.formula(paste(v, "~ warm * ca10 +", paste(keep(BASE, xa), collapse = " + "))); ri <- if (sum(xa$warm == 1 & xa[[v]] == 1) >= 5) cr2(fi, cc(xa, fi), "warm:ca10") else NAR
      R3c[[length(R3c) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], `Verhouding van OR per 10 min stilstand, warm versus kouder` = ci(ri), `P interactie` = fp(ri$p)) } }
  # ---- 4. arrest duration by temperature ----
  xa0 <- d[arrest == 1 & !is.na(ca10) & !is.na(temp_min)]; xa0[, `:=`(warmer = 1L - deep, t25 = (temp_min - 25) / 2)]
  for (v in intersect(c("dzh", "d30", "d1y", "stroke_def", "renal", "gi", "distal", "vent24"), names(LAB))) { x <- xa0[!is.na(get(v)) & year <= end_of(v)]
    for (an in c("Patienten", "Binnen centrum")) { adj <- c(keep(BASE, x), if (an == "Binnen centrum") "factor(centrum)")
      f1 <- as.formula(paste(v, "~ ca10 * deep +", paste(adj, collapse = " + "))); f2 <- as.formula(paste(v, "~ ca10 * warmer +", paste(adj, collapse = " + ")))
      f3 <- as.formula(paste(v, "~ ca10 * t25 +", paste(adj, collapse = " + "))); xx <- cc(x, f1); ev <- sum(xx[[v]] == 1); evd <- sum(xx$deep == 1 & xx[[v]] == 1)
      ok <- ev >= 20 && evd >= 8 && (ev - evd) >= 8
      rw <- if (ok) cr2(f1, xx, "ca10") else NAR; rd <- if (ok) cr2(f2, xx, "ca10") else NAR; ri <- if (ok) cr2(f1, xx, "ca10:deep") else NAR; rc <- if (ev >= 20) cr2(f3, xx, "ca10:t25") else NAR
      R4[[length(R4) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], Analyse = an, n = nrow(xx), Events = ev, `Events <=20 C` = evd,
        `OR per 10 min, nadir <=20 C` = ci(rd), `OR per 10 min, nadir >20 C` = ci(rw), `Verhouding` = ci(ri), `P interactie` = fp(ri$p),
        `Verhouding per 2 C warmer (continu)` = ci(rc), `P interactie continu` = fp(rc$p)) }
    if (v %in% c("dzh", "d1y", "renal", "distal")) { f1 <- as.formula(paste(v, "~ ca10 * deep +", paste(keep(BASE, x), collapse = " + "))); xx <- cc(x, f1)
      if (sum(xx[[v]] == 1) >= 20 && sum(xx$deep == 1 & xx[[v]] == 1) >= 8) { at <- c(2, 3, 4, 5, 6, 7, 8)
        std <- function(z) tryCatch({ m <- suppressWarnings(glm(f1, binomial, z)); unlist(lapply(c(1, 0), function(k) vapply(at, function(a) mean(predict(m, copy(xx)[, `:=`(ca10 = a, deep = k)], type = "response")), 0))) }, error = function(e) rep(NA_real_, 2 * length(at)))
        est <- std(xx); cn <- unique(xx$centrum); bs <- if (NB > 0) t(replicate(NB, std(rbindlist(lapply(sample(cn, replace = TRUE), function(k) xx[centrum == k]))))) else NULL
        lo <- if (is.null(bs)) NA else apply(bs, 2, quantile, .025, na.rm = TRUE); hi <- if (is.null(bs)) NA else apply(bs, 2, quantile, .975, na.rm = TRUE)
        R4b[[length(R4b) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], Temperatuur = rep(c("Nadir <=20 C", "Nadir >20 C"), each = length(at)), `Duur stilstand (min)` = rep(at * 10, 2),
          `Gestandaardiseerd risico % (95%-interval)` = sprintf("%.1f (%.1f-%.1f)", 100 * est, 100 * lo, 100 * hi)) } }
    x[, band := cut(ca10 * 10, c(0, 30, 40, 60, Inf), c("<30", "30-39", "40-59", ">=60"), right = FALSE)]
    R4c[[length(R4c) + 1]] <- dcast(x[, .(cel = sprintf("%d/%d (%.1f)", sum(get(v) == 1), .N, 100 * mean(get(v) == 1))), by = .(Temperatuur = ifelse(deep == 1, "Nadir <=20 C", "Nadir >20 C"), band)],
      Temperatuur ~ band, value.var = "cel")[, `:=`(Groep = g, Uitkomst = LAB[[v]])][, c("Groep", "Uitkomst", "Temperatuur", intersect(c("<30", "30-39", "40-59", ">=60"), levels(x$band))), with = FALSE] }
  # ---- 5. centre-years with at least 90% of temperatures recorded ----
  cy <- d[, .(n = .N, rec = mean(!is.na(temp_min))), by = .(centrum, year)]; d <- merge(d, cy[, .(centrum, year, cy_ok = as.integer(n >= 5 & rec >= .9))], by = c("centrum", "year"))
  R5n[[g]] <- data.table(Groep = g, Patienten = nrow(d), `Met temperatuur` = sum(!is.na(d$temp_min)), `Centrumjaren` = nrow(cy), `Centrumjaren >= 90% geregistreerd` = sum(cy$n >= 5 & cy$rec >= .9),
                         `Patienten daarin` = sum(d$cy_ok == 1), `Centra daarin` = uniqueN(d[cy_ok == 1, centrum]))
  for (e in list(c("deep", "Diepe hypothermie (<=20 C) versus warmer"), c("tlow2", "Nadirtemperatuur, per 2 C kouder"), c("warm", "Nadir > 28 C versus kouder")))
    for (v in intersect(c("dzh", "d30", "d1y", "stroke_def", "renal", "distal"), names(LAB))) {
      r1 <- two(d[!is.na(temp_min)], v, e[1]); r2 <- two(d[cy_ok == 1 & !is.na(temp_min)], v, e[1])
      R5[[length(R5) + 1]] <- data.table(Groep = g, Blootstelling = e[2], Uitkomst = LAB[[v]], `n alle` = r1$n, `Alle: patienten` = r1$Patienten, P = r1$P, `Alle: binnen centrum` = r1$`Binnen centrum`, `P ` = r1$`P `,
        `n >=90%` = r2$n, `>=90%: patienten` = r2$Patienten, `P  ` = r2$P, `>=90%: binnen centrum` = r2$`Binnen centrum`, `P   ` = r2$`P `) }
  # ---- 6. arrest duration in subgroups ----
  xs <- d[arrest == 1 & !is.na(ca10)]
  xs[, s_age := as.integer(age >= 70)]; if ("egfr" %in% names(xs)) xs[, s_egfr := as.integer(egfr < 60)]; xs[, s_redo := as.integer(prior_cs == 1)]
  xs[, s_dist := as.integer((!is.na(desc_inv) & desc_inv == 1) | (!is.na(hybrid_fet) & hybrid_fet == 1))]; xs[, s_deep := deep]
  SG <- list(s_age = c("Leeftijd >= 70 jaar", "Leeftijd < 70 jaar"), s_egfr = c("eGFR < 60", "eGFR >= 60"), s_redo = c("Eerdere hartoperatie", "Geen eerdere hartoperatie"),
             s_dist = c("Descendens of FET", "Geen descendens of FET"))
  for (s in intersect(names(SG), names(xs))) for (v in intersect(c("d30", "d1y", "renal", "distal", "stroke_def"), names(LAB))) { x <- xs[!is.na(get(v)) & year <= end_of(v) & !is.na(get(s))]; x[, sub1 := get(s)]; x[, sub0 := 1L - sub1]
    adj <- c(keep(BASE, x), "factor(centrum)"); f1 <- as.formula(paste(v, "~ ca10 * sub1 +", paste(adj, collapse = " + "))); f0 <- as.formula(paste(v, "~ ca10 * sub0 +", paste(adj, collapse = " + ")))
    xx <- cc(x, f1); e1 <- sum(xx$sub1 == 1 & xx[[v]] == 1); e0 <- sum(xx$sub1 == 0 & xx[[v]] == 1); ok <- e1 >= 8 && e0 >= 8 && (e1 + e0) >= 20
    r0 <- if (ok) cr2(f1, xx, "ca10") else NAR; r1 <- if (ok) cr2(f0, xx, "ca10") else NAR; ri <- if (ok) cr2(f1, xx, "ca10:sub1") else NAR
    R6[[length(R6) + 1]] <- data.table(Groep = g, Uitkomst = LAB[[v]], Subgroep = SG[[s]][1], `n / events` = sprintf("%d / %d", sum(xx$sub1 == 1), e1), `OR per 10 min stilstand` = ci(r1),
      `Tegenover` = SG[[s]][2], `n / events ` = sprintf("%d / %d", sum(xx$sub1 == 0), e0), `OR per 10 min stilstand ` = ci(r0), `P interactie` = fp(ri$p)) }
  # ---- 7. combined distal organ outcome ----
  if ("distal" %in% names(d)) for (e in list(c("deep", "Diepe hypothermie (<=20 C) versus warmer"), c("tlow2", "Nadirtemperatuur, per 2 C kouder"), c("arrest", "Circulatiestilstand, ja versus nee"),
                                              c("ca10", "Duur circulatiestilstand, per 10 min"), c("cpb30", "ECC-duur, per 30 min")))
    for (v in c("renal", "gi", "distal")) R7[[length(R7) + 1]] <- cbind(Groep = g, Blootstelling = e[2], Uitkomst = LAB[[v]], two(d, v, e[1]))
  # ---- 8. broader adjustment ----
  for (e in list(c("deep", "Diepe hypothermie (<=20 C) versus warmer"), c("tlow2", "Nadirtemperatuur, per 2 C kouder"), c("warm", "Nadir > 28 C versus kouder"),
                 c("arrest", "Circulatiestilstand, ja versus nee"), c("ca10", "Duur circulatiestilstand, per 10 min"), c("cpb30", "ECC-duur, per 30 min")))
    for (v in intersect(c("dzh", "d30", "d1y", "stroke_def", "renal", "distal"), names(LAB))) { r1 <- two(d, v, e[1]); r2 <- two(d, v, e[1], extra = WIDE)
      R8[[length(R8) + 1]] <- data.table(Groep = g, Blootstelling = e[2], Uitkomst = LAB[[v]], `n hoofd` = r1$n, `Hoofd: patienten` = r1$Patienten, P = r1$P, `Hoofd: binnen centrum` = r1$`Binnen centrum`, `P ` = r1$`P `,
        `n breed` = r2$n, `Breed: patienten` = r2$Patienten, `P  ` = r2$P, `Breed: binnen centrum` = r2$`Binnen centrum`, `P   ` = r2$`P `) }
}
bind <- function(l) rbindlist(l, fill = TRUE)
T <- list(R1 = bind(R1), R1b = bind(R1b), R1c = bind(R1c), R2 = bind(R2), R2b = bind(R2b), R3 = bind(R3), R3b = bind(R3b), R3c = bind(R3c), R4 = bind(R4), R4b = bind(R4b), R4c = bind(R4c),
          R5n = bind(R5n), R5 = bind(R5), R6 = bind(R6), R7 = bind(R7), R8 = bind(R8))
for (n in names(T)) if (nrow(T[[n]])) write_out(T[[n]], SUB, paste0("vervolg_", n))
out <- c(sprintf("ARTIKEL 3: AANVULLENDE ANALYSES (%s, geisoleerde boogoperaties) - %s", group_def(), format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "1a. PATIENTEN ZONDER EN MET CIRCULATIESTILSTAND", pr(T$R1), "",
  "1b. AANDEEL ZONDER STILSTAND PER CENTRUM", pr(T$R1b), "",
  "1c. GEEN STILSTAND VERSUS STILSTAND: GECORRIGEERDE OR (CR2)", pr(T$R1c), "",
  "2a. STERFTE TOT DAG 30, VAN DAG 31 TOT 1 JAAR, EN TOT 1 JAAR NAAR TEMPERATUUR: GECORRIGEERDE OR (CR2)", pr(T$R2), "",
  "2b. STERFTE VAN DAG 31 TOT 1 JAAR PER TEMPERATUURCATEGORIE (PATIENTEN LEVEND OP DAG 30)", pr(T$R2b), "",
  "3a. NADIR > 28 C EN BEROERTE: WEGLATEN VAN EEN CENTRUM PER KEER", pr(T$R3), "",
  "3b. BEROERTE NAAR TEMPERATUUR EN DUUR VAN DE STILSTAND (PATIENTEN MET STILSTAND)", pr(T$R3b), "",
  "3c. NADIR > 28 C EN DUUR VAN DE STILSTAND: INTERACTIE", pr(T$R3c), "",
  "4a. DUUR VAN DE STILSTAND EN UITKOMST NAAR TEMPERATUUR: OR PER 10 MIN EN INTERACTIE (CR2)", pr(T$R4), "",
  "4b. CURVES: GESTANDAARDISEERD RISICO NAAR DUUR VAN DE STILSTAND, NADIR <=20 C EN >20 C", pr(T$R4b), "",
  "4c. RUWE UITKOMST n/N (%) NAAR DUUR VAN DE STILSTAND (MIN) EN TEMPERATUUR", pr(T$R4c), "",
  "5a. CENTRUMJAREN MET MINSTENS 90% VAN DE TEMPERATUREN GEREGISTREERD", pr(T$R5n), "",
  "5b. TEMPERATUUR EN UITKOMST: ALLE PATIENTEN MET TEMPERATUUR EN ALLEEN DIE CENTRUMJAREN (CR2)", pr(T$R5), "",
  "6. DUUR VAN DE STILSTAND IN SUBGROEPEN: OR PER 10 MIN BINNEN CENTRUM EN INTERACTIE (CR2)", pr(T$R6), "",
  "7. NIERFALEN, GASTRO-INTESTINALE COMPLICATIE EN DE COMBINATIE: GECORRIGEERDE OR (CR2)", pr(T$R7), "",
  sprintf("8. BREDERE CORRECTIE: HOOFDMODEL PLUS %s (CR2)", paste(unique(unlist(lapply(WIDE, function(z) all.vars(as.formula(paste("~", z)))))), collapse = ", ")), pr(T$R8))
f_out <- file.path(out_dir(SUB), "overzicht_vervolg.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
