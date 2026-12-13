# =============================================================================
# artikel2_perfusie_correctie.R  (standalone; run after run_all.R)   Paper 2.
# Does the perfusion strategy explain the association between volume and outcome?
# Cohort as in the main analysis of paper 2 (isolated arch operations, D1, 2018-2024).
# The volume estimates (per 10 operations, below versus from 10 and 15 per year, and the
# slope below the breakpoint of the main model) are given without and with adjustment for
# circulatory arrest, nadir temperature and deep hypothermia, and extent (descending aorta,
# root, FET/hybrid). Models with temperature use the patients with temperature recorded;
# the main model is repeated in the same patients. Also the OR of each perfusion variable.
# Adjustment: age (spline), sex, logit EuroSCORE II, previous cardiac surgery, year. CR2.
# No bootstrap. Output: results/complete_case/volume_perfusion_adjusted/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_perfusion_adjusted"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_perfusie_correctie")
B_ABS <- as.integer(Sys.getenv("ARCH_ABS_BOOT", "300"))
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_perfusie_correctie: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
iso <- function(d) !(is1(d$conc_cabg) | is1(d$mklepchir) | is1(d$tklepchir) | is1(d$pklepchir))
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
N_ALL <- nrow(d0); d0 <- d0[iso(d0)]; cohort <- cohort[iso(cohort)]
log_msg("Isolated arch operations: ", nrow(d0), " of ", N_ALL, " patients analysed")
d0[, `:=`(grp = group_of(d0, "D1"), centrum = as.character(centrum), opmort = any1(dzh, d30))]
cohort[, `:=`(grp = group_of(cohort, "D1"), centrum = as.character(centrum))]
GR <- group_labels("D1"); ACU <- "Acute"; NON <- setdiff(GR, ACU)
vg <- dcast(cohort[!is.na(grp), .N, by = .(centrum, year, grp)], centrum + year ~ grp, value.var = "N", fill = 0)
setnames(vg, c(ACU, NON), c("vol_acute", "vol_nonacute"))
d0 <- merge(d0[!is.na(grp)], vg, by = c("centrum", "year"), all.x = TRUE)
d0[, vol_own := fifelse(grp == ACU, vol_acute, vol_nonacute)]
d0[, major_p2 := any1(stroke_def, stroke_nodef, renal, gi)]
d0[, n_compl := rowSums(cbind(any1(stroke_def, stroke_nodef), renal, gi) == 1, na.rm = TRUE)]
d0[, `:=`(ftr_dzh = fifelse(major_p2 %in% 1, dzh, NA_integer_), ftr_d30 = fifelse(major_p2 %in% 1, d30, NA_integer_), ftr_d1y = fifelse(major_p2 %in% 1, d1y, NA_integer_))]
OUTS <- c(opmort = "Operative mortality", dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality",
          ftr_dzh = "Failure to rescue, in hospital", ftr_d30 = "Failure to rescue, 30 days", ftr_d1y = "Failure to rescue, one year")
rhs0 <- paste(c("year_c", covar_terms(COVARS_M1, specs)), collapse = " + ")
end_of <- function(v) if (v %in% c("d1y", "ftr_d1y")) min(CONFIG$d1y_last_year, P1) else P1
mdata <- function(g, v, p0) { d <- d0[grp == g & year >= p0 & year <= end_of(v) & !is.na(get(v))]
  d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum", if (startsWith(v, "ftr")) "n_compl"), with = FALSE])] }
cr2 <- function(m, d, term) tryCatch({ r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = d$centrum, test = "Satterthwaite"); r <- r[r$Coef == term, ]
  tq <- qt(.975, r$df_Satt); c(exp(r$beta), exp(r$beta - tq * r$SE), exp(r$beta + tq * r$SE), r$p_Satt, r$df_Satt) }, error = function(e) rep(NA_real_, 5))
ci <- function(x) if (is.na(x[1])) "-" else sprintf("%.2f (%.2f-%.2f)", x[1], x[2], x[3])
ri <- function(f, d, term) tryCatch({ m <- fit_mixed(f, d, binomial()); e <- summary(m$fit)$coefficients[term, ]
  c(exp(e[1]), exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2]), e[4]) }, error = function(e) rep(NA_real_, 4))
naive <- function(m, term) { e <- summary(m)$coefficients[term, ]; c(exp(e[1]), exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2]), e[4]) }
rcs_basis <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("vs", seq_len(ncol(m))); m }
seg <- function(y, X, vol, ks) { dev <- vapply(ks, function(k) suppressWarnings(glm.fit(cbind(X, pmin(vol, k), pmax(vol - k, 0)), y, family = binomial()))$deviance, 0)
  i <- which.min(dev); c(psi = ks[i], dev = dev[i]) }

P0 <- 2018L; fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
z0 <- function(x) fifelse(is.na(x), 0L, as.integer(x))
MAIN <- c(d30 = "30-day mortality", dzh = "In-hospital mortality", d1y = "One-year mortality", ftr_d30 = "Failure to rescue, 30 days")
d0[, `:=`(arrest = as.integer(circ_arrest_b), deep = as.integer(temp_min <= 20), temp2 = temp_min / 2, descx = z0(desc_inv), rootx = z0(root_inv), fetx = z0(hybrid_fet))]
c1 <- function(x) if (is.na(x[1])) "-" else sprintf("%.2f (%.2f-%.2f)", x[1], x[2], x[3])
T1 <- list(); T2 <- list()
for (g in GR) for (v in names(MAIN)) { rhs <- if (startsWith(v, "ftr")) paste(rhs0, "+ n_compl") else rhs0
  d <- mdata(g, v, P0); if (sum(d[[v]] == 1) < 20) next
  d[, `:=`(vol10 = vol_own / 10, low10 = as.integer(vol_own < 10), low15 = as.integer(vol_own < 15))]
  X <- model.matrix(as.formula(paste("~", rhs)), d); ks <- unique(as.numeric(quantile(d$vol_own, seq(.10, .90, by = .02)))); psi <- if (length(ks) >= 5) seg(d[[v]], X, d$vol_own, ks)[["psi"]] else NA_real_
  if (!is.na(psi)) d[, `:=`(v_below = pmin(vol_own, psi), v_above = pmax(vol_own - psi, 0))]
  dt <- d[!is.na(temp_min) & !is.na(arrest)]; da <- d[!is.na(arrest)]
  SETS <- list(list("Hoofdmodel, alle patienten", d, NULL), list("Plus circulatiestilstand", da, "arrest"),
               list("Hoofdmodel, patienten met temperatuur", dt, NULL), list("Plus nadirtemperatuur en diepe hypothermie", dt, c("temp2", "deep")),
               list("Plus stilstand, temperatuur en diepe hypothermie", dt, c("arrest", "temp2", "deep")),
               list("Plus stilstand, temperatuur, diepe hypothermie, descendens, wortel, FET", dt, c("arrest", "temp2", "deep", "descx", "rootx", "fetx")))
  for (s in SETS) { x <- s[[2]]; ex <- s[[3]]; ex <- ex[vapply(ex, function(q) uniqueN(x[[q]]) > 1, logical(1))]; r <- paste(c(rhs, ex), collapse = " + "); ev <- sum(x[[v]] == 1)
    lim <- function(lv) if (sum(x[[lv]] == 1 & x[[v]] == 1) >= 5 && sum(x[[lv]] == 0 & x[[v]] == 1) >= 5) cr2(glm(as.formula(paste(v, "~", lv, "+", r)), binomial, x), x, lv) else rep(NA_real_, 5)
    a <- cr2(glm(as.formula(paste(v, "~ vol10 +", r)), binomial, x), x, "vol10"); l10 <- lim("low10"); l15 <- lim("low15")
    b <- if (!is.na(psi) && !startsWith(v, "ftr") && ev >= 30) cr2(glm(as.formula(paste(v, "~ v_below + v_above +", r)), binomial, x), x, "v_below") else rep(NA_real_, 5)
    T1[[length(T1) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], Model = s[[1]], n = nrow(x), Events = ev, `OR per 10 operaties` = c1(a), P = fp(a[4]),
      `OR < 10 versus >= 10 per jaar` = c1(l10), `P ` = fp(l10[4]), `OR < 15 versus >= 15 per jaar` = c1(l15), `P  ` = fp(l15[4]),
      Knikpunt = if (is.na(b[1])) "-" else as.character(round(psi, 1)), `OR per extra operatie onder het knikpunt` = c1(b), `P   ` = fp(b[4])) }
  ex <- c("arrest", "temp2", "deep"); ex <- ex[vapply(ex, function(q) uniqueN(dt[[q]]) > 1, logical(1))]
  for (vt in c("zonder volume", "met volume")) { r <- paste(c(rhs, ex, if (vt == "met volume") "vol10"), collapse = " + "); m <- glm(as.formula(paste(v, "~", r)), binomial, dt)
    g1 <- function(q) if (q %in% ex) cr2(m, dt, q) else rep(NA_real_, 5); a <- g1("arrest"); b <- g1("temp2"); cc <- g1("deep")
    T2[[length(T2) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], Model = vt, n = nrow(dt), Events = sum(dt[[v]] == 1), `Circulatiestilstand, ja versus nee` = c1(a), P = fp(a[4]),
      `Nadirtemperatuur, per 2 C warmer` = c1(b), `P ` = fp(b[4]), `Diepe hypothermie (<=20 C)` = c1(cc), `P  ` = fp(cc[4])) } }
T1 <- rbindlist(T1); T2 <- rbindlist(T2); write_out(T1, SUB, "perfusie_correctie_T1"); write_out(T2, SUB, "perfusie_correctie_T2")
pr <- function(x) if (!nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 3000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 2: VOLUME EN UITKOMST MET CORRECTIE VOOR PERFUSIE (D1, geisoleerde boogoperaties, %d-%d) - %s", P0, P1, format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "1. VOLUME-EFFECT ZONDER EN MET CORRECTIE VOOR PERFUSIE EN UITGEBREIDHEID (CR2)", pr(T1), "",
  "2. PERFUSIEVARIABELEN IN HETZELFDE MODEL, ZONDER EN MET VOLUME (CR2)", pr(T2))
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_perfusie_correctie.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
