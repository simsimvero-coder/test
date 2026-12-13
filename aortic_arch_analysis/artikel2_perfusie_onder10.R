# =============================================================================
# artikel2_perfusie_onder10.R  (standalone; run after run_all.R)   Paper 2.
# Perfusion characteristics in centre-years with fewer than 10 versus 10 or more operations
# of the same group, non-acute and acute separately (arch operations without concomitant
# CABG or mitral, tricuspid or pulmonary valve surgery, D1, 2018-2024; all patients).
# Proportions: deep hypothermia (nadir <= 20 C) and circulatory arrest. Continuous: CPB time,
# aortic cross-clamp time, nadir temperature and duration of circulatory arrest (patients with
# arrest only); a recorded duration of 0 minutes counts as missing.
# p and 95% CI: regression of the characteristic on the volume group with CR2 variance by centre;
# odds ratio for proportions, difference in means for continuous characteristics; * p < .05.
# Output: results/complete_case/volume_perfusion_below10/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_perfusion_below10"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_perfusie_onder10")
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_perfusie_onder10: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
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
for (q in c("ca_min", "ecc_min", "aox_min")) if (!q %in% names(d0)) d0[, (q) := NA_real_]
d0[, `:=`(arrest = as.integer(circ_arrest_b), deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)),
          ca_dur = fifelse(circ_arrest_b == 1 & ca_min > 0, as.numeric(ca_min), NA_real_),
          cpb = fifelse(ecc_min > 0, as.numeric(ecc_min), NA_real_), clamp = fifelse(aox_min > 0, as.numeric(aox_min), NA_real_))]
# estimate, 95% CI and p of the volume group (< 10 versus >= 10), CR2 by centre with Satterthwaite degrees of freedom
pcl <- function(m, x) tryCatch({ r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r <- r[r$Coef == "low", ]
  tq <- qt(.975, r$df_Satt); c(r$beta, r$beta - tq * r$SE, r$beta + tq * r$SE, r$p_Satt) }, error = function(e) rep(NA_real_, 4))
fps <- function(p) ifelse(is.na(p), "-", paste0(fp(p), ifelse(p < .05, "*", "")))
med <- function(z) if (!length(z)) "-" else sprintf("%.1f [%.1f-%.1f]", median(z), quantile(z, .25), quantile(z, .75))
pct <- function(z) if (!length(z)) "-" else sprintf("%d/%d (%.1f)", sum(z == 1), length(z), 100 * mean(z == 1))
BIN <- c(deep = "Diepe hypothermie (<=20 C), n/N (%)", arrest = "Circulatoir arrest, n/N (%)")
CONT <- c(cpb = "CPB-duur (min)", clamp = "Aortaklemtijd (min)", temp_min = "Nadirtemperatuur (C)", ca_dur = "Duur circulatoir arrest (min), patienten met arrest")
N <- list(); TB <- list(); TC <- list()
for (g in GR) { x <- d0[grp == g & year >= P0 & year <= P1 & !is.na(vol_own)]; x[, low := as.integer(vol_own < 10)]
  N[[length(N) + 1]] <- data.table(Groep = g, `Patienten < 10 per centrumjaar` = sum(x$low == 1), `Patienten >= 10 per centrumjaar` = sum(x$low == 0),
    `Centrumjaren < 10` = uniqueN(x[low == 1, paste(centrum, year)]), `Centrumjaren >= 10` = uniqueN(x[low == 0, paste(centrum, year)]),
    `Centra met een jaar < 10` = uniqueN(x[low == 1]$centrum), `Centra met een jaar >= 10` = uniqueN(x[low == 0]$centrum))
  for (v in names(BIN)) { y <- x[!is.na(get(v))]; ok <- uniqueN(y$low) == 2 && uniqueN(y[[v]]) == 2
    TB[[length(TB) + 1]] <- data.table(Groep = g, Kenmerk = BIN[[v]], `< 10 per centrumjaar` = pct(y[low == 1][[v]]), `>= 10 per centrumjaar` = pct(y[low == 0][[v]]),
      `OR < 10 versus >= 10 (95% BI)` = if (ok) { e <- pcl(glm(as.formula(paste(v, "~ low")), binomial, y), y); if (is.na(e[1])) "-" else sprintf("%.2f (%.2f-%.2f)", exp(e[1]), exp(e[2]), exp(e[3])) } else "-",
      `p (clustering-gecorrigeerd)` = if (ok) fps(pcl(glm(as.formula(paste(v, "~ low")), binomial, y), y)[4]) else "-") }
  for (v in names(CONT)) { y <- x[!is.na(get(v))]; ok <- uniqueN(y$low) == 2 && nrow(y) >= 20
    TC[[length(TC) + 1]] <- data.table(Groep = g, Kenmerk = CONT[[v]], `< 10: mediaan [IQR]` = med(y[low == 1][[v]]), `< 10: n met gegevens` = sum(y$low == 1),
      `>= 10: mediaan [IQR]` = med(y[low == 0][[v]]), `>= 10: n met gegevens` = sum(y$low == 0),
      `Verschil in gemiddelde, < 10 min >= 10 (95% BI)` = if (ok) { e <- pcl(lm(as.formula(paste(v, "~ low")), y), y); if (is.na(e[1])) "-" else sprintf("%+.1f (%+.1f tot %+.1f)", e[1], e[2], e[3]) } else "-",
      `p (clustering-gecorrigeerd)` = if (ok) fps(pcl(lm(as.formula(paste(v, "~ low")), y), y)[4]) else "-") } }
N <- rbindlist(N); TB <- rbindlist(TB); TC <- rbindlist(TC)
write_out(N, SUB, "aantallen"); write_out(TB, SUB, "proporties"); write_out(TC, SUB, "continu")
pr <- function(x) capture.output(print(x, nrows = 300, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 2: PERFUSIE IN CENTRUMJAREN MET MINDER DAN 10 EN MET 10 OF MEER OPERATIES (D1, %d-%d) - %s", P0, P1, format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "1. AANTALLEN PER GROEP", pr(N), "", "2. PROPORTIES", pr(TB), "", "3. CONTINUE KENMERKEN", pr(TC), "",
  "* p < .05. p en 95% BI uit regressie van het kenmerk op de volumegroep, CR2 per centrum met Satterthwaite-vrijheidsgraden.")
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_perfusie_onder10.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
