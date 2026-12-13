# =============================================================================
# artikel2_figuurdata.R  (standalone; run after run_all.R)   Paper 2.
# Data for figures 2 and 3 of paper 2 (arch operations without concomitant CABG or mitral,
# tricuspid or pulmonary valve surgery, D1, 2018-2024), acute and non-acute.
#   A. Segmented model: case-mix-standardised mortality along the fitted segmented line
#      (30-day and in-hospital mortality), with a percentile band from a bootstrap of
#      centres in which the change-point is estimated again, and the bootstrap distribution
#      of the change-point.
#   B. Case-mix-standardised survival at three annual centre volumes, from the Cox model of
#      the main analysis: the curve for a volume is the mean of the predicted curves of all
#      patients with their own covariates and that volume. From the operation and from day 30
#      among patients alive at day 30, with a percentile interval from a bootstrap of centres
#      and the number of patients at risk.
# Bootstraps: ARCH_FIG_BOOT (default 500). Output: results/complete_case/volume_figure_data/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_figure_data"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_figuurdata")
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_figuurdata: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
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


suppressMessages(library(survival))
P0 <- 2018L; NB <- as.integer(Sys.getenv("ARCH_FIG_BOOT", "500"))
VOLS <- list(c(10, 20, 30), c(5, 10, 20)); names(VOLS) <- c(ACU, NON)
TG <- c(30 / 365.25, .25, .5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5)
f0 <- as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs0))
# Breslow baseline hazard written out, so that every bootstrap sample uses its own data
std_curves <- function(x, vols, tg) { m <- coxph(f0, x); b <- coef(m); ok <- !is.na(b); tm <- delete.response(terms(m))
  lin <- function(y) drop(model.matrix(tm, y)[, names(b)[ok], drop = FALSE] %*% b[ok])
  r <- exp(lin(x)); o <- order(x$t_years); tt <- x$t_years[o]; ev <- x$status[o]; rs <- rev(cumsum(rev(r[o])))[match(tt, tt)]
  inc <- ev / rs; H0 <- vapply(tg, function(t) sum(inc[tt <= t]), 0)
  sapply(vols, function(v) { lp <- lin(copy(x)[, vol10 := v / 10]); vapply(H0, function(h) mean(exp(-h * exp(lp))), 0) }) }
# ---- A. segmented model: standardised mortality along the fitted line ----
SEGC <- list(); SEGP <- list(); SEGI <- list()
seg_curve <- function(y, X, vol, grid) { ks <- unique(as.numeric(quantile(vol, seq(.10, .90, by = .02)))); if (length(ks) < 5) stop("too few volumes")
  k <- seg(y, X, vol, ks)[["psi"]]; f <- suppressWarnings(glm.fit(cbind(X, pmin(vol, k), pmax(vol - k, 0)), y, family = binomial())); cf <- f$coefficients
  if (!isTRUE(f$converged) || anyNA(tail(cf, 2))) stop("no fit"); cf[is.na(cf)] <- 0; nb <- length(cf); base <- drop(X %*% cf[seq_len(nb - 2)])
  c(k, vapply(grid, function(g) mean(plogis(base + cf[nb - 1] * min(g, k) + cf[nb] * max(g - k, 0))), 0)) }
for (g in GR) for (v in c("d30", "dzh")) { d <- mdata(g, v, P0); ev <- sum(d[[v]] == 1); if (ev < 30) next
  log_msg("A. ", g, " / ", v, " (", NB, " bootstraps)")
  X <- model.matrix(as.formula(paste("~", rhs0)), d); y <- d[[v]]; vol <- d$vol_own; grid <- seq(max(1, floor(quantile(vol, .02))), ceiling(quantile(vol, .98)))
  e0 <- seg_curve(y, X, vol, grid); cs <- split(seq_len(nrow(d)), d$centrum)
  bt <- lapply(seq_len(NB), function(i) { ii <- unlist(cs[sample(length(cs), replace = TRUE)], use.names = FALSE); tryCatch(seg_curve(y[ii], X[ii, , drop = FALSE], vol[ii], grid), error = function(e) NULL) })
  bt <- do.call(rbind, bt[!vapply(bt, is.null, logical(1))]); lab <- c(d30 = "30-day mortality", dzh = "In-hospital mortality")[[v]]
  SEGC[[length(SEGC) + 1]] <- data.table(Groep = g, Uitkomst = lab, `Operaties per jaar` = grid, `Sterfte (%)` = round(100 * e0[-1], 2),
    Ondergrens = round(100 * apply(bt[, -1, drop = FALSE], 2, quantile, .025), 2), Bovengrens = round(100 * apply(bt[, -1, drop = FALSE], 2, quantile, .975), 2))
  kk <- round(bt[, 1]); SEGP[[length(SEGP) + 1]] <- data.table(Groep = g, Uitkomst = lab, Knikpunt = sort(unique(kk)))[, `Aantal bootstraps` := vapply(Knikpunt, function(z) sum(kk == z), 0L)][, `Aandeel (%)` := round(100 * `Aantal bootstraps` / length(kk), 1)]
  SEGI[[length(SEGI) + 1]] <- data.table(Groep = g, Uitkomst = lab, n = nrow(d), Events = ev, Knikpunt = round(e0[1], 1), `Knikpunt 2.5-97.5 percentiel` = sprintf("%.1f-%.1f", quantile(bt[, 1], .025), quantile(bt[, 1], .975)),
    `Mediaan knikpunt bootstrap` = round(median(bt[, 1]), 1), `Geslaagde bootstraps` = sprintf("%d/%d", nrow(bt), NB)) }
SEGC <- rbindlist(SEGC); SEGP <- rbindlist(SEGP); SEGI <- rbindlist(SEGI)
write_out(SEGC, SUB, "segmentmodel_curve"); write_out(SEGP, SUB, "segmentmodel_knikpunt_bootstrap"); write_out(SEGI, SUB, "segmentmodel_info")
# ---- B. standardised survival ----
OUT <- list(); RISK <- list(); HR <- list()
sv <- d0[year >= P0 & year <= P1 & !is.na(time_d) & !is.na(status)][, t_years := pmax(time_d, .5) / 365.25]
for (g in GR) { d <- sv[grp == g]; d <- d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum", "vol_own"), with = FALSE])]; d[, vol10 := vol_own / 10]
  l <- d[time_d > 30]; l[, t_years := (time_d - 30) / 365.25]
  for (k in list(list("Vanaf de operatie", d, TG), list("Vanaf dag 30, patienten in leven op dag 30", l, TG[TG >= .25]))) { x <- k[[2]]; tg <- k[[3]]; tg <- tg[tg <= max(x$t_years)]
    log_msg("B. ", g, " / ", k[[1]], ": ", nrow(x), " patients, ", sum(x$status == 1), " deaths, ", NB, " bootstraps")
    est <- std_curves(x, VOLS[[g]], tg); cs <- split(seq_len(nrow(x)), x$centrum)
    bt <- lapply(seq_len(NB), function(i) tryCatch(std_curves(x[unlist(cs[sample(length(cs), replace = TRUE)], use.names = FALSE)], VOLS[[g]], tg), error = function(e) NULL)); bt <- bt[!vapply(bt, is.null, logical(1))]
    A <- array(unlist(bt), c(length(tg), length(VOLS[[g]]), length(bt)))
    for (j in seq_along(VOLS[[g]])) OUT[[length(OUT) + 1]] <- data.table(Groep = g, Analyse = k[[1]], `Operaties per jaar` = VOLS[[g]][j], Jaar = round(tg, 2),
      `Overleving (%)` = round(100 * est[, j], 1), Ondergrens = round(100 * apply(A[, j, , drop = FALSE], 1, quantile, .025, na.rm = TRUE), 1), Bovengrens = round(100 * apply(A[, j, , drop = FALSE], 1, quantile, .975, na.rm = TRUE), 1))
    RISK[[length(RISK) + 1]] <- data.table(Groep = g, Analyse = k[[1]], Jaar = c(0, 1, 2, 3, 4, 5), `Patienten at risk` = vapply(c(0, 1, 2, 3, 4, 5), function(t) sum(x$t_years >= t), 0L),
      `Cumulatief overleden` = vapply(c(0, 1, 2, 3, 4, 5), function(t) sum(x$status == 1 & x$t_years <= t), 0L))
    m <- coxph(as.formula(paste("Surv(t_years, status) ~ vol10 +", rhs0, "+ cluster(centrum)")), x); s <- summary(m)$coefficients["vol10", ]; tq <- qt(.975, uniqueN(x$centrum) - 1)
    HR[[length(HR) + 1]] <- data.table(Groep = g, Analyse = k[[1]], n = nrow(x), Sterfgevallen = sum(x$status == 1), `Geslaagde bootstraps` = sprintf("%d/%d", length(bt), NB),
      `HR per 10 operaties (95% BI)` = sprintf("%.2f (%.2f-%.2f)", exp(s[["coef"]]), exp(s[["coef"]] - tq * s[["robust se"]]), exp(s[["coef"]] + tq * s[["robust se"]]))) } }
OUT <- rbindlist(OUT); RISK <- rbindlist(RISK); HR <- rbindlist(HR)
W <- dcast(OUT[, .(Groep, Analyse, Jaar, v = paste0(`Operaties per jaar`, " per jaar"), txt = sprintf("%.1f (%.1f-%.1f)", `Overleving (%)`, Ondergrens, Bovengrens))], Groep + Analyse + Jaar ~ v, value.var = "txt")
write_out(OUT, SUB, "gestandaardiseerde_overleving"); write_out(RISK, SUB, "at_risk"); write_out(HR, SUB, "hr")
pr <- function(x) capture.output(print(x, nrows = 3000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 2: GEGEVENS VOOR FIGUUR 2 EN 3 (D1, %d-%d, %d bootstraps) - %s", P0, P1, NB, format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "A1. SEGMENTMODEL: KNIKPUNT", pr(SEGI), "", "A2. SEGMENTMODEL: GESTANDAARDISEERDE STERFTE LANGS DE GEFITTE LIJN (95% BI, KNIKPUNT TELKENS OPNIEUW GESCHAT)", pr(SEGC), "",
  "A3. SEGMENTMODEL: VERDELING VAN HET KNIKPUNT OVER DE BOOTSTRAPS", pr(SEGP), "",
  "B1. COX-MODEL", pr(HR), "", "B2. GESTANDAARDISEERDE OVERLEVING IN % (95% BI) PER VOLUME", pr(W), "", "B3. PATIENTEN AT RISK", pr(RISK))
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_figuurdata.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
