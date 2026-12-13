# =============================================================================
# artikel2_figuur.R  (standalone; run after run_all.R)   Paper 2, Figure 1.
# Non-acute isolated arch operations, D1, 2018-2024. Per outcome (30-day and in-hospital
# mortality) one figure: observed mortality of each centre against its mean annual
# non-acute volume (circle area = number of patients; centres are not labelled), the
# case-mix-standardised mortality from the segmented model on centre-year volume, the
# estimated change-point and the overall mortality.
# Files (PNG and PDF) and the plotted numbers (CSV): results/complete_case/volume_figure/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_figure"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_figuur")
B_ABS <- as.integer(Sys.getenv("ARCH_ABS_BOOT", "300"))
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_figuur: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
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

P0 <- 2018L; GREEN <- "#00796B"
fpp <- function(p) if (is.na(p)) "" else if (p < .001) "p<.001" else paste0("p=", sub("^0", "", sprintf("%.3f", p)))
cmv <- vg[year >= P0 & year <= P1, .(vmean = sum(vol_nonacute) / (P1 - P0 + 1)), by = centrum]
TXT <- list(); OUT <- character(0)
for (v in c("d30", "dzh")) { d <- mdata(NON, v, P0); if (sum(d[[v]] == 1) < 30) next
  X <- model.matrix(as.formula(paste("~", rhs0)), d); vol <- d$vol_own; ks <- unique(as.numeric(quantile(vol, seq(.10, .90, by = .02))))
  psi <- seg(d[[v]], X, vol, ks)[["psi"]]
  d[, `:=`(v_below = pmin(vol_own, psi), v_above = pmax(vol_own - psi, 0))]
  m <- glm(as.formula(paste(v, "~ v_below + v_above +", rhs0)), binomial, d)
  kn <- unique(as.numeric(quantile(vol, c(.10, .50, .90)))); p_nl <- NA_real_
  if (length(kn) == 3) { B <- rcs_basis(vol, kn); dd <- copy(d)[, (colnames(B)) := as.data.table(B)]
    ms <- glm(as.formula(paste(v, "~", paste(colnames(B), collapse = " + "), "+", rhs0)), binomial, dd)
    p_nl <- tryCatch(clubSandwich::Wald_test(ms, constraints = clubSandwich::constrain_zero(colnames(B)[-1]), vcov = clubSandwich::vcovCR(ms, cluster = dd$centrum, type = "CR2"), test = "HTZ")$p_val, error = function(e) NA_real_) }
  grid <- sort(unique(c(seq(min(vol), max(vol), length.out = 80), psi)))
  cur <- data.table(volume = grid, standardised_pct = vapply(grid, function(a) 100 * mean(predict(m, copy(d)[, `:=`(v_below = pmin(a, psi), v_above = pmax(a - psi, 0))], type = "response")), 0))
  cen <- merge(d[, .(patients = .N, deaths = sum(get(v) == 1)), by = centrum], cmv, by = "centrum")[, observed_pct := 100 * deaths / patients]
  avg <- 100 * mean(d[[v]] == 1); lab <- if (v == "d30") "30-day mortality" else "In-hospital mortality"
  write_out(cur, SUB, paste0("figuur_", v, "_curve")); write_out(cen[order(vmean), .(mean_annual_volume = round(vmean, 1), patients, deaths, observed_pct = round(observed_pct, 1))], SUB, paste0("figuur_", v, "_centres"))
  draw <- function() { op <- par(mar = c(5, 5.2, 4, 1.5), las = 1, family = "sans", cex.axis = 1.05, cex.lab = 1.2, font.lab = 2, lend = 1); on.exit(par(op))
    xmax <- max(cen$vmean, grid) * 1.04; ymax <- max(pretty(c(0, max(cen$observed_pct, cur$standardised_pct) * 1.15)))
    plot(NA, xlim = c(0, xmax), ylim = c(0, ymax), xaxs = "i", yaxs = "i", bty = "n", axes = FALSE, xlab = "Mean annual non-acute volume (per centre)", ylab = paste0(lab, " (%)"))
    axis(1, lwd = 2.5, lwd.ticks = 1.5, at = pretty(c(0, xmax))); axis(2, lwd = 2.5, lwd.ticks = 1.5, at = pretty(c(0, ymax)))
    abline(h = avg, lty = 3, lwd = 1.5, col = "grey60")
    symbols(cen$vmean, cen$observed_pct, circles = sqrt(cen$patients), inches = 0.20, add = TRUE, xpd = NA, bg = adjustcolor(GREEN, .32), fg = adjustcolor(GREEN, .55), lwd = 1.5)
    lines(cur$volume, cur$standardised_pct, col = GREEN, lwd = 5)
    abline(v = psi, lty = 2, lwd = 2.5, col = "grey10")
    right <- psi > xmax / 2
    text(psi + (if (right) -1 else 1) * xmax * .02, ymax * .97, sprintf("change-point %g/yr\nnon-linearity %s", round(psi, 1), fpp(p_nl)), adj = c(if (right) 1 else 0, 1), font = 2, cex = 1.0)
    text(xmax * .98, avg + ymax * .035, sprintf("overall %.1f%%", avg), adj = c(1, 0), font = 2, cex = 1.0, col = "grey25")
    legend(if (right) "topleft" else "topright", inset = c(.03, .0), bty = "n", cex = .95, legend = c("Segmented change-point model", "Centre (size = patients)"), lty = c(1, NA), lwd = c(5, NA), col = c(GREEN, adjustcolor(GREEN, .55)),
           pch = c(NA, 21), pt.bg = c(NA, adjustcolor(GREEN, .32)), pt.cex = c(NA, 2.2))
    mtext("Institutional mortality against volume, with fitted model", side = 3, line = 1.6, adj = 0, font = 2, cex = 1.35) }
  f1 <- file.path(out_dir(SUB), paste0("figuur1_nietacuut_", v, ".png")); png(f1, width = 2400, height = 1750, res = 240); draw(); dev.off()
  f2 <- file.path(out_dir(SUB), paste0("figuur1_nietacuut_", v, ".pdf")); pdf(f2, width = 10, height = 7.3); draw(); dev.off()
  d[, band := cut(vol_own, c(0, 5, 8, 10, 15, 20, Inf), c("0-4", "5-7", "8-9", "10-14", "15-19", "20 of meer"), right = FALSE)]
  bnd <- d[, .(centrumjaren = uniqueN(paste(centrum, year)), gemiddeld_volume = round(mean(vol_own), 1), patienten = .N, sterfgevallen = sum(get(v) == 1), pct = round(100 * mean(get(v) == 1), 1)), by = .(volumegroep = band)][order(volumegroep)]
  write_out(bnd, SUB, paste0("figuur_", v, "_volumegroepen"))
  cg <- cur[volume %in% grid[vapply(c(2:30, psi), function(a) which.min(abs(grid - a)), 1L)]]
  OUT <- c(OUT, sprintf("==== %s (niet-acuut, 2018-2024): knikpunt %g per jaar; niet-lineariteit %s; gemiddelde %.1f%% ====", lab, round(psi, 1), fpp(p_nl), avg), "",
    "1. BOLLETJES PER CENTRUM (gesorteerd op volume, zonder centrumaanduiding)", capture.output(print(cen[order(vmean), .(gemiddeld_jaarvolume = round(vmean, 1), patienten = patients, sterfgevallen = deaths, pct = round(observed_pct, 1))], row.names = FALSE)), "",
    "2. BOLLETJES PER VOLUMEGROEP VAN CENTRUMJAREN (niet overlappend)", capture.output(print(bnd, row.names = FALSE)), "",
    "3. LIJN: GESTANDAARDISEERDE STERFTE UIT HET SEGMENTMODEL", capture.output(print(cg[, .(volume = round(volume, 1), pct = round(standardised_pct, 2))], row.names = FALSE)), "")
  TXT[[v]] <- sprintf("%s: knikpunt %g per jaar; niet-lineariteit %s; gemiddelde %.1f%%; %d centra; bestand %s", lab, round(psi, 1), fpp(p_nl), avg, nrow(cen), normalizePath(f1))
  if (interactive() && v == "d30") { draw() }
}
f_out <- file.path(out_dir(SUB), "overzicht_figuurdata.txt"); writeLines(OUT, f_out); cat(OUT, sep = "\n"); if (interactive()) try(file.show(f_out), silent = TRUE)
cat("\nKLAAR.\n", paste(unlist(TXT), collapse = "\n "), "\n")
