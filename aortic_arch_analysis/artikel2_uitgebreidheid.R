# =============================================================================
# artikel2_uitgebreidheid.R  (standalone; run after run_all.R)   Paper 2, extent of repair.
# The registry does not record hemiarch versus total arch. The extent of the operation is
# approximated by the aortic segments involved: arch (all patients), ascending aorta, aortic
# root, descending aorta. Extent score = number of segments (1 to 4). Frozen elephant trunk /
# hybrid (combined open and endovascular approach) is analysed separately.
# Cohort as in the main analysis of paper 2 (isolated arch operations, groups D1, 2018-2024).
#   1. Distribution of the extent score, segments and FET/hybrid, by group and by centre
#      volume (below / above the median), and arrest and bypass times by extent.
#   2. Outcome by extent score (crude and adjusted, with trend).
#   3. Volume and outcome with adjustment for extent: linear, breakpoint, limit of 10 per year.
#   4. Volume and outcome WITHIN each level of extent, with the interaction volume x extent.
#   5. Segment-weighted volume (sum of segments operated on per centre-year) as exposure.
#   6. FET/hybrid: numbers per period and centre, outcome versus no FET/hybrid, and FET volume.
#   7. Combinations of components (arch plus ascending aorta, root, aortic valve, descending
#      aorta, FET/hybrid): numbers, times, crude mortality, and adjusted OR against arch alone.
# Adjustment: age (spline), sex, logit EuroSCORE II, previous cardiac surgery, year. CR2 by centre.
# No bootstrap. Output: results/complete_case/volume_extent/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_extent"; options(width = 230); set.seed(CONFIG$seed)
log_msg("Start artikel2_uitgebreidheid")
B_ABS <- as.integer(Sys.getenv("ARCH_ABS_BOOT", "300"))
P1 <- max(CONFIG$study_years); PMIN <- min(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("artikel2_uitgebreidheid: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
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

miss2 <- setdiff(c("root_inv", "asc_inv", "desc_inv", "hybrid_fet"), names(d0)); if (length(miss2)) stop("Variable(s) not in the data: ", paste(miss2, collapse = ", "), ". Nothing was written.")
P0 <- 2018L
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
MAIN <- c(d30 = "30-day mortality", dzh = "In-hospital mortality", d1y = "One-year mortality", ftr_d30 = "Failure to rescue, 30 days")
wald <- function(m, d, terms) tryCatch(clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(terms), vcov = clubSandwich::vcovCR(m, cluster = d$centrum, type = "CR2"), test = "HTZ")$p_val, error = function(e) NA_real_)
med <- function(x) if (all(is.na(x))) "-" else sprintf("%.0f [%.0f-%.0f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pc <- function(x) { x <- x[!is.na(x)]; if (!length(x)) "-" else sprintf("%d/%d (%.1f)", sum(x == 1), length(x), 100 * mean(x == 1)) }
z0 <- function(x) fifelse(is.na(x), 0L, as.integer(x))
# NHR handbook (CHIR-INT-460, aorta_asc): 10 = aortic root only, 20 = ascending aorta including root, 30 = ascending aorta
# excluding root, 90 = ascending aorta, location unknown. With the raw code: root = 10 or 20, ascending = 20, 30 or 90.
# Without the raw code the derived variables are used (root_inv = 10/20; asc_inv = any code, so root only cannot be told apart).
RAW_ASC <- "aorta_asc" %in% names(d0) && "aorta_asc" %in% names(cohort)
segs <- function(d) { if (RAW_ASC) { ac <- suppressWarnings(as.integer(as.character(d$aorta_asc))); d[, `:=`(p_root = as.integer(ac %in% c(10L, 20L)), p_asc = as.integer(ac %in% c(20L, 30L, 90L)))] }
  else d[, `:=`(p_root = z0(root_inv), p_asc = as.integer(z0(asc_inv) == 1L & z0(root_inv) == 0L))]; d[, nseg := 1L + p_asc + p_root + z0(desc_inv)]; invisible(d) }
segs(d0)
d0[, seg_known := as.integer(!is.na(asc_inv) & !is.na(desc_inv))]
d0[, ext3 := factor(fcase(nseg == 1L, "1 segment (boog)", nseg == 2L, "2 segmenten", nseg >= 3L, "3-4 segmenten"), c("1 segment (boog)", "2 segmenten", "3-4 segmenten"))]
d0[, fet := z0(hybrid_fet)]; d0[, distal := as.integer(z0(desc_inv) == 1L | fet == 1L)]
d0[, pattern := paste0("boog", fifelse(p_root == 1L, " + wortel", ""), fifelse(p_asc == 1L, " + ascendens", ""), fifelse(z0(desc_inv) == 1L, " + descendens", ""))]
AV <- intersect(c("aortic_valve", "aklepchir", "conc_valve"), names(d0))[1]; d0[, klep := if (is.na(AV)) 0L else z0(suppressWarnings(as.integer(as.character(get(AV)))))]
d0[, combi := paste0("boog", fifelse(p_root == 1L, " + wortel", ""), fifelse(p_asc == 1L, " + ascendens", ""), fifelse(klep == 1L, " + aortaklep", ""),
                     fifelse(z0(desc_inv) == 1L, " + descendens", ""), fifelse(fet == 1L, " + FET/hybride", ""))]
d0[, nonder := 1L + p_asc + p_root + klep + z0(desc_inv) + fet]
co2 <- copy(cohort)[!is.na(grp)]; segs(co2); co2[, fet := z0(hybrid_fet)]
sv <- co2[, .(segvol = sum(nseg), fetvol = sum(fet)), by = .(centrum, year, grp)]
d0 <- merge(d0, sv, by = c("centrum", "year", "grp"), all.x = TRUE)
vmn <- co2[year >= P0 & year <= P1, .(vmean = .N / (P1 - P0 + 1)), by = .(centrum, grp)]; vmn[, high := as.integer(vmean >= median(vmean)), by = grp]
d0 <- merge(d0, vmn[, .(centrum, grp, high)], by = c("centrum", "grp"), all.x = TRUE)
EXT <- c("p_asc", "p_root", "desc_inv", "fet")
ptest <- function(a, b, cont) tryCatch(if (cont) wilcox.test(a, b)$p.value else { t <- table(c(rep(0, length(a)), rep(1, length(b))), c(a, b)); if (min(dim(t)) < 2) NA_real_ else suppressWarnings(chisq.test(t)$p.value) }, error = function(e) NA_real_)
T1 <- list(); T1b <- list(); T1c <- list(); T2 <- list(); T3 <- list(); T4 <- list(); T5 <- list(); T6 <- list(); T6b <- list(); T6c <- list(); T7 <- list(); T7b <- list()
for (g in GR) { dg <- d0[grp == g & year >= P0 & year <= P1]; lo <- dg[high == 0]; hi <- dg[high == 1]
  # ---- 1. distribution ----
  rw <- function(lbl, v, cont = FALSE) data.table(Groep = g, Kenmerk = lbl, Alle = if (cont) med(dg[[v]]) else pc(dg[[v]]), `Centra onder mediaan volume` = if (cont) med(lo[[v]]) else pc(lo[[v]]),
    `Centra vanaf mediaan` = if (cont) med(hi[[v]]) else pc(hi[[v]]), P = fp(ptest(lo[[v]][!is.na(lo[[v]])], hi[[v]][!is.na(hi[[v]])], cont)))
  for (k in 1:4) dg[, paste0("s", k) := as.integer(nseg == k)]; lo <- dg[high == 0]; hi <- dg[high == 1]
  T1[[g]] <- rbind(data.table(Groep = g, Kenmerk = "Patienten", Alle = as.character(nrow(dg)), `Centra onder mediaan volume` = as.character(nrow(lo)), `Centra vanaf mediaan` = as.character(nrow(hi)), P = ""),
    rw("Segmenten geregistreerd", "seg_known"), rw("Wortel", "p_root"), rw("Ascendens (distaal van de wortel)", "p_asc"), rw("Descendens", "desc_inv"), rw("FET / hybride", "fet"), rw("Descendens of FET / hybride", "distal"),
    rw("Uitgebreidheid: 1 segment (alleen boog)", "s1"), rw("Uitgebreidheid: 2 segmenten", "s2"), rw("Uitgebreidheid: 3 segmenten", "s3"), rw("Uitgebreidheid: 4 segmenten", "s4"), rw("Aantal segmenten", "nseg", TRUE))
  T1b[[g]] <- dg[, .(Groep = g, n = .N, `Duur stilstand (min)` = med(fifelse(ca_min > 0, ca_min, NA_real_)), `ECC-duur (min)` = med(fifelse(ecc_min > 0, ecc_min, NA_real_)), `Klemtijd (min)` = med(aox_min),
                     `Stilstand n/N (%)` = pc(as.integer(circ_arrest_b)), `EuroSCORE II` = sprintf("%.1f", median(euroscore2, na.rm = TRUE)), `30-dagensterfte n/N (%)` = pc(d30), `Ziekenhuissterfte` = pc(dzh), `Eenjaarssterfte` = pc(d1y)), by = .(Patroon = pattern)][order(-n)]
  T1c[[g]] <- dg[, .(Groep = g, n = .N, `Duur stilstand (min)` = med(fifelse(ca_min > 0, ca_min, NA_real_)), `ECC-duur (min)` = med(fifelse(ecc_min > 0, ecc_min, NA_real_)),
                     `30-dagensterfte n/N (%)` = pc(d30), `Ziekenhuissterfte` = pc(dzh), `Eenjaarssterfte` = pc(d1y)), by = .(Uitgebreidheid = ext3)][order(Uitgebreidheid)]
  for (v in names(MAIN)) { rhs <- if (startsWith(v, "ftr")) paste(rhs0, "+ n_compl") else rhs0
    d <- mdata(g, v, P0); ev <- sum(d[[v]] == 1); if (ev < 20) next
    d[, `:=`(vol10 = vol_own / 10, seg10 = segvol / 10, low10 = as.integer(vol_own < 10))]
    # ---- 2. outcome by extent ----
    m <- glm(as.formula(paste(v, "~ nseg +", rhs)), binomial, d); a <- cr2(m, d, "nseg")
    mf <- glm(as.formula(paste(v, "~ p_asc + p_root + desc_inv + fet +", rhs)), binomial, d[seg_known == 1])
    T2[[length(T2) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], n = nrow(d), Events = ev, `OR per extra segment (CR2)` = ci(a), P = fp(a[4]),
      Ascendens = ci(cr2(mf, d[seg_known == 1], "p_asc")), Wortel = ci(cr2(mf, d[seg_known == 1], "p_root")), Descendens = ci(cr2(mf, d[seg_known == 1], "desc_inv")), `FET / hybride` = ci(cr2(mf, d[seg_known == 1], "fet")))
    # ---- 3. volume with adjustment for extent ----
    adjs <- list(Hoofdmodel = rhs, `Plus aantal segmenten` = paste(rhs, "+ factor(nseg)"), `Plus segmenten en FET / hybride apart` = paste(rhs, "+ p_asc + p_root + desc_inv + fet"))
    for (an in names(adjs)) { dd <- if (an == names(adjs)[3]) d[seg_known == 1] else d; r <- adjs[[an]]
      a <- cr2(glm(as.formula(paste(v, "~ vol10 +", r)), binomial, dd), dd, "vol10")
      l <- if (sum(dd$low10 == 1 & dd[[v]] == 1) >= 5 && sum(dd$low10 == 0 & dd[[v]] == 1) >= 5) cr2(glm(as.formula(paste(v, "~ low10 +", r)), binomial, dd), dd, "low10") else rep(NA_real_, 5)
      X <- model.matrix(as.formula(paste("~", r)), dd); ks <- unique(as.numeric(quantile(dd$vol_own, seq(.10, .90, by = .02)))); bp <- NA_real_; b1 <- rep(NA_real_, 5); b2 <- b1; gain <- NA_real_
      if (ev >= 30 && length(ks) >= 5 && !startsWith(v, "ftr")) { s <- seg(dd[[v]], X, dd$vol_own, ks); bp <- s[["psi"]]; gain <- suppressWarnings(glm.fit(cbind(X, dd$vol_own), dd[[v]], family = binomial()))$deviance - s[["dev"]]
        dd <- copy(dd)[, `:=`(v_below = pmin(vol_own, bp), v_above = pmax(vol_own - bp, 0))]; ms <- glm(as.formula(paste(v, "~ v_below + v_above +", r)), binomial, dd); b1 <- cr2(ms, dd, "v_below"); b2 <- cr2(ms, dd, "v_above") }
      T3[[length(T3) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], Correctie = an, n = nrow(dd), `OR per 10 operaties` = ci(a), P = fp(a[4]), `OR < 10 versus >= 10 per jaar` = ci(l), `P ` = fp(l[4]),
        Knikpunt = if (is.na(bp)) "-" else as.character(round(bp, 1)), `OR per extra operatie onder` = if (is.na(b1[1])) "-" else sprintf("%.2f (%.2f-%.2f)", b1[1], b1[2], b1[3]), `P  ` = fp(b1[4]),
        `OR per extra operatie boven` = if (is.na(b2[1])) "-" else sprintf("%.2f (%.2f-%.2f)", b2[1], b2[2], b2[3]), `Deviantiewinst t.o.v. lineair` = if (is.na(gain)) "-" else sprintf("%.2f", gain)) }
    # ---- 4. volume within levels of extent ----
    for (st in list(list("Uitgebreidheid", "ext3"), list("Descendens of FET / hybride", "distal"))) { d[, stv := factor(get(st[[2]]))]; d[, stv := droplevels(stv)]; if (nlevels(d$stv) < 2) next
      p_int <- { mi <- glm(as.formula(paste(v, "~ stv * vol10 +", rhs)), binomial, d); wald(mi, d, grep("^stv.*:vol10$", names(coef(mi)), value = TRUE)) }
      mn <- glm(as.formula(paste(v, "~ stv + stv:vol10 +", rhs)), binomial, d)
      for (l in levels(d$stv)) { x <- d[stv == l]; e <- sum(x[[v]] == 1); a <- if (e >= 8) cr2(mn, d, paste0("stv", l, ":vol10")) else rep(NA_real_, 5)
        lw <- x[low10 == 1]; hw <- x[low10 == 0]
        T4[[length(T4) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], Indeling = st[[1]], Niveau = if (st[[2]] == "distal") c("0" = "nee", "1" = "ja")[[l]] else l, n = nrow(x), Events = e,
          `OR per 10 operaties (CR2)` = ci(a), P = fp(a[4]), `< 10 per jaar: n/N (%)` = pc(lw[[v]]), `>= 10 per jaar: n/N (%)` = pc(hw[[v]]), `P interactie volume x niveau` = if (l == levels(d$stv)[1]) fp(p_int) else "") } }
    # ---- 5. segment-weighted volume ----
    a <- cr2(glm(as.formula(paste(v, "~ seg10 +", rhs)), binomial, d), d, "seg10"); a2 <- cr2(glm(as.formula(paste(v, "~ vol10 +", rhs)), binomial, d), d, "vol10")
    T5[[length(T5) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], n = nrow(d), `Mediaan operaties per jaar` = median(d$vol_own), `Mediaan segmenten per jaar` = median(d$segvol),
      `OR per 10 operaties` = ci(a2), P = fp(a2[4]), `OR per 10 segmenten` = ci(a), `P ` = fp(a[4]), `Correlatie operaties-segmenten` = sprintf("%.2f", cor(d$vol_own, d$segvol)))
    # ---- 6. FET / hybrid ----
    if (sum(d$fet == 1 & d[[v]] == 1) >= 5) { a <- cr2(glm(as.formula(paste(v, "~ fet +", rhs)), binomial, d), d, "fet"); a2 <- cr2(glm(as.formula(paste(v, "~ fet + factor(centrum) +", rhs)), binomial, d), d, "fet")
      T6b[[length(T6b) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], `FET / hybride: n/N (%)` = pc(d[fet == 1][[v]]), `Geen: n/N (%)` = pc(d[fet == 0][[v]]), `OR FET versus geen (CR2)` = ci(a), P = fp(a[4]), `Binnen centrum` = ci(a2), `P ` = fp(a2[4])) }
    xf <- d[fet == 1]; if (nrow(xf) >= 30) { ef <- sum(xf[[v]] == 1); xf[, `:=`(fv = fetvol, lowf = as.integer(fetvol < median(fetvol)))]
      a <- if (ef >= 10) cr2(glm(as.formula(paste(v, "~ fv + age + logit_es2")), binomial, xf), xf, "fv") else rep(NA_real_, 5)
      T6c[[length(T6c) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], `FET / hybride patienten` = nrow(xf), Events = ef, `Mediaan FET-volume centrumjaar` = median(xf$fetvol),
        `Onder mediaan FET-volume: n/N (%)` = pc(xf[lowf == 1][[v]]), `Vanaf mediaan: n/N (%)` = pc(xf[lowf == 0][[v]]), `OR per extra FET per jaar (leeftijd, EuroSCORE II; CR2)` = if (is.na(a[1])) "-" else sprintf("%.2f (%.2f-%.2f)", a[1], a[2], a[3]), P = fp(a[4])) } }
  # ---- 7. combinations of components (arch plus ascending, root, aortic valve, descending, FET/hybrid) ----
  dg[, cmb := combi]; big <- dg[, .N, by = cmb][, cmb]; dg[!cmb %in% big, cmb := "overige combinaties (elk < 30 patienten)"]
  ord <- dg[, .N, by = cmb][order(-N), cmb]; ord <- c(intersect("boog", ord), setdiff(ord, c("boog", "overige combinaties (elk < 30 patienten)")), intersect("overige combinaties (elk < 30 patienten)", ord))
  dg[, cmb := factor(cmb, ord)]
  T7[[g]] <- dg[, .(Groep = g, n = .N, `% van groep` = sprintf("%.1f", 100 * .N / nrow(dg)), `In centra onder mediaan volume n (%)` = sprintf("%d (%.1f)", sum(high == 0), 100 * sum(high == 0) / sum(dg$high == 0)),
                    `In centra vanaf mediaan n (%)` = sprintf("%d (%.1f)", sum(high == 1), 100 * sum(high == 1) / sum(dg$high == 1)),
                    `Duur stilstand (min)` = med(fifelse(ca_min > 0, ca_min, NA_real_)), `ECC-duur (min)` = med(fifelse(ecc_min > 0, ecc_min, NA_real_)), `Klemtijd (min)` = med(aox_min), `EuroSCORE II` = sprintf("%.1f", median(euroscore2, na.rm = TRUE)),
                    `30-dagensterfte n/N (%)` = pc(d30), Ziekenhuissterfte = pc(dzh), Eenjaarssterfte = pc(d1y)), by = .(Combinatie = cmb)][order(Combinatie)]
  T7[[g]]$`P verdeling onder versus vanaf mediaan (chi2)` <- c(fp(tryCatch(suppressWarnings(chisq.test(table(dg$cmb, dg$high))$p.value), error = function(e) NA_real_)), rep("", nrow(T7[[g]]) - 1))
  for (v in c("d30", "dzh", "d1y")) { d <- mdata(g, v, P0); if (sum(d[[v]] == 1) < 20) next
    d[, cmb := combi]; d[!cmb %in% big, cmb := "overige combinaties (elk < 30 patienten)"]; d[, cmb := factor(cmb, ord)]; d[, cmb := droplevels(cmb)]; ref <- levels(d$cmb)[1]
    m <- glm(as.formula(paste(v, "~ cmb +", rhs0)), binomial, d); evc <- d[, .(n = .N, e = sum(get(v) == 1)), by = cmb]
    okl <- as.character(evc[e >= 5, cmb]); p_all <- if (ref %in% okl && all(evc$e >= 1)) wald(m, d, grep("^cmb", names(coef(m)), value = TRUE)) else NA_real_
    ms <- glm(as.formula(paste(v, "~ nonder +", rhs0)), binomial, d); as_ <- cr2(ms, d, "nonder")
    for (l in levels(d$cmb)) { e <- evc[cmb == l]; a <- if (l != ref && l %in% okl && ref %in% okl) cr2(m, d, paste0("cmb", l)) else rep(NA_real_, 5)
      T7b[[length(T7b) + 1]] <- data.table(Groep = g, Uitkomst = MAIN[[v]], Combinatie = l, `n/N (%)` = sprintf("%d/%d (%.1f)", e$e, e$n, 100 * e$e / e$n),
        `OR versus referentie (CR2)` = if (l == ref) "referentie" else ci(a), P = if (l == ref) "" else fp(a[4]), `P alle combinaties` = if (l == ref) fp(p_all) else "",
        `OR per extra onderdeel (CR2)` = if (l == ref) ci(as_) else "", `P ` = if (l == ref) fp(as_[4]) else "") } }
  fa <- d0[grp == g & fet == 1]
  T6[[g]] <- rbind(fa[, .(Groep = g, Periode = "2013-2024", `FET / hybride` = .N, Centra = uniqueN(centrum), `Centra met >= 5` = sum(table(centrum) >= 5), `Ziekenhuissterfte n/N (%)` = pc(dzh), `30 dagen` = pc(d30), `Een jaar` = pc(d1y),
                            `Beroerte met restverschijnselen` = pc(stroke_def), Nierfalen = pc(renal), `Duur stilstand (min)` = med(fifelse(ca_min > 0, ca_min, NA_real_)), `ECC-duur (min)` = med(fifelse(ecc_min > 0, ecc_min, NA_real_)))],
    fa[, .(Groep = g, `FET / hybride` = .N, Centra = uniqueN(centrum), `Centra met >= 5` = sum(table(centrum) >= 5), `Ziekenhuissterfte n/N (%)` = pc(dzh), `30 dagen` = pc(d30), `Een jaar` = pc(d1y),
           `Beroerte met restverschijnselen` = pc(stroke_def), Nierfalen = pc(renal), `Duur stilstand (min)` = med(fifelse(ca_min > 0, ca_min, NA_real_)), `ECC-duur (min)` = med(fifelse(ecc_min > 0, ecc_min, NA_real_))),
       by = .(Periode = as.character(cut(year, c(2012, 2016, 2020, 2024), c("2013-2016", "2017-2020", "2021-2024"))))][order(Periode)], fill = TRUE)
}
T0 <- if (RAW_ASC) d0[year >= P0 & year <= P1, .(n = .N, wortel = sum(p_root), ascendens = sum(p_asc)), by = .(Groep = grp, `Code aorta_asc` = aorta_asc)][order(Groep, `Code aorta_asc`)] else data.table()
d0[, desc_code := if ("aorta_desc" %in% names(d0)) as.character(aorta_desc) else "-"]
T0b <- d0[year >= P0 & year <= P1, .(n = .N), by = .(Groep = grp, `FET / hybride` = fet, Descendens = z0(desc_inv), `Code aorta_desc` = desc_code)][order(Groep, -`FET / hybride`, -n)]
bind <- function(l) rbindlist(l, fill = TRUE)
TT <- list(T1 = bind(T1), T1b = bind(T1b), T1c = bind(T1c), T2 = bind(T2), T3 = bind(T3), T4 = bind(T4), T5 = bind(T5), T6 = bind(T6), T6b = bind(T6b), T6c = bind(T6c), T7 = bind(T7), T7b = bind(T7b))
for (n in names(TT)) if (nrow(TT[[n]])) write_out(TT[[n]], SUB, paste0("uitgebreidheid_", n))
pr <- function(x) if (is.null(x) || !nrow(x)) "(niet beschikbaar)" else capture.output(print(x, nrows = 3000, row.names = FALSE, justify = "left"))
out <- c(sprintf("ARTIKEL 2: UITGEBREIDHEID VAN DE INGREEP (D1, geisoleerde boogoperaties, %d-%d) - %s", P0, P1, format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  sprintf("0a. CODES VAN aorta_asc EN INDELING (%s)", if (RAW_ASC) "ruwe code gebruikt: wortel = 10 of 20; ascendens = 20, 30 of 90" else "ruwe code niet in het bestand: wortel = root_inv; ascendens = asc_inv zonder wortel"), pr(T0), "",
  "0b. FET / HYBRIDE EN DESCENDENS: AANTALLEN PER COMBINATIE", pr(T0b), "",
  "1a. SEGMENTEN EN UITGEBREIDHEID, NAAR CENTRUMVOLUME", pr(TT$T1), "", "1b. PATRONEN VAN SEGMENTEN: TIJDEN EN RUWE STERFTE", pr(TT$T1b), "", "1c. UITGEBREIDHEID IN DRIE NIVEAUS: TIJDEN EN RUWE STERFTE", pr(TT$T1c), "",
  "2. UITKOMST NAAR UITGEBREIDHEID: GECORRIGEERDE OR (CR2)", pr(TT$T2), "",
  "3. VOLUME EN UITKOMST MET CORRECTIE VOOR UITGEBREIDHEID", pr(TT$T3), "",
  "4. VOLUME EN UITKOMST BINNEN ELK NIVEAU VAN UITGEBREIDHEID", pr(TT$T4), "",
  "5. VOLUME GEWOGEN NAAR AANTAL SEGMENTEN", pr(TT$T5), "",
  "6a. FET / HYBRIDE: AANTALLEN EN RUWE UITKOMST PER PERIODE", pr(TT$T6), "", "6b. FET / HYBRIDE VERSUS GEEN: GECORRIGEERDE OR", pr(TT$T6b), "", "6c. FET-VOLUME EN UITKOMST BIJ FET / HYBRIDE PATIENTEN", pr(TT$T6c), "",
  "7a. COMBINATIES VAN ONDERDELEN (BOOG PLUS ASCENDENS, WORTEL, AORTAKLEP, DESCENDENS, FET/HYBRIDE): AANTALLEN, TIJDEN EN RUWE STERFTE", pr(TT$T7), "",
  "7b. COMBINATIES ONDERLING: GECORRIGEERDE OR TEN OPZICHTE VAN DE REFERENTIE (CR2)", pr(TT$T7b))
f_out <- file.path(out_dir(SUB), "overzicht_artikel2_uitgebreidheid.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
