# =============================================================================
# artikel3a_ref18.R  (standalone, ONE file; run after run_all.R)   Paper 3a (non-acute, D1). ALL ANALYSES EXPLORATORY.
# Nadir temperature with 18 C as reference, degree by degree, and duration of circulatory arrest. Patients with arrest.
# Populations: isolated arch (no concomitant CABG/valve) | all arch operations | strict elective (urgentie 10) aneurysm,
# isolated and all arch (hemiarch versus total arch is not recorded in the registry). Periods 2013-2024 and 2018-2024.
#  1  Spline (4 knots, 5/35/65/95th pct), temperature 18-28 C:
#       A  every degree versus 18 C: OR and absolute risk difference (standardised, delta method)
#       B  every degree versus the previous degree
#       E  18/20/22/25/26/27/28 versus 24 C (contrasts of Seese et al.)
#     Contrasts from the full covariance matrix; CR2 with contrast-specific Satterthwaite df (clubSandwich::linear_contrast);
#     simultaneous 95% CI over each series (max-t, multivariate t; Bonferroni if package mvtnorm is not installed).
#     Risk differences: t with (centres - 1) df for CR2.
#  2  Influence of temperatures below 18 C: observed counts per rounded degree; spline repeated in all temperatures,
#     >=18 C only, 18-28 C only; separate category <18 C versus 18-20 C.
#  3  Categories: deep (<=20 C, reference), low-moderate (>20-24 C), high-moderate (>24-28 C); and bands versus <=18 C.
#  4  Duration of arrest as a spline (4 knots): risks at 10/20/25/30/40/50/60 min, reference 20 min, adjusted for nadir
#     temperature (spline); test of non-linearity.
#  5  Temperature x duration: risk at 18/22/26 C x 15/30/45/60 min (linear interaction model), only where >= 20 patients
#     within +-2 C and +-10 min.
#  6  Interaction deep hypothermia x concomitant surgery (all arch operations).
# Model variants: without / with centre (naive, CR2 | centre fixed, centre fixed + CR2 = HOOFD) x without / with operation
# year (linear) x without / with duration of arrest (per 10 min; patients with recorded duration). All adjusted for age,
# sex, EuroSCORE II (logit), previous cardiac surgery. Complete case per analysis, no imputation.
# Text overview: the two cluster-robust models (CR2 without centre; centre fixed + CR2); CSV files: all four.
# Output: results/complete_case/paper3a_ref18/   Run: source(file.choose()) and choose this file.
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper3a_ref18"; options(width = 250); MIN_EV <- 10; MIN_CELL <- 20; set.seed(CONFIG$seed)
HAS_MVT <- requireNamespace("mvtnorm", quietly = TRUE)
log_msg("Start artikel3a_ref18")
d0 <- copy(analysis_datasets()[[1]])
need <- c("year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "d1y", "renal", "stroke_def")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel3a_ref18: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(grp = group_of(d0, "D1"), conc = as.integer(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
d0 <- d0[grp %in% "Non-acute"]
d0[, `:=`(arrest = as.integer(circ_arrest_b), age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)),
          deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)))]
d0[, cadur := fifelse(arrest %in% 1 & ca_min > 0, as.numeric(ca_min), NA_real_)]
d0[, ca10 := cadur / 10]
HAS_STRICT <- all(c("urgentie", "path3") %in% names(d0))
d0[, strict := if (HAS_STRICT) urgentie %in% 10 & path3 %in% "Aneurysm" else FALSE]
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", stroke_def = "Beroerte met restverschijnselen", renal = "Nierfalen")
if ("vent24" %in% names(d0)) OUTS <- c(OUTS, vent24 = "Beademing >24 uur")
if ("rethor" %in% names(d0)) OUTS <- c(OUTS, rethor = "Reinterventie bloeding/tamponade")
COVS <- c("age10", "female", "logit_es2", "redo")
D1Y_LAST <- CONFIG$d1y_last_year; P1 <- max(CONFIG$study_years); P0S <- c(min(CONFIG$study_years), 2018L)
GRID <- 18:28; REF24 <- c(18, 20, 22, 25, 26, 27, 28); DGRID <- c(10, 15, 20, 25, 30, 35, 40, 45, 50, 60); DBR <- c(-Inf, 10, 15, 20, 25, 30, 40, 50, 60, Inf)
GAM_T <- c(18, 20, 22, 24, 26, 28); GAM_D <- c(10, 20, 30, 40, 50); GAM_OUT <- c("dzh", "stroke_def", "renal"); HAS_GAM <- requireNamespace("mgcv", quietly = TRUE)
TGRID6 <- c(18, 22, 26); DGRID6 <- c(15, 30, 45, 60)
BR <- c(-Inf, 18, 20, 22, 24, 26, 28, Inf); LB <- c("<=18", "18.1-20", "20.1-22", "22.1-24", "24.1-26", "26.1-28", ">28")
FOUR <- list(list(lab = "Naief", fe = FALSE, cr2 = FALSE), list(lab = "Zonder centrum, CR2", fe = FALSE, cr2 = TRUE),
             list(lab = "Centrum vast", fe = TRUE, cr2 = FALSE), list(lab = "Centrum vast + CR2 (HOOFD)", fe = TRUE, cr2 = TRUE))
ROB <- Filter(function(k) k$cr2, FOUR); SHOW <- sapply(ROB, `[[`, "lab")
VARS <- list(list(yr = FALSE, dur = FALSE, lab = "zonder jaar, zonder duur"), list(yr = TRUE, dur = FALSE, lab = "met jaar, zonder duur"),
             list(yr = FALSE, dur = TRUE, lab = "zonder jaar, met duur"), list(yr = TRUE, dur = TRUE, lab = "met jaar, met duur"))

# ---- helpers --------------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fci <- function(e, lo, hi) ifelse(is.na(e) | !is.finite(lo) | !is.finite(hi) | abs(e) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf("%.2f (%.2f-%.2f)", exp(e), exp(lo), exp(hi)))
fpp <- function(e, lo, hi) sprintf("%.1f (%.1f tot %.1f)", 100 * e, 100 * lo, 100 * hi)
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
fitg <- function(y, terms, x, fe) suppressWarnings(glm(as.formula(paste(y, "~", paste(c(terms, if (fe) "centrum"), collapse = " + "))), binomial, x))
vc <- function(m, x, cr2) { b <- coef(m); ok <- names(b)[!is.na(b)]
  V <- if (cr2) tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) NULL) else vcov(m)
  if (is.null(V)) NULL else V[ok, ok, drop = FALSE] }
waldp <- function(m, V, idx) { b <- coef(m); idx <- idx[idx %in% names(b)[!is.na(b)]]; if (!length(idx)) return(NA_real_)
  tryCatch(as.numeric(pchisq(t(b[idx]) %*% solve(V[idx, idx, drop = FALSE]) %*% b[idx], length(idx), lower.tail = FALSE)), error = function(e) NA_real_) }
odat <- function(x, v) { x <- x[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]; x[, centrum := droplevels(centrum)]; x }
rcs_basis <- function(x, knots, pre = "sp") { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0(pre, seq_len(ncol(m))); m }
rcs_deriv <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) 3 * (pmax(x - knots[j], 0)^2 - pmax(x - knots[k - 1], 0)^2 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^2 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  cbind(rep(1, length(x)), matrix(b, ncol = k - 2)) }
nev <- function(x, v) sprintf("%d patienten, %d events, %d centra", nrow(x), sum(x[[v]] == 1), uniqueN(x$centrum))
# simultaneous critical value for a set of estimates with covariance S and df
simq <- function(S, df) { k <- nrow(S); dmin <- min(df); if (k == 1) return(list(q = qt(.975, dmin), how = "-"))
  R <- tryCatch(cov2cor(S), error = function(e) NULL); q <- NA_real_
  if (HAS_MVT && !is.null(R)) q <- tryCatch(if (is.finite(dmin)) mvtnorm::qmvt(.95, tail = "both.tails", corr = R, df = floor(dmin))$quantile
                                            else mvtnorm::qmvnorm(.95, tail = "both.tails", corr = R)$quantile, error = function(e) NA_real_)
  if (is.finite(q)) list(q = q, how = "max-t") else list(q = if (is.finite(dmin)) qt(1 - .025 / k, dmin) else qnorm(1 - .025 / k), how = "Bonferroni") }
# linear contrasts (rows of W, columns named by coefficient): OR, pointwise and simultaneous CI, p
# (CR2: Satterthwaite df per contrast via clubSandwich::linear_contrast; otherwise normal)
contrasts <- function(m, x, V, W, cr2) {
  b <- coef(m); ok <- names(b)[!is.na(b)]
  if (any(abs(W[, setdiff(colnames(W), ok), drop = FALSE]) > 0)) return(NULL)
  C <- matrix(0, nrow(W), length(ok), dimnames = list(rownames(W), ok)); C[, intersect(colnames(W), ok)] <- W[, intersect(colnames(W), ok)]
  e <- as.numeric(C %*% b[ok]); S <- C %*% V %*% t(C); se <- sqrt(pmax(diag(S), 0)); df <- rep(Inf, nrow(C)); how <- "normaal"
  if (cr2) { Cf <- matrix(0, nrow(C), length(b), dimnames = list(rownames(C), names(b))); Cf[, ok] <- C
    lc <- tryCatch(clubSandwich::linear_contrast(m, vcov = "CR2", cluster = x$centrum, contrasts = Cf, test = "Satterthwaite"), error = function(e) NULL)
    if (is.null(lc)) lc <- tryCatch(clubSandwich::linear_contrast(m, vcov = "CR2", cluster = x$centrum, contrasts = C, test = "Satterthwaite"), error = function(e) NULL)
    if (!is.null(lc) && "df" %in% names(lc)) { df <- as.numeric(lc$df); how <- "Satterthwaite" } else { df <- rep(uniqueN(x$centrum) - 1, nrow(C)); how <- "centra - 1" }
    df[!is.finite(df) | df < 1] <- 1 }
  q <- qt(.975, df); s <- simq(S, df)
  data.table(Contrast = rownames(C), est = e, se = se, df = df, `OR (95% BI)` = fci(e, e - q * se, e + q * se),
             `Simultaan 95% BI` = fci(e, e - s$q * se, e + s$q * se), p = fp(2 * pt(-abs(e / se), df)), dfmethode = how, simmethode = s$how) }
# standardised risks (g-computation) at a series of settings and risk differences versus the reference setting
riskset <- function(m, V, xx, setter, vals, ref, df, lab) {
  b <- coef(m); ok <- names(b)[!is.na(b)]; b <- b[ok]; tt <- delete.response(terms(m))
  one <- function(val) { z <- setter(copy(xx), val); X <- model.matrix(tt, model.frame(tt, z, xlev = m$xlevels))[, ok, drop = FALSE]
    p <- as.numeric(plogis(X %*% b)); list(r = mean(p), g = colMeans(p * (1 - p) * X)) }
  R0 <- one(ref); L <- lapply(vals, one)
  r <- vapply(L, `[[`, numeric(1), "r"); G <- t(vapply(L, `[[`, numeric(length(ok)), "g"))
  ser <- sqrt(pmax(rowSums((G %*% V) * G), 0)) / (r * (1 - r)); q1 <- qt(.975, df)
  out <- data.table(x = vals, `Risico % (95% BI)` = fpp(r, plogis(qlogis(r) - q1 * ser), plogis(qlogis(r) + q1 * ser)))
  nr <- which(vals != ref); if (!length(nr)) { setnames(out, "x", lab); return(out) }
  D <- r[nr] - R0$r; GD <- sweep(G[nr, , drop = FALSE], 2, R0$g); S <- GD %*% V %*% t(GD); sd <- sqrt(pmax(diag(S), 0)); s <- simq(S, rep(df, length(nr)))
  out[, `:=`(`Risicoverschil, %-punt (95% BI)` = "referentie", `Simultaan 95% BI` = "-", p = "-")]
  out[nr, `:=`(`Risicoverschil, %-punt (95% BI)` = fpp(D, D - q1 * sd, D + q1 * sd), `Simultaan 95% BI` = fpp(D, D - s$q * sd, D + s$q * sd), p = fp(2 * pt(-abs(D / sd), df)))]
  setnames(out, "x", lab); out }
# compact view: the cluster-robust models side by side
side <- function(R) { if (is.null(R) || !nrow(R)) return(NULL); out <- unique(R[, .(Contrast)])
  for (l in SHOW) { y <- R[Model == l]; if (!nrow(y)) next
    z <- data.table(Contrast = y$Contrast, a = y$`OR (95% BI)`, s = y$`Simultaan 95% BI`, d = sprintf("%.1f", y$df), p = y$p)
    nm <- c(l, "simultaan", "df", "p"); if ("Richting" %in% names(y)) { z[, r := y$Richting]; nm <- c(nm, "richting") }
    setnames(z, c("a", "s", "d", "p", if ("r" %in% names(z)) "r"), nm); out <- merge(out, z, by = "Contrast", all.x = TRUE, sort = FALSE) }
  out }
setT <- function(kn, sp) function(z, g) { S2 <- rcs_basis(rep(g, nrow(z)), kn); for (j in seq_along(sp)) set(z, j = sp[j], value = S2[, j]); z }
dfof <- function(x, k) if (k$cr2) uniqueN(x$centrum) - 1 else Inf

# 1. spline contrasts A (vs 18), B (vs previous), E (vs 24) + risk differences versus 18 C
spline_block <- function(v, x, yr, dur, risk = TRUE) {
  kn <- as.numeric(quantile(x$temp_min, c(.05, .35, .65, .95))); if (uniqueN(kn) < 4) return(NULL)
  S <- rcs_basis(x$temp_min, kn); sp <- colnames(S); xx <- cbind(copy(x), S); terms <- c(sp, if (dur) "ca10", COVS, if (yr) "year")
  Bm <- sapply(c(GRID, 24), function(g) rcs_basis(g, kn)[1, ]); colnames(Bm) <- c(GRID, "r24"); Bm <- Bm[, !duplicated(colnames(Bm))]
  col <- function(g) Bm[, as.character(g)]
  WA <- t(sapply(GRID[-1], function(g) col(g) - col(18))); rownames(WA) <- paste0(GRID[-1], " vs 18")
  WB <- t(sapply(GRID[-1], function(g) col(g) - col(g - 1))); rownames(WB) <- paste0(GRID[-1], " vs ", GRID[-1] - 1)
  WE <- t(sapply(REF24, function(g) col(g) - col(24))); rownames(WE) <- paste0(REF24, " vs 24")
  WD <- rcs_deriv(GRID, kn); rownames(WD) <- paste0("helling bij ", GRID, " C")
  colnames(WA) <- colnames(WB) <- colnames(WE) <- colnames(WD) <- sp
  RA <- RB <- RE <- RD <- RK <- RK24 <- P <- list()
  for (k in FOUR) { m <- fitg(v, terms, xx, k$fe); V <- vc(m, xx, k$cr2); if (is.null(V)) next
    P[[k$lab]] <- data.table(Model = k$lab, `p verband` = fp(waldp(m, V, sp)), `p niet-lineair` = fp(waldp(m, V, sp[-1])))
    for (nm in c("A", "B", "E", "D")) { r <- contrasts(m, xx, V, get(paste0("W", nm)), k$cr2); if (!is.null(r)) assign(paste0("R", nm), c(get(paste0("R", nm)), list(cbind(Model = k$lab, r)))) }
    if (risk && k$cr2) { r <- tryCatch(riskset(m, V, xx, setT(kn, sp), GRID, 18, dfof(xx, k), "Temperatuur (C)"), error = function(e) NULL); if (!is.null(r)) RK[[k$lab]] <- cbind(Model = k$lab, r)
      r <- tryCatch(riskset(m, V, xx, setT(kn, sp), GRID, 24, dfof(xx, k), "Temperatuur (C)"), error = function(e) NULL); if (!is.null(r)) RK24[[k$lab]] <- cbind(Model = k$lab, r) } }
  RD <- rbindlist(RD); if (nrow(RD)) { q <- qt(.975, RD$df); RD[, Richting := fifelse(est + q * se < 0, "warmer: lager risico", fifelse(est - q * se > 0, "warmer: hoger risico", "geen aantoonbare helling"))] }
  list(p = rbindlist(P), A = rbindlist(RA), B = rbindlist(RB), E = rbindlist(RE), D = RD, RK = rbindlist(RK), RK24 = rbindlist(RK24),
       n = sprintf("%s; knopen %s C", nev(xx, v), paste(sprintf("%.1f", kn), collapse = "/"))) }

# 3. categories: deep (reference) / low-moderate / high-moderate, and bands versus <=18 C
cat_block <- function(v, x, yr, dur) {
  x <- x[temp_min <= 28]; x[, centrum := droplevels(centrum)]
  x[, tc := factor(fcase(temp_min <= 20, "diep", temp_min <= 24, "laag-matig", default = "hoog-matig"), c("diep", "laag-matig", "hoog-matig"))]
  if (uniqueN(x$tc) < 3) return(NULL)
  cnt <- x[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1), Centra = uniqueN(centrum)), by = .(Groep = tc)][order(Groep)]
  W <- rbind(`laag-matig (>20-24) vs diep (<=20)` = c(`tclaag-matig` = 1, `tchoog-matig` = 0), `hoog-matig (>24-28) vs diep (<=20)` = c(0, 1), `hoog-matig vs laag-matig` = c(-1, 1))
  colnames(W) <- c("tclaag-matig", "tchoog-matig"); terms <- c("tc", if (dur) "ca10", COVS, if (yr) "year")
  R <- rbindlist(lapply(FOUR, function(k) { m <- fitg(v, terms, x, k$fe); V <- vc(m, x, k$cr2); if (is.null(V)) return(NULL)
    r <- contrasts(m, x, V, W, k$cr2); if (is.null(r)) NULL else cbind(Model = k$lab, r) }))
  list(cnt = cnt, R = R) }
band_block <- function(v, x, yr, dur, br = BR, lb = LB) {
  x <- copy(x); x[, band := factor(cut(temp_min, br, lb, right = TRUE), lb)]; x[, band := droplevels(band)]
  if (levels(x$band)[1] != lb[1]) return(NULL)
  cnt <- x[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1), Centra = uniqueN(centrum)), by = .(Temperatuurgroep = band)][order(Temperatuurgroep)]
  terms <- c("band", if (dur) "ca10", COVS, if (yr) "year"); lv <- levels(x$band)[-1]
  R <- rbindlist(lapply(FOUR, function(k) { m <- fitg(v, terms, x, k$fe); V <- vc(m, x, k$cr2); if (is.null(V)) return(NULL)
    W <- diag(length(lv)); dimnames(W) <- list(paste0(lv, " vs ", lb[1]), paste0("band", lv)); r <- contrasts(m, x, V, W, k$cr2)
    if (is.null(r)) NULL else cbind(Model = k$lab, r) }))
  list(cnt = cnt, R = R) }

# 2. influence of temperatures below 18 C
range_block <- function(v, x, dur) {
  obs <- x[, .(n = .N, Events = sum(get(v) == 1), `% (ongecorrigeerd)` = round(100 * mean(get(v) == 1), 1), Centra = uniqueN(centrum)), by = .(`Temperatuur (C, afgerond)` = round(temp_min))][order(`Temperatuur (C, afgerond)`)]
  ov <- x[, .(koud = sum(temp_min <= 20), warm = sum(temp_min > 20 & temp_min <= 28)), by = centrum][koud >= 5 & warm >= 5, centrum]
  SUBS <- list(`alle temperaturen` = x, `alleen >=18 C` = x[temp_min >= 18], `alleen 18-28 C` = x[temp_min >= 18 & temp_min <= 28],
               `centra met overlap (>=5 pt <=20 C en >=5 pt >20-28 C)` = x[centrum %in% ov])
  RS <- rbindlist(lapply(names(SUBS), function(nm) { y <- SUBS[[nm]]; y[, centrum := droplevels(centrum)]; if (sum(y[[v]] == 1) < MIN_EV) return(NULL)
    sb <- tryCatch(spline_block(v, y, FALSE, dur, risk = TRUE), error = function(e) NULL); if (is.null(sb)) return(NULL)
    a <- sb$A[Model == "Centrum vast + CR2 (HOOFD)" & Contrast %in% paste0(c(20, 22, 24, 26, 28), " vs 18"), .(Contrast, `OR (95% BI)`, p)]
    rk <- sb$RK[Model == "Centrum vast + CR2 (HOOFD)" & `Temperatuur (C)` %in% c(18, 20, 22, 24, 26, 28)]
    data.table(Selectie = nm, Populatie = sb$n, `p verband (HOOFD)` = sb$p[Model == "Centrum vast + CR2 (HOOFD)", `p verband`],
               `Risico % bij 18/20/22/24/26/28 C (HOOFD)` = paste(sub(" .*", "", rk$`Risico % (95% BI)`), collapse = " / "),
               `OR vs 18 C bij 20/22/24/26/28 (HOOFD)` = paste(sprintf("%s p %s", sub(" .*", "", a$`OR (95% BI)`), a$p), collapse = " | ")) }))
  lt <- band_block(v, x, FALSE, dur, br = c(-Inf, 17.999, 20, 24, 28, Inf), lb = c("<18", "18-20", "20.1-24", "24.1-28", ">28"))
  if (!is.null(lt)) { x2 <- copy(x); x2[, b := factor(cut(temp_min, c(-Inf, 17.999, 20, 24, 28, Inf), c("<18", "18-20", "20.1-24", "24.1-28", ">28")), c("18-20", "<18", "20.1-24", "24.1-28", ">28"))]
    x2[, b := droplevels(b)]; terms <- c("b", if (dur) "ca10", COVS)
    lt$R <- rbindlist(lapply(ROB, function(k) { m <- fitg(v, terms, x2, k$fe); V <- vc(m, x2, k$cr2); if (is.null(V) || !"b<18" %in% names(coef(m))) return(NULL)
      W <- matrix(1, 1, 1, dimnames = list("<18 vs 18-20", "b<18")); r <- contrasts(m, x2, V, W, TRUE); if (is.null(r)) NULL else cbind(Model = k$lab, r) })) }
  list(obs = obs, RS = RS, lt = lt) }

# 4. duration of arrest as a spline, reference 20 min, adjusted for temperature (spline)
dur_block <- function(v, x, yr) {
  knT <- as.numeric(quantile(x$temp_min, c(.05, .35, .65, .95))); knD <- as.numeric(quantile(x$cadur, c(.10, .50, .90))); if (uniqueN(knT) < 4 || uniqueN(knD) < 3) return(NULL)
  ST <- rcs_basis(x$temp_min, knT, "sp"); SD <- rcs_basis(x$cadur, knD, "ds"); xx <- cbind(copy(x), ST, SD); ds <- colnames(SD)
  grid <- DGRID[DGRID >= floor(min(x$cadur)) & DGRID <= ceiling(max(x$cadur))]; if (!20 %in% grid) return(NULL)
  terms <- c(colnames(ST), ds, COVS, if (yr) "year")
  setD <- function(z, g) { S2 <- rcs_basis(rep(g, nrow(z)), knD, "ds"); for (j in seq_along(ds)) set(z, j = ds[j], value = S2[, j]); z }
  W <- t(sapply(setdiff(grid, 20), function(g) rcs_basis(g, knD, "ds")[1, ] - rcs_basis(20, knD, "ds")[1, ])); rownames(W) <- paste0(setdiff(grid, 20), " vs 20 min"); colnames(W) <- ds
  P <- R <- RK <- list()
  for (k in FOUR) { m <- fitg(v, terms, xx, k$fe); V <- vc(m, xx, k$cr2); if (is.null(V)) next
    P[[k$lab]] <- data.table(Model = k$lab, `p verband duur` = fp(waldp(m, V, ds)), `p niet-lineair duur` = fp(waldp(m, V, ds[-1])))
    r <- contrasts(m, xx, V, W, k$cr2); if (!is.null(r)) R[[k$lab]] <- cbind(Model = k$lab, r)
    if (k$cr2) { r <- tryCatch(riskset(m, V, xx, setD, grid, 20, dfof(xx, k), "Duur stilstand (min)"), error = function(e) NULL); if (!is.null(r)) RK[[k$lab]] <- cbind(Model = k$lab, r) } }
  cnt <- xx[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1), Centra = uniqueN(centrum)), by = .(`Duur (min)` = cut(cadur, DBR, right = TRUE))][order(`Duur (min)`)]
  # segmented (piecewise linear) duration at 25 min, per 10 min; temperature as spline
  xx[, `:=`(d10 = cadur / 10, d10b = pmax(cadur - 25, 0) / 10)]; tS <- c(colnames(ST), "d10", "d10b", COVS, if (yr) "year")
  WS <- rbind(`<=25 min, per 10 min` = c(d10 = 1, d10b = 0), `>25 min, per 10 min` = c(1, 1), `verandering helling bij 25 min (ratio)` = c(0, 1)); colnames(WS) <- c("d10", "d10b")
  SG <- rbindlist(lapply(ROB, function(k) { m <- fitg(v, tS, xx, k$fe); V <- vc(m, xx, k$cr2); if (is.null(V)) return(NULL); r <- contrasts(m, xx, V, WS, TRUE)
    if (is.null(r)) NULL else cbind(Model = k$lab, r[, .(Contrast, `OR (95% BI)`, df = sprintf("%.1f", df), p)]) }))
  # profile likelihood over candidate breakpoints (centre fixed effect): uncertainty around any breakpoint (not a safety threshold)
  bps <- seq(max(10, ceiling(quantile(xx$cadur, .10))), min(60, floor(quantile(xx$cadur, .90))), 1)
  dev <- vapply(bps, function(bp) { z <- copy(xx)[, `:=`(d10 = cadur / 10, d10b = pmax(cadur - bp, 0) / 10)]; deviance(fitg(v, tS, z, TRUE)) }, numeric(1))
  ci <- bps[dev <= min(dev) + qchisq(.95, 1)]
  PB <- data.table(`Best passend omslagpunt (min)` = bps[which.min(dev)], `95% profiel-BI (min)` = sprintf("%d-%d", min(ci), max(ci)),
                   `Deviance-verschil t.o.v. lineair` = sprintf("%.2f", deviance(fitg(v, c(colnames(ST), "d10", COVS, if (yr) "year"), xx, TRUE)) - min(dev)),
                   `Onderzocht bereik (min)` = sprintf("%d-%d", min(bps), max(bps)))
  list(p = rbindlist(P), R = rbindlist(R), RK = rbindlist(RK), cnt = cnt, SG = SG, PB = PB, n = sprintf("%s; knopen duur %s min", nev(xx, v), paste(sprintf("%.0f", knD), collapse = "/"))) }

# GAM: s(temperature) + s(duration) + ti(temperature, duration) + covariates + centre (mgcv, REML). Model-based uncertainty
# (posterior simulation, 1000 draws); clustering not taken into account. Cells only with >= MIN_CELL patients nearby.
gam_block <- function(v, x) {
  f <- as.formula(paste(v, "~ s(temp_min, k = 4) + s(cadur, k = 4) + ti(temp_min, cadur, k = c(4, 4)) +", paste(COVS, collapse = " + "), "+ centrum"))
  g <- suppressWarnings(mgcv::gam(f, family = binomial(), method = "REML", data = x)); st <- summary(g)$s.table
  ST <- data.table(Term = rownames(st), edf = sprintf("%.2f", st[, "edf"]), p = fp(st[, "p-value"]))
  L <- chol(g$Vp); B <- matrix(rnorm(1000 * length(coef(g))), 1000) %*% L; B <- sweep(B, 2, coef(g), "+")
  cells <- CJ(t = GAM_T, d = GAM_D)[, nb := mapply(function(a, b) nrow(x[abs(temp_min - a) <= 2 & abs(cadur - b) <= 10]), t, d)]
  H <- rbindlist(lapply(seq_len(nrow(cells)), function(i) { c0 <- cells[i]
    r <- if (c0$nb < MIN_CELL) NA_real_ else { z <- copy(x)[, `:=`(temp_min = c0$t, cadur = c0$d)]; X <- predict(g, z, type = "lpmatrix"); colMeans(plogis(X %*% t(B))) }
    data.table(`Temperatuur (C)` = c0$t, `Duur (min)` = c0$d, `n in omgeving` = c0$nb, risk = if (anyNA(r)) NA_real_ else 100 * mean(plogis(predict(g, copy(x)[, `:=`(temp_min = c0$t, cadur = c0$d)]))),
               `Risico % (95% BI)` = if (anyNA(r)) "onvoldoende ondersteuning" else sprintf("%.1f (%.1f-%.1f)", 100 * mean(plogis(predict(g, copy(x)[, `:=`(temp_min = c0$t, cadur = c0$d)]))), 100 * quantile(r, .025), 100 * quantile(r, .975))) }))
  list(st = ST, H = H, n = nev(x, v)) }
plot_heat <- function(HL, file) {
  HL <- HL[!vapply(HL, is.null, logical(1))]; if (!length(HL)) return(invisible(NULL)); n <- length(HL)
  png(file, width = 620 * n, height = 560, res = 110); op <- par(mfrow = c(1, n), mar = c(4.5, 4.5, 3.5, 1)); on.exit({ par(op); dev.off() })
  pal <- colorRampPalette(c("#EAF5EF", "#8FCDB4", "#3FA37C", "#0A7353", "#05402E"))(100)
  for (nm in names(HL)) { H <- HL[[nm]]; rmax <- max(H$risk, na.rm = TRUE); if (!is.finite(rmax)) next
    plot(NA, xlim = c(.5, length(GAM_D) + .5), ylim = c(.5, length(GAM_T) + .5), axes = FALSE, xlab = "Duur circulatiestilstand (min)", ylab = "Nadirtemperatuur (C)", main = nm)
    axis(1, seq_along(GAM_D), GAM_D, tick = FALSE); axis(2, seq_along(GAM_T), GAM_T, las = 1, tick = FALSE)
    for (i in seq_len(nrow(H))) { xi <- match(H$`Duur (min)`[i], GAM_D); yi <- match(H$`Temperatuur (C)`[i], GAM_T)
      if (is.na(H$risk[i])) { rect(xi - .48, yi - .48, xi + .48, yi + .48, col = "white", border = "#E3E8E6"); next }
      ci <- max(1, ceiling(100 * H$risk[i] / rmax)); rect(xi - .48, yi - .48, xi + .48, yi + .48, col = pal[ci], border = "white")
      text(xi, yi, sprintf("%.1f", H$risk[i]), col = if (ci > 55) "white" else "#1F2A2E", cex = .9) } } }

# 5. temperature x duration grid (linear interaction model; HOOFD and CR2 without centre)
grid_block <- function(v, x) {
  xx <- copy(x)[, `:=`(Tc = temp_min - 24, Dc = (cadur - 40) / 10)]; terms <- c("Tc", "Dc", "Tc:Dc", COVS)
  cells <- CJ(t = TGRID6, d = DGRID6)[, nb := mapply(function(a, b) nrow(xx[abs(temp_min - a) <= 2 & abs(cadur - b) <= 10]), t, d)]
  rbindlist(lapply(ROB, function(k) { m <- fitg(v, terms, xx, k$fe); V <- vc(m, xx, k$cr2); if (is.null(V)) return(NULL)
    pint <- contrasts(m, xx, V, matrix(1, 1, 1, dimnames = list("Tc x Dc", "Tc:Dc")), TRUE)$p
    rbindlist(lapply(seq_len(nrow(cells)), function(i) { c0 <- cells[i]
      r <- if (c0$nb < MIN_CELL) "onvoldoende ondersteuning" else tryCatch(riskset(m, V, xx, function(z, g) z[, `:=`(Tc = c0$t - 24, Dc = (c0$d - 40) / 10)], 1, 1, dfof(xx, k), "s")$`Risico % (95% BI)`, error = function(e) "-")
      data.table(Model = k$lab, `p interactie` = pint, `Duur (min)` = c0$d, `Temperatuur (C)` = c0$t, `n in omgeving` = c0$nb, `Risico % (95% BI)` = r) })) })) }

# 6. interaction deep hypothermia x concomitant surgery (all arch operations)
inter_block <- function(v, x, yr, extra) {
  terms <- c("deep", "conc", "deep:conc", extra, COVS, if (yr) "year")
  W <- rbind(`Interactie (ratio van OR's)` = c(deep = 0, `deep:conc` = 1), `OR diep, geisoleerd` = c(deep = 1, `deep:conc` = 0), `OR diep, met gelijktijdige chirurgie` = c(deep = 1, `deep:conc` = 1))
  rbindlist(lapply(FOUR, function(k) { m <- fitg(v, terms, x, k$fe); V <- vc(m, x, k$cr2); if (is.null(V)) return(NULL)
    r <- contrasts(m, x, V, W, k$cr2); if (is.null(r)) NULL else cbind(Model = k$lab, r[, .(Contrast, `OR (95% BI)`, df = sprintf("%.1f", df), p)]) })) }

# compact core table for the console (primary model: centre fixed + CR2, with duration of arrest, without year)
kern_lines <- function(lab, SB, CB, RB, DB, GM, I1) {
  k <- character(0); h <- "Centrum vast + CR2 (HOOFD)"
  if (!is.null(SB) && nrow(SB$A)) { A <- SB$A[Model == h]; B <- SB$B[Model == h]; D <- SB$D[Model == h]; R <- SB$RK[Model == h]; E <- SB$E[Model == h]
    T <- data.table(`T (C)` = GRID, `OR vs 18 (95% BI)` = c("referentie", A$`OR (95% BI)`), simultaan = c("-", A$`Simultaan 95% BI`), p = c("-", A$p),
                    `Risico %` = sub(" .*", "", R$`Risico % (95% BI)`), `Verschil vs 18, %-punt (95% BI)` = R$`Risicoverschil, %-punt (95% BI)`, `p verschil` = R$p,
                    `OR vs vorige graad` = c("-", B$`OR (95% BI)`), `p vorige` = c("-", B$p), `Helling (OR per 1 C warmer)` = D$`OR (95% BI)`, Richting = D$Richting)
    k <- c(k, sprintf("%s | %s | spline p verband %s, niet-lineair %s", lab, SB$n, SB$p[Model == h, `p verband`], SB$p[Model == h, `p niet-lineair`]), pr(T),
           paste0("Versus 24 C: ", paste(sprintf("%s %s p %s", E$Contrast, E$`OR (95% BI)`, E$p), collapse = " | "))) }
  if (!is.null(CB) && nrow(CB$R)) { C <- CB$R[Model == h]; k <- c(k, paste0("Drie groepen: ", paste(sprintf("%s %s p %s", C$Contrast, C$`OR (95% BI)`, C$p), collapse = " | "))) }
  if (!is.null(RB) && nrow(RB$RS)) k <- c(k, "Temperatuurselectie (met duur): p verband | risico % 18/20/22/24/26/28 | OR vs 18 bij 20/22/24/26/28", sprintf("  %s: p %s | %s | %s", RB$RS$Selectie, RB$RS$`p verband (HOOFD)`, RB$RS$`Risico % bij 18/20/22/24/26/28 C (HOOFD)`, RB$RS$`OR vs 18 C bij 20/22/24/26/28 (HOOFD)`))
  if (!is.null(DB)) { P <- DB$p[Model == h]; S <- DB$SG[Model == h]; R <- DB$RK[Model == h]
    k <- c(k, sprintf("Duur (spline, 3 knopen): p verband %s, niet-lineair %s | risico %% bij %s min: %s", P$`p verband duur`, P$`p niet-lineair duur`, paste(R$`Duur stilstand (min)`, collapse = "/"), paste(sub(" .*", "", R$`Risico % (95% BI)`), collapse = " / ")),
           paste0("Duur gesegmenteerd bij 25 min: ", paste(sprintf("%s %s p %s", S$Contrast, S$`OR (95% BI)`, S$p), collapse = " | ")),
           sprintf("Omslagpunt profiel-likelihood: %s min (95%% BI %s)", DB$PB$`Best passend omslagpunt (min)`, DB$PB$`95% profiel-BI (min)`)) }
  if (!is.null(GM)) k <- c(k, paste0("GAM: ", paste(sprintf("%s edf %s p %s", GM$st$Term, GM$st$edf, GM$st$p), collapse = " | ")))
  if (!is.null(I1) && nrow(I1)) { I <- I1[Model == h]; k <- c(k, paste0("Interactie diep x gelijktijdige chirurgie (stilstand): ", paste(sprintf("%s %s p %s", I$Contrast, I$`OR (95% BI)`, I$p), collapse = " | "))) }
  c(k, "") }
wo <- function(x, name) if (!is.null(x) && nrow(x)) write_out(x, SUB, name)
rk_side <- function(RK) { if (is.null(RK) || !nrow(RK)) return(NULL); RK[, -c("p"), with = FALSE][, p := RK$p][] }

# ---- run -------------------------------------------------------------------------------------------
out <- c(sprintf("ARTIKEL 3a (EXPLORATIEF): NADIRTEMPERATUUR MET 18 C ALS REFERENTIE, EN DUUR STILSTAND - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "Patienten met circulatiestilstand, non-acuut (D1). Correctie: leeftijd, geslacht, EuroSCORE II (logit), eerdere hartchirurgie; varianten met/zonder centrum, operatiejaar (lineair) en duur stilstand.",
  sprintf("Spline: 4 knopen (5/35/65/95e percentiel). OR-contrasten: CR2 met Satterthwaite-vrijheidsgraden per contrast. Risicoverschillen: deltamethode, t met (centra - 1) df. Simultaan 95%% BI over de reeks: %s.",
          if (HAS_MVT) "max-t (multivariate t)" else "Bonferroni (pakket mvtnorm niet aanwezig)"),
  "Tekst: de twee cluster-robuuste modellen (zonder centrum, CR2 | centrum vast + CR2 = HOOFD). CSV: ook naief en centrum vast zonder CR2. Complete case.",
  if (HAS_STRICT) "Strikt electief aneurysma = urgentie 10 en pathologie aneurysma; hemiarch versus totale boog is niet geregistreerd." else "Strikt electief aneurysma: urgentie/path3 niet in de data; niet uitgevoerd.", "")
POPS <- list(list(lab = "GEISOLEERDE BOOGCHIRURGIE (ZONDER GELIJKTIJDIGE CABG/KLEPCHIRURGIE)", tag = "geisoleerd", iso = TRUE, strict = FALSE),
             list(lab = "ALLE BOOGOPERATIES (MET EN ZONDER GELIJKTIJDIGE CHIRURGIE)", tag = "alleboog", iso = FALSE, strict = FALSE))
if (HAS_STRICT) POPS <- c(POPS, list(list(lab = "STRIKT ELECTIEF ANEURYSMA, GEISOLEERD", tag = "strikt_geisoleerd", iso = TRUE, strict = TRUE),
                                     list(lab = "STRIKT ELECTIEF ANEURYSMA, ALLE BOOGOPERATIES", tag = "strikt_alleboog", iso = FALSE, strict = TRUE)))
kern <- c(sprintf("ARTIKEL 3a KERNTABELLEN (exploratief) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "Primair model: spline nadirtemperatuur (4 knopen) + duur stilstand per 10 min + leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie + centrum vast; CR2 (HOOFD); stilstand met geregistreerde duur.",
  "OR: Satterthwaite-df per contrast; simultaan = 95% BI over de reeks. Risicoverschil: gestandaardiseerd, deltamethode. Volledige uitvoer (alle modelvarianten): overzicht_artikel3a_ref18.txt.", "")
if (isTRUE(getOption("ref18.quick"))) { POPS <- POPS[1]; P0S <- P0S[1] }   # test option only
for (pp in POPS) for (P0 in P0S) {
  lab <- sprintf("%s | %d-%d", pp$lab, P0, P1); tag <- paste0(pp$tag, "_", P0); log_msg(lab)
  xall <- d0[year >= P0 & year <= P1 & (conc == 0L | !pp$iso) & (strict | !pp$strict)]
  xg <- xall[complete.cases(xall[, c(COVS, "centrum", "temp_min", "arrest", "year"), with = FALSE])]
  out <- c(out, sprintf("######################## %s: %d patienten; %d met covariaten, temperatuur en stilstand ja/nee bekend; %d met stilstand ########################",
                        lab, nrow(xall), nrow(xg), sum(xg$arrest == 1)), "")
  HEAT <- list(); kern <- c(kern, sprintf("######## %s ########", lab))
  for (v in names(OUTS)) {
    SBp <- CBp <- RBp <- DBp <- GMp <- I1p <- NULL
    xv <- odat(xg, v); xa <- xv[arrest == 1]; xa[, centrum := droplevels(centrum)]; xd <- xa[!is.na(ca10)]; xd[, centrum := droplevels(centrum)]
    out <- c(out, sprintf("==== %s ====", OUTS[[v]]), "")
    for (mv in VARS) {
      x <- if (mv$dur) xd else xa; sfx <- paste0(v, "_", if (mv$yr) "metjaar" else "zonderjaar", "_", if (mv$dur) "metduur" else "zonderduur", "_", tag)
      if (sum(x[[v]] == 1) < MIN_EV) { out <- c(out, sprintf("-- %s: minder dan %d events --", mv$lab, MIN_EV), ""); next }
      SB <- tryCatch(spline_block(v, x, mv$yr, mv$dur), error = function(e) NULL)
      if (!is.null(SB)) {
        for (nm in c("A", "B", "E", "D")) wo(cbind(Uitkomst = OUTS[[v]], Reeks = nm, SB[[nm]]), paste0("1", nm, "_", sfx)); wo(cbind(Uitkomst = OUTS[[v]], SB$RK), paste0("1A_risicoverschil_", sfx)); wo(cbind(Uitkomst = OUTS[[v]], SB$RK24), paste0("1E_risicoverschil_", sfx))
        out <- c(out, sprintf("-- %s (%s) --", toupper(mv$lab), SB$n), "1. Spline: p voor verband en niet-lineariteit", pr(SB$p), "",
                 "1A. ELKE GRAAD VERSUS 18 C: ODDS RATIO", pr(side(SB$A)), "",
                 "1A. ELKE GRAAD VERSUS 18 C: GESTANDAARDISEERD RISICO EN ABSOLUUT RISICOVERSCHIL", pr(rk_side(SB$RK)), "",
                 "1B. ELKE GRAAD VERSUS DE VORIGE GRAAD", pr(side(SB$B)), "",
                 "1C. AFGELEIDE VAN DE CURVE: OR PER 1 C WARMER BIJ ELKE TEMPERATUUR (richting op basis van puntsgewijs 95% BI)", pr(side(SB$D)), "",
                 "1E. VERSUS 24 C (contrasten zoals Seese et al.): ODDS RATIO", pr(side(SB$E)), "",
                 "1E. VERSUS 24 C: GESTANDAARDISEERD RISICO EN ABSOLUUT RISICOVERSCHIL", pr(rk_side(SB$RK24)), "") }
      CB <- tryCatch(cat_block(v, x, mv$yr, mv$dur), error = function(e) NULL)
      if (!mv$yr && mv$dur) { SBp <- SB; CBp <- CB }
      if (!is.null(CB) && nrow(CB$R)) { wo(cbind(Uitkomst = OUTS[[v]], CB$R), paste0("3_drie_groepen_", sfx))
        out <- c(out, "3. DRIE GROEPEN (diep <=20 C = referentie; laag-matig >20-24 C; hoog-matig >24-28 C)", pr(CB$cnt), pr(side(CB$R)), "") }
      BB <- tryCatch(band_block(v, x, mv$yr, mv$dur), error = function(e) NULL)
      if (!is.null(BB) && nrow(BB$R)) { wo(cbind(Uitkomst = OUTS[[v]], BB$R), paste0("3_groepen_vs18_", sfx))
        out <- c(out, "3b. TEMPERATUURGROEPEN VERSUS <=18 C", pr(BB$cnt), pr(side(BB$R)), "") }
    }
    if (!pp$strict) {
      for (dur in c(FALSE, TRUE)) { x <- if (dur) xd else xa; if (sum(x[[v]] == 1) < MIN_EV) next
        RB <- tryCatch(range_block(v, x, dur), error = function(e) NULL); if (is.null(RB)) next; if (dur) RBp <- RB
        sfx <- paste0(v, if (dur) "_metduur_" else "_zonderduur_", tag); wo(RB$obs, paste0("2_aantallen_per_graad_", sfx)); wo(RB$RS, paste0("2_selectie_", sfx))
        out <- c(out, sprintf("2. INVLOED VAN TEMPERATUREN ONDER 18 C (%s duur, zonder jaar)", if (dur) "met" else "zonder"), "Waargenomen aantallen per afgeronde graad", pr(RB$obs), "",
                 "Spline herhaald per temperatuurselectie (knopen opnieuw geschat)", pr(RB$RS), "")
        if (!is.null(RB$lt)) out <- c(out, "Temperaturen <18 C als aparte groep (referentie 18-20 C)", pr(RB$lt$cnt), pr(side(RB$lt$R)), "") }
      if (sum(xd[[v]] == 1) >= MIN_EV) {
        for (yr in c(FALSE, TRUE)) { DB <- tryCatch(dur_block(v, xd, yr), error = function(e) NULL); if (is.null(DB)) next; if (!yr) DBp <- DB
          sfx <- paste0(v, if (yr) "_metjaar_" else "_zonderjaar_", tag); wo(cbind(Uitkomst = OUTS[[v]], DB$R), paste0("4_duur_or_", sfx)); wo(cbind(Uitkomst = OUTS[[v]], DB$RK), paste0("4_duur_risico_", sfx))
          out <- c(out, sprintf("4. DUUR STILSTAND ALS SPLINE (referentie 20 min; + nadirtemperatuur als spline; %s; %s)", if (yr) "met jaar" else "zonder jaar", DB$n), pr(DB$p), pr(side(DB$R)), pr(rk_side(DB$RK)), "",
                   "4b. Aantallen per duurinterval", pr(DB$cnt), "", "4c. Gesegmenteerd model, omslagpunt 25 min (extern gemotiveerd; geen veilige tijdsgrens)", pr(DB$SG), "",
                   "4d. Profiel-likelihood over mogelijke omslagpunten (centrum vast): onzekerheid rond een omslagpunt", pr(DB$PB), "")
          wo(cbind(Uitkomst = OUTS[[v]], DB$SG), paste0("4_duur_segment25_", sfx)); wo(cbind(Uitkomst = OUTS[[v]], DB$PB), paste0("4_duur_omslagpunt_", sfx)) }
        GB <- tryCatch(grid_block(v, xd), error = function(e) NULL)
        if (!is.null(GB) && nrow(GB)) { wo(cbind(Uitkomst = OUTS[[v]], GB), paste0("5_raster_temp_duur_", v, "_", tag))
          out <- c(out, sprintf("5. GESTANDAARDISEERD RISICO PER TEMPERATUUR EN DUUR (lineaire interactie, zonder jaar); alleen waar >= %d patienten binnen +-2 C en +-10 min", MIN_CELL),
                   pr(dcast(GB, Model + `p interactie` + `Duur (min)` ~ paste0(`Temperatuur (C)`, " C"), value.var = "Risico % (95% BI)")), "") }
        if (HAS_GAM && v %in% GAM_OUT) { GM <- tryCatch(gam_block(v, xd), error = function(e) NULL)
          if (!is.null(GM)) { GMp <- GM; HEAT[[OUTS[[v]]]] <- GM$H; wo(cbind(Uitkomst = OUTS[[v]], GM$H[, !"risk"]), paste0("5b_gam_", v, "_", tag))
            out <- c(out, sprintf("5b. GAM (exploratief): s(temperatuur) + s(duur) + ti(temperatuur, duur) + covariaten + centrum; REML (%s). Onzekerheid modelgebaseerd (geen correctie voor clustering)", GM$n), pr(GM$st), "",
                     sprintf("Gestandaardiseerd risico %% (95%% BI); alleen waar >= %d patienten binnen +-2 C en +-10 min", MIN_CELL),
                     pr(dcast(GM$H, `Temperatuur (C)` ~ paste0(`Duur (min)`, " min"), value.var = "Risico % (95% BI)")), "") } }
        C1 <- tryCatch(cat_block(v, xd, FALSE, FALSE), error = function(e) NULL); C2 <- tryCatch(cat_block(v, xd, FALSE, TRUE), error = function(e) NULL)
        if (!is.null(C1) && !is.null(C2)) { wo(cbind(Uitkomst = OUTS[[v]], rbind(cbind(Duur = "zonder", C1$R), cbind(Duur = "met", C2$R))), paste0("3c_drie_groepen_zelfde_pt_", v, "_", tag))
          out <- c(out, "3c. DRIE GROEPEN OP DEZELFDE PATIENTEN (stilstand met geregistreerde duur; zonder jaar): zonder en met correctie voor duur", pr(C1$cnt),
                   "zonder duur", pr(side(C1$R)), "met duur", pr(side(C2$R)), "") } } }
    if (!pp$iso && !pp$strict) {
      xdm <- xa[temp_min <= 28]; xdm[, centrum := droplevels(centrum)]
      if (sum(xdm[[v]] == 1) >= MIN_EV && uniqueN(xdm$deep) == 2 && uniqueN(xdm$conc) == 2) {
        tb <- xdm[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1)), by = .(Gelijktijdig = fifelse(conc == 1, "ja", "nee"), Diep = fifelse(deep == 1, "<=20 C", "20.1-28 C"))][order(Gelijktijdig, Diep)]
        out <- c(out, sprintf("6. INTERACTIE DIEPE HYPOTHERMIE x GELIJKTIJDIGE CHIRURGIE (zonder duur): stilstand-patienten, diep versus matig (%s)", nev(xdm, v)), pr(tb), "")
        xall2 <- xv[!is.na(deep)]; xall2[, centrum := droplevels(centrum)]
        for (yr in c(FALSE, TRUE)) {
          I1 <- tryCatch(inter_block(v, xdm, yr, NULL), error = function(e) NULL); I2 <- tryCatch(inter_block(v, xall2, yr, "arrest"), error = function(e) NULL); if (!yr) I1p <- I1
          if (!is.null(I1)) { wo(cbind(Uitkomst = OUTS[[v]], I1), paste0("6_interactie_stilstand_", v, if (yr) "_metjaar_" else "_zonderjaar_", tag))
            out <- c(out, sprintf("6a. Stilstand, diep versus matig, %s", if (yr) "met jaar" else "zonder jaar"), pr(I1), "") }
          if (!is.null(I2)) { wo(cbind(Uitkomst = OUTS[[v]], I2), paste0("6_interactie_allept_", v, if (yr) "_metjaar_" else "_zonderjaar_", tag))
            out <- c(out, sprintf("6b. Alle patienten, diep versus niet-diep (+ stilstand ja/nee; %s), %s", nev(xall2, v), if (yr) "met jaar" else "zonder jaar"), pr(I2), "") } } } }
    kern <- c(kern, kern_lines(OUTS[[v]], SBp, CBp, RBp, DBp, GMp, I1p))
  }
  if (length(HEAT)) plot_heat(HEAT, file.path(out_dir(SUB), paste0("figuur_gam_heatmap_temperatuur_duur_", tag, ".png")))
}
out <- c(out, sprintf("Tabellen (CSV) en heatmaps (PNG) in: %s", normalizePath(out_dir(SUB))), sprintf("Eenjaarssterfte t/m operatiejaar %d. Complete case. Alle analyses exploratief.", D1Y_LAST))
f_out <- file.path(out_dir(SUB), "overzicht_artikel3a_ref18.txt")
f_kern <- file.path(out_dir(SUB), "kern_artikel3a_ref18.txt")
writeLines(out, f_out); writeLines(kern, f_kern); cat(kern, sep = "\n")
cat("\nKLAAR.\n  Kerntabellen (hierboven):", normalizePath(f_kern), "\n  Volledige uitvoer:", normalizePath(f_out), "\n")
if (interactive()) { try(file.show(f_kern), silent = TRUE); try(file.show(f_out), silent = TRUE) }
