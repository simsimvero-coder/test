# =============================================================================
# artikel3_delier_samenvatting.R  (standalone, ONE file; run after run_all.R)   Paper 3.
# Needs no other analysis script. Two steps:
# STEP 1  Delirium (variable delier; recorded only from handbook v22.2.0, operations from July 2022):
#   A strategy contrasts S6/S5, B curves per degree and per minute (OR vs 20 C / 24 C / 30 min),
#   C duration groups; four ways (naive, CR2, centre fixed effect, centre fixed effect + CR2 = MAIN);
#   groups D1 (acute, non-acute); without and with concomitant surgery; operations 2022-2024 only;
#   records without a delirium value excluded (complete case). No mediation.
#   Output: results/complete_case/paper3_delier/
# STEP 2  Compact check summary (fits NO models): reads the stored output of the main curves run
#   (paper3_mediation_curves, if present) and of step 1 (paper3_delier). Per population and outcome:
#   n/events; contrasts with MAIN p < 0.10 plus the two fixed rows, with centre-fixed p; curve
#   p-values, risks and ORs at fixed points and every x whose CI excludes 1; duration groups;
#   all mediation rows. Output: samenvatting_artikel3_*.txt in those folders.
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
options(a3.delier = TRUE)
# ---- STEP 1: delirium analysis ---------------------------------------------------------------
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper3_mediation_curves"; options(width = 250); set.seed(CONFIG$seed)
NBOOT <- 200; MIN_EV <- 10
log_msg("Start artikel3_mediatie_curven")
d0 <- copy(analysis_datasets()[[1]])
need <- c("year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "d1y", "renal", "stroke_def", "gi")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel3_mediatie_curven: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0[, `:=`(grp = group_of(d0, "D1"), iso = !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
d0 <- d0[!is.na(grp)]
d0[, `:=`(cold2 = -temp_min / 2, deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)), arrest = as.integer(circ_arrest_b),
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)))]
d0[, `:=`(cadur = fifelse(arrest %in% 1 & ca_min > 0, as.numeric(ca_min), NA_real_))]
d0[, cadur0 := fifelse(arrest %in% 0, 0, cadur)]
d0[, tcat := fcase(temp_min <= 20, "diep (<=20 C)", temp_min > 20 & temp_min <= 28, "matig (20.1-28 C)", temp_min > 28, "mild (>28 C)")]
d0[, S6 := factor(fifelse(is.na(arrest) | is.na(tcat), NA_character_, paste0(fifelse(arrest == 1, "Stilstand, ", "Geen stilstand, "), tcat)),
                  c("Stilstand, matig (20.1-28 C)", "Stilstand, diep (<=20 C)", "Stilstand, mild (>28 C)",
                    "Geen stilstand, diep (<=20 C)", "Geen stilstand, matig (20.1-28 C)", "Geen stilstand, mild (>28 C)"))]
d0[, S5 := factor(fcase(arrest %in% 1 & !is.na(tcat), paste0("Stilstand, ", tcat),
                        arrest %in% 0 & temp_min <= 20, "Geen stilstand, <=20 C", arrest %in% 0 & temp_min > 20, "Geen stilstand, >20 C"),
                  c("Stilstand, matig (20.1-28 C)", "Stilstand, diep (<=20 C)", "Stilstand, mild (>28 C)", "Geen stilstand, <=20 C", "Geen stilstand, >20 C"))]
d0[, durgrp := factor(fcase(cadur <= 30, "<=30 min", cadur > 30 & cadur <= 60, "31-60 min", cadur > 60, ">60 min"), c("<=30 min", "31-60 min", ">60 min"))]
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen",
          stroke_def = "Beroerte met restverschijnselen", gi = "Gastro-intestinale complicatie")
if ("vent24" %in% names(d0)) OUTS <- c(OUTS, vent24 = "Beademing >24 uur")
if ("rethor" %in% names(d0)) OUTS <- c(OUTS, rethor = "Reinterventie bloeding/tamponade")
COVS <- c("age10", "female", "logit_es2", "redo")
D1Y_LAST <- CONFIG$d1y_last_year; P1 <- max(CONFIG$study_years); P0S <- c(min(CONFIG$study_years), 2018L)
DO_MED <- TRUE
# Delirium mode (set by artikel3_delier_samenvatting.R through options(a3.delier = TRUE)): delirium is recorded only from
# handbook v22.2.0 (operations from July 2022); analysed for operations 2022-2024, records without a value excluded.
if (isTRUE(getOption("a3.delier"))) {
  if (!"delirium" %in% names(d0)) stop("artikel3_delier: variable 'delirium' (delier) not in the data. Nothing was written.")
  d0[, delier22 := fifelse(year >= 2022L, suppressWarnings(as.integer(as.character(delirium))), NA_integer_)]
  OUTS <- c(delier22 = "Delier (operaties vanaf 2022)"); P0S <- 2022L; SUB <- "paper3_delier"; DO_MED <- FALSE
}

# ---- helpers --------------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fmt <- function(b, lo, hi) ifelse(is.na(b), "-", ifelse(abs(b) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf("%.2f (%.2f-%.2f)", exp(b), exp(lo), exp(hi))))
pr <- function(x) capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
fitg <- function(y, terms, x, fe) suppressWarnings(glm(as.formula(paste(y, "~", paste(c(terms, if (fe) "centrum"), collapse = " + "))), binomial, x))
vc <- function(m, x, cr2) { b <- coef(m); ok <- names(b)[!is.na(b)]
  V <- if (cr2) tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) NULL) else vcov(m)
  if (is.null(V)) NULL else V[ok, ok] }
lincomb <- function(m, V, w, df) { b <- coef(m); if (any(!names(w)[w != 0] %in% names(b)[!is.na(b)])) return(c("niet schatbaar", "-"))
  ok <- names(b)[!is.na(b)]; w <- w[ok]; w[is.na(w)] <- 0
  e <- sum(w * b[ok]); se <- sqrt(max(as.numeric(t(w) %*% V %*% w), 0)); q <- if (is.null(df)) 1.96 else qt(.975, df)
  o <- fmt(e, e - q * se, e + q * se); if (o == "niet schatbaar") return(c(o, "-"))
  c(o, fp(2 * (if (is.null(df)) pnorm(-abs(e / se)) else pt(-abs(e / se), df)))) }
odat <- function(x, v) { x <- x[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]; x[, centrum := droplevels(centrum)]; x }
rcs_basis <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("sp", seq_len(ncol(m))); m }
FOUR <- list(list(lab = "Naief", fe = FALSE, cr2 = FALSE), list(lab = "CR2", fe = FALSE, cr2 = TRUE),
             list(lab = "Centrum vast", fe = TRUE, cr2 = FALSE), list(lab = "Centrum vast + CR2 (HOOFD)", fe = TRUE, cr2 = TRUE))

# ---- A. all pairwise strategy contrasts -------------------------------------------------------------
pairs_all <- function(v, x, fac) {
  lev <- levels(droplevels(x[[fac]])); if (length(lev) < 2) return(NULL)
  cmb <- combn(lev, 2); res <- list()
  for (k in FOUR) {
    m <- fitg(v, c(fac, COVS), x, k$fe); V <- vc(m, x, k$cr2); if (is.null(V)) next
    df <- if (k$cr2) nlevels(x$centrum) - 1 else NULL
    for (j in seq_len(ncol(cmb))) { a <- cmb[1, j]; b <- cmb[2, j]
      w <- setNames(numeric(0), character(0)); if (a != lev[1]) w[paste0(fac, a)] <- 1; if (b != lev[1]) w[paste0(fac, b)] <- -1
      na <- sum(x[[fac]] == a); nb <- sum(x[[fac]] == b); ea <- sum(x[[fac]] == a & x[[v]] == 1); eb <- sum(x[[fac]] == b & x[[v]] == 1)
      r <- if (ea == 0 || eb == 0) c("niet schatbaar", "-") else lincomb(m, V, w, df)
      res[[length(res) + 1]] <- data.table(Vergelijking = paste(a, "vs", b), `A: events/n` = sprintf("%d/%d", ea, na), `B: events/n` = sprintf("%d/%d", eb, nb),
                                           Analyse = k$lab, `OR (95% BI)` = r[1], p = r[2]) } }
  out <- rbindlist(res); if (!nrow(out)) return(NULL)
  w <- dcast(out, Vergelijking + `A: events/n` + `B: events/n` ~ Analyse, value.var = c("OR (95% BI)", "p"))
  ord <- c("Naief", "CR2", "Centrum vast", "Centrum vast + CR2 (HOOFD)")
  cols <- c("Vergelijking", "A: events/n", "B: events/n", unlist(lapply(ord, function(o) paste0(c("OR (95% BI)_", "p_"), o))))
  w[, intersect(cols, names(w)), with = FALSE] }

# ---- B. standardised curves -------------------------------------------------------------------------
std_curve <- function(m, V, x, grid, setx) {
  b <- coef(m); ok <- names(b)[!is.na(b)]; b <- b[ok]
  rbindlist(lapply(grid, function(g) { xx <- setx(copy(x), g)
    X <- model.matrix(delete.response(terms(m)), model.frame(delete.response(terms(m)), xx, xlev = m$xlevels))[, ok, drop = FALSE]
    pr <- as.numeric(plogis(X %*% b)); est <- mean(pr); gr <- colMeans(pr * (1 - pr) * X)
    se <- sqrt(max(as.numeric(t(gr) %*% V %*% gr), 0)) / (est * (1 - est))
    data.table(x = g, risk = 100 * est, lo = 100 * plogis(qlogis(est) - 1.96 * se), hi = 100 * plogis(qlogis(est) + 1.96 * se)) })) }
or_curve <- function(m, V, kn, grid, ref, sp) {
  b <- coef(m)[sp]; Vs <- V[sp, sp]; Sr <- rcs_basis(ref, kn)[1, ]
  rbindlist(lapply(grid, function(g) { d <- rcs_basis(g, kn)[1, ] - Sr; e <- sum(d * b); se <- sqrt(max(as.numeric(t(d) %*% Vs %*% d), 0))
    data.table(x = g, OR = exp(e), lo = exp(e - 1.96 * se), hi = exp(e + 1.96 * se)) })) }
curves <- function(v, x, var, adj, grid, ref, ref2 = NULL) {
  kn <- quantile(x[[var]], c(.05, .35, .65, .95)); if (uniqueN(kn) < 4) return(NULL)
  S <- rcs_basis(x[[var]], kn); x <- cbind(copy(x), S); sp <- colnames(S)
  setx <- function(xx, g) { S2 <- rcs_basis(rep(g, nrow(xx)), kn); for (j in seq_along(sp)) set(xx, j = sp[j], value = S2[, j]); xx }
  res <- list(); pv <- list()
  m0 <- fitg(v, sp, x, FALSE); res[["Ongecorrigeerd"]] <- cbind(Analyse = "Ongecorrigeerd (naief)", std_curve(m0, vc(m0, x, FALSE), x, grid, setx))
  ref <- grid[which.min(abs(grid - ref))]; orl <- list(); orl2 <- list()
  if (!is.null(ref2)) ref2 <- grid[which.min(abs(grid - ref2))]
  pw <- function(m, V) { b <- coef(m); idx <- sp[sp %in% names(b)[!is.na(b)]]; nl <- idx[-1]
    c(tryCatch(as.numeric(pchisq(t(b[idx]) %*% solve(V[idx, idx]) %*% b[idx], length(idx), lower.tail = FALSE)), error = function(e) NA_real_),
      tryCatch(as.numeric(pchisq(t(b[nl]) %*% solve(V[nl, nl, drop = FALSE]) %*% b[nl], length(nl), lower.tail = FALSE)), error = function(e) NA_real_)) }
  V0c <- vc(m0, x, TRUE); if (!is.null(V0c)) { orl[["Ongecorrigeerd (CR2)"]] <- cbind(Analyse = "Ongecorrigeerd (CR2)", or_curve(m0, V0c, kn, grid, ref, sp)); if (!is.null(ref2)) orl2[["Ongecorrigeerd (CR2)"]] <- cbind(Analyse = "Ongecorrigeerd (CR2)", or_curve(m0, V0c, kn, grid, ref2, sp)); p0 <- pw(m0, V0c)
    pv[["Ongecorrigeerd (CR2)"]] <- data.table(Analyse = "Ongecorrigeerd (CR2)", `p verband` = fp(p0[1]), `p niet-lineair` = fp(p0[2])) }
  for (k in FOUR) { m <- fitg(v, c(sp, adj, COVS), x, k$fe); V <- vc(m, x, k$cr2); if (is.null(V)) next
    res[[k$lab]] <- cbind(Analyse = k$lab, std_curve(m, V, x, grid, setx)); orl[[k$lab]] <- cbind(Analyse = k$lab, or_curve(m, V, kn, grid, ref, sp)); if (!is.null(ref2)) orl2[[k$lab]] <- cbind(Analyse = k$lab, or_curve(m, V, kn, grid, ref2, sp))
    b <- coef(m); idx <- sp[sp %in% names(b)[!is.na(b)]]
    pa <- tryCatch(as.numeric(pchisq(t(b[idx]) %*% solve(V[idx, idx]) %*% b[idx], length(idx), lower.tail = FALSE)), error = function(e) NA_real_)
    nl <- idx[-1]; pn <- tryCatch(as.numeric(pchisq(t(b[nl]) %*% solve(V[nl, nl, drop = FALSE]) %*% b[nl], length(nl), lower.tail = FALSE)), error = function(e) NA_real_)
    pv[[k$lab]] <- data.table(Analyse = k$lab, `p verband` = fp(pa), `p niet-lineair` = fp(pn)) }
  list(curve = rbindlist(res), p = rbindlist(pv), or = rbindlist(orl), ref = ref, or2 = rbindlist(orl2), ref2 = ref2) }
# figure as Seese et al. (JTCVS 2023): OR versus reference, unadjusted and adjusted, log scale, p for association/non-linearity
plot_or <- function(OL, PL, REF, file, xlab, title) {
  if (!length(OL)) return(invisible(NULL))
  n <- length(OL); nc <- min(4, n); nr <- ceiling(n / nc)
  png(file, width = 560 * nc, height = 470 * nr, res = 110); op <- par(mfrow = c(nr, nc), mar = c(4.4, 4.6, 2.6, 1), oma = c(0, 0, 2.2, 0), family = "sans")
  for (nm in names(OL)) { d <- OL[[nm]]; a <- d[Analyse == "Centrum vast + CR2 (HOOFD)"]; u <- d[Analyse == "Ongecorrigeerd (CR2)"]; if (!nrow(a)) next
    yl <- range(c(a$lo, a$hi, u$lo, u$hi, 0.5, 2), na.rm = TRUE); yl <- c(max(yl[1], 0.1), min(yl[2], 10))
    plot(a$x, a$OR, log = "y", type = "n", ylim = yl, xlab = xlab, ylab = "Odds ratio", main = nm, cex.main = .95, las = 1, bty = "o")
    if (nrow(u)) polygon(c(u$x, rev(u$x)), c(pmax(u$lo, yl[1]), rev(pmin(u$hi, yl[2]))), col = adjustcolor("#9AA6AA", .35), border = NA)
    polygon(c(a$x, rev(a$x)), c(pmax(a$lo, yl[1]), rev(pmin(a$hi, yl[2]))), col = adjustcolor("#0A7353", .25), border = NA)
    abline(h = 1, lty = 2, col = "#1F2A2E"); if (nrow(u)) lines(u$x, u$OR, col = "#5C6B70", lwd = 2.2); lines(a$x, a$OR, col = "#0A7353", lwd = 2.6)
    p <- PL[[nm]]; pu <- p[Analyse == "Ongecorrigeerd (CR2)"]; pa <- p[Analyse == "Centrum vast + CR2 (HOOFD)"]
    if (nrow(pu) && nrow(pa)) legend("topright", bty = "n", cex = .72, legend = c(sprintf("p verband: ongecorr. %s, gecorr. %s", pu$`p verband`, pa$`p verband`),
      sprintf("p niet-lineair: ongecorr. %s, gecorr. %s", pu$`p niet-lineair`, pa$`p niet-lineair`), sprintf("referentie: %s", REF[[nm]])))
    legend("bottomleft", bty = "n", cex = .75, lwd = c(2.2, 2.6), col = c("#5C6B70", "#0A7353"), legend = c("Ongecorrigeerd", "Gecorrigeerd (centrum vast + CR2)")) }
  mtext(title, outer = TRUE, line = .6, cex = .9); par(op); dev.off(); invisible(NULL) }
plot_curves <- function(CL, file, xlab, title) {
  if (!length(CL)) return(invisible(NULL))
  n <- length(CL); nc <- min(4, n); nr <- ceiling(n / nc)
  png(file, width = 520 * nc, height = 430 * nr, res = 110); op <- par(mfrow = c(nr, nc), mar = c(4.2, 4.2, 2.6, 1), oma = c(0, 0, 2.2, 0), family = "sans")
  for (nm in names(CL)) { d <- CL[[nm]]; h <- d[Analyse == "Centrum vast + CR2 (HOOFD)"]; u <- d[Analyse == "Naief"]; z <- d[Analyse == "Ongecorrigeerd (naief)"]
    if (!nrow(h)) next
    yl <- c(0, max(c(h$hi, u$risk, z$risk), na.rm = TRUE) * 1.05)
    plot(h$x, h$risk, type = "n", ylim = yl, xlab = xlab, ylab = "Gestandaardiseerd risico (%)", main = nm, cex.main = .95, las = 1, bty = "l")
    polygon(c(h$x, rev(h$x)), c(h$lo, rev(h$hi)), col = "#CFE9DC", border = NA)
    lines(h$x, h$risk, col = "#0A7353", lwd = 2.5); lines(u$x, u$risk, col = "#5C6B70", lwd = 1.5, lty = 2); lines(z$x, z$risk, col = "#8FCDB4", lwd = 1.5, lty = 3) }
  mtext(title, outer = TRUE, line = .6, cex = .9)
  par(op); dev.off()
  invisible(NULL) }

# ---- D. mediation -------------------------------------------------------------------------------
med_once <- function(y, v, x, mediator, fe) {
  rhs <- c("arrest", COVS, if (fe) "centrum")
  if (mediator == "cadur") {
    xm <- x[arrest == 1 & !is.na(cadur)]
    mm <- lm(as.formula(paste("cadur ~ deep +", paste(rhs[-1], collapse = " + "))), xm)
    my <- suppressWarnings(glm(as.formula(paste(v, "~ deep * cadur0 +", paste(rhs, collapse = " + "))), binomial, x))
    sd_m <- sigma(mm); draws <- c(-1.5, -.5, .5, 1.5); wts <- rep(.25, 4)
    pmean <- function(a, z) { zz <- copy(z); zz[, deep := a]; predict(mm, zz) }
    Q <- function(a, astar) { z <- copy(x); mu <- pmean(astar, z); r <- numeric(nrow(z))
      for (j in seq_along(draws)) { zz <- copy(z); zz[, `:=`(deep = a, cadur0 = fifelse(arrest == 1, pmax(mu + draws[j] * sd_m, 1), 0))]
        r <- r + wts[j] * predict(my, zz, type = "response") }
      mean(r) }
  } else {
    mm <- suppressWarnings(glm(as.formula(paste(mediator, "~ deep +", paste(rhs, collapse = " + "))), binomial, x))
    my <- suppressWarnings(glm(as.formula(paste(v, "~ deep *", mediator, "+", paste(rhs, collapse = " + "))), binomial, x))
    Q <- function(a, astar) { z <- copy(x); z[, deep := astar]; pm <- predict(mm, z, type = "response")
      z1 <- copy(x); z1[, deep := a]; set(z1, j = mediator, value = 1L); z0 <- copy(z1); set(z0, j = mediator, value = 0L)
      mean(predict(my, z1, type = "response") * pm + predict(my, z0, type = "response") * (1 - pm)) } }
  y11 <- Q(1L, 1L); y10 <- Q(1L, 0L); y00 <- Q(0L, 0L)
  c(total = y11 - y00, nde = y10 - y00, nie = y11 - y10) }
mediate <- function(v, x, mediator) {
  x <- x[complete.cases(x[, c(v, "deep", "arrest", COVS, if (mediator != "cadur") mediator), with = FALSE])]
  x <- x[!(arrest == 1 & is.na(cadur0))]; x[, centrum := droplevels(centrum)]
  if (sum(x[[v]] == 1) < MIN_EV || uniqueN(x$deep) < 2) return(NULL)
  res <- list()
  for (fe in c(FALSE, TRUE)) {
    e0 <- tryCatch(med_once(NULL, v, x, mediator, fe), error = function(e) rep(NA_real_, 3)); names(e0) <- c("total", "nde", "nie")
    for (bt in c("patienten", "centra")) {
      cl <- levels(x$centrum)
      B <- t(replicate(NBOOT, { y <- if (bt == "patienten") x[sample(.N, .N, TRUE)] else { s <- sample(cl, length(cl), TRUE); rbindlist(lapply(seq_along(s), function(i) x[centrum == s[i]][, centrum := factor(paste0(s[i], "_", i))])) }
        y[, centrum := droplevels(factor(centrum))]
        tryCatch(med_once(NULL, v, y, mediator, fe), error = function(e) rep(NA_real_, 3)) }))
      ci <- function(k) sprintf("%+.1f (%+.1f tot %+.1f)", 100 * e0[k], 100 * quantile(B[, k], .025, na.rm = TRUE), 100 * quantile(B[, k], .975, na.rm = TRUE))
      res[[length(res) + 1]] <- data.table(Mediator = c(cadur = "Duur stilstand", renal = "Nierfalen", rethor = "Reinterventie bloeding")[[mediator]],
        Analyse = paste(if (fe) "Centrum vast" else "Zonder centrum", "| bootstrap", bt), n = nrow(x), Events = sum(x[[v]] == 1),
        `Totaal effect diep, %-punt (95% BI)` = ci(1), `Direct effect` = ci(2), `Indirect effect via mediator` = ci(3),
        `Aandeel gemedieerd, %` = if (!is.na(e0[1]) && abs(e0[1]) > 1e-3) sprintf("%.0f", 100 * e0[3] / e0[1]) else "-",
        `Geslaagde bootstraps` = sum(complete.cases(B))) } }
  rbindlist(res) }

# ---- run -------------------------------------------------------------------------------------------
out <- c(sprintf(if (DO_MED) "ARTIKEL 3: STRATEGIEVERGELIJKINGEN, CURVEN, DUURGROEPEN EN MEDIATIE (D1) - %s" else "ARTIKEL 3: DELIER (OPERATIES 2022-2024): STRATEGIEVERGELIJKINGEN, CURVEN EN DUURGROEPEN (D1) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "Vier analyses: Naief | CR2 | Centrum vast | Centrum vast + CR2 (HOOFD). Correctie: leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie.", "")
POPS <- list(list(lab = "ZONDER GELIJKTIJDIGE CABG/MITRALIS/TRICUSPIDALIS/PULMONALIS", iso = TRUE), list(lab = "MET GELIJKTIJDIGE CHIRURGIE (ALLE BOOGOPERATIES)", iso = FALSE))
for (pp in POPS) for (P0 in P0S) for (g in group_labels("D1")) {
  lab <- sprintf("%s | %s | %d-%d", toupper(g), pp$lab, P0, P1); tag <- paste0(if (pp$iso) "zonder" else "met", "_", P0, "_", gsub("[^A-Za-z]", "", g))
  log_msg(lab)
  xg <- d0[grp == g & year >= P0 & year <= P1 & (iso == TRUE | !pp$iso)]
  xg <- xg[complete.cases(xg[, c(COVS, "centrum"), with = FALSE])]
  out <- c(out, sprintf("######################## %s: %d patienten ########################", lab, nrow(xg)), "")
  CT <- list(); CD <- list(); PT <- list(); PD <- list(); OT <- list(); OT2 <- list(); RT2 <- list(); OD <- list(); PTl <- list(); PDl <- list(); RT <- list(); RD <- list()
  for (v in names(OUTS)) {
    xv <- odat(xg, v); if (sum(xv[[v]] == 1) < MIN_EV) { out <- c(out, sprintf("== %s: minder dan %d events ==", OUTS[[v]], MIN_EV), ""); next }
    xs <- xv[!is.na(S6) & !(arrest == 1 & is.na(cadur))]; xs[, centrum := droplevels(centrum)]
    A6 <- pairs_all(v, xs, "S6"); A5 <- pairs_all(v, xs, "S5")
    # C. Murana groups
    xa <- xv[arrest == 1 & !is.na(durgrp) & !is.na(temp_min)]; xa[, centrum := droplevels(centrum)]
    MG <- xa[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1), `Duur, mediaan [IQR]` = sprintf("%.0f [%.0f-%.0f]", median(cadur), quantile(cadur, .25), quantile(cadur, .75))), by = .(Duurgroep = durgrp)][order(Duurgroep)]
    pchi <- tryCatch(suppressWarnings(chisq.test(table(xa$durgrp, xa[[v]])))$p.value, error = function(e) NA_real_)
    MO <- if (sum(xa[[v]] == 1) >= MIN_EV) rbindlist(lapply(FOUR, function(k) { m <- fitg(v, c("durgrp", "cold2", COVS), xa, k$fe); V <- vc(m, xa, k$cr2); df <- if (k$cr2) nlevels(xa$centrum) - 1 else NULL
      data.table(Analyse = k$lab, `31-60 vs <=30 min` = paste(lincomb(m, V, c(`durgrp31-60 min` = 1), df), collapse = ", p="), `>60 vs <=30 min` = paste(lincomb(m, V, c(`durgrp>60 min` = 1), df), collapse = ", p=")) })) else NULL
    # B. curves
    xt <- xv[!is.na(temp_min) & !is.na(arrest)]; xt[, centrum := droplevels(centrum)]
    gt <- seq(ceiling(quantile(xt$temp_min, .025)), floor(quantile(xt$temp_min, .975)), 1)
    ct <- if (length(gt) > 2) curves(v, xt, "temp_min", "arrest", gt, 20, 24) else NULL
    xd <- xv[arrest == 1 & !is.na(cadur) & !is.na(temp_min)]; xd[, centrum := droplevels(centrum)]
    gd <- seq(ceiling(quantile(xd$cadur, .05)), floor(quantile(xd$cadur, .95)), 1)
    cd <- if (sum(xd[[v]] == 1) >= MIN_EV && length(gd) > 2) curves(v, xd, "cadur", "cold2", gd, 30) else NULL
    if (!is.null(ct) && nrow(ct$or2)) { OT2[[OUTS[[v]]]] <- ct$or2; RT2[[OUTS[[v]]]] <- paste0(ct$ref2, " C"); write_out(cbind(Uitkomst = OUTS[[v]], ct$or2), SUB, paste0("or_temperatuur_ref", ct$ref2, "_", v, "_", tag)) }
    if (!is.null(ct)) { OT[[OUTS[[v]]]] <- ct$or; PTl[[OUTS[[v]]]] <- ct$p; RT[[OUTS[[v]]]] <- paste0(ct$ref, " C"); write_out(cbind(Uitkomst = OUTS[[v]], ct$or), SUB, paste0("or_temperatuur_", v, "_", tag)); CT[[OUTS[[v]]]] <- ct$curve; PT[[OUTS[[v]]]] <- cbind(Uitkomst = OUTS[[v]], ct$p); write_out(cbind(Uitkomst = OUTS[[v]], ct$curve), SUB, paste0("curve_temperatuur_", v, "_", tag)) }
    if (!is.null(cd)) { OD[[OUTS[[v]]]] <- cd$or; PDl[[OUTS[[v]]]] <- cd$p; RD[[OUTS[[v]]]] <- paste0(cd$ref, " min"); write_out(cbind(Uitkomst = OUTS[[v]], cd$or), SUB, paste0("or_duur_", v, "_", tag)); CD[[OUTS[[v]]]] <- cd$curve; PD[[OUTS[[v]]]] <- cbind(Uitkomst = OUTS[[v]], cd$p); write_out(cbind(Uitkomst = OUTS[[v]], cd$curve), SUB, paste0("curve_duur_", v, "_", tag)) }
    if (!is.null(A6)) write_out(cbind(Uitkomst = OUTS[[v]], A6), SUB, paste0("paren_S6_", v, "_", tag))
    if (!is.null(A5)) write_out(cbind(Uitkomst = OUTS[[v]], A5), SUB, paste0("paren_S5_", v, "_", tag))
    ORD <- c("x", "Ongecorrigeerd (naief)", "Ongecorrigeerd (CR2)", "Naief", "CR2", "Centrum vast", "Centrum vast + CR2 (HOOFD)")
    shortc <- function(c) { if (is.null(c)) return(NULL); w <- dcast(c[, .(Analyse, x, v = sprintf("%.1f (%.1f-%.1f)", risk, lo, hi))], x ~ Analyse, value.var = "v"); w[, intersect(ORD, names(w)), with = FALSE] }
    ctw <- shortc(ct$curve); cdw <- shortc(cd$curve); if (!is.null(cdw)) cdw <- cdw[x %% 5 == 0]
    shorto <- function(c) { if (is.null(c)) return(NULL); { w <- dcast(c[, .(Analyse, x, v = sprintf("%.2f (%.2f-%.2f)", OR, lo, hi))], x ~ Analyse, value.var = "v"); w[, intersect(ORD, names(w)), with = FALSE] } }
    otw2 <- if (!is.null(ct) && nrow(ct$or2)) shorto(ct$or2) else NULL; otw <- shorto(ct$or); odw <- shorto(cd$or); if (!is.null(odw)) odw <- odw[x %% 5 == 0]
    out <- c(out, sprintf("==== %s: %d patienten, %d events ====", OUTS[[v]], nrow(xv), sum(xv[[v]] == 1)), "",
      "A1. ALLE PAARSGEWIJZE VERGELIJKINGEN, S6 (stilstand ja/nee x temperatuurcategorie)", if (is.null(A6)) "-" else pr(A6), "",
      "A2. ALLE PAARSGEWIJZE VERGELIJKINGEN, S5 (geen stilstand <=20 C en >20 C samengenomen)", if (is.null(A5)) "-" else pr(A5), "",
      "B1. GESTANDAARDISEERD RISICO % PER GRAAD NADIRTEMPERATUUR (alle patienten; + stilstand ja/nee)", if (is.null(ctw)) "-" else pr(ctw),
      if (!is.null(ct)) pr(ct$p) else "", "",
      sprintf("B1b. ODDS RATIO PER GRAAD TEN OPZICHTE VAN %s C (HOOFDFIGUUR; spline, opzet als Seese et al. 2023)", if (is.null(ct)) "-" else ct$ref), if (is.null(otw)) "-" else pr(otw), "",
      sprintf("B1c. ODDS RATIO PER GRAAD TEN OPZICHTE VAN %s C (referentie als Seese et al. 2023; supplement)", if (is.null(ct) || is.null(ct$ref2)) "-" else ct$ref2), if (is.null(otw2)) "-" else pr(otw2), "",
      "B2. GESTANDAARDISEERD RISICO % PER MINUUT STILSTAND (elke 5 min getoond; elke minuut in CSV; + nadirtemperatuur)", if (is.null(cdw)) "-" else pr(cdw),
      if (!is.null(cd)) pr(cd$p) else "", "",
      sprintf("B2b. ODDS RATIO PER MINUUT TEN OPZICHTE VAN %s MIN (elke 5 min getoond)", if (is.null(cd)) "-" else cd$ref), if (is.null(odw)) "-" else pr(odw), "",
      "C. DUURGROEPEN (Murana et al. 2025), patienten met stilstand", pr(MG), sprintf("p (chi2) = %s", fp(pchi)), if (is.null(MO)) "-" else pr(MO), "")
  }
  plot_curves(CT, file.path(out_dir(SUB), paste0("figuur_temperatuur_", tag, ".png")), "Nadirtemperatuur (C)", lab)
  plot_curves(CD, file.path(out_dir(SUB), paste0("figuur_duur_", tag, ".png")), "Duur circulatiestilstand (min)", lab)
  plot_or(OT, PTl, RT, file.path(out_dir(SUB), paste0("figuur_OR_temperatuur_ref20_", tag, ".png")), "Nadirtemperatuur (C)", lab)
  plot_or(OT2, PTl, RT2, file.path(out_dir(SUB), paste0("figuur_OR_temperatuur_ref24_", tag, ".png")), "Nadirtemperatuur (C)", lab)
  plot_or(OD, PDl, RD, file.path(out_dir(SUB), paste0("figuur_OR_duur_", tag, ".png")), "Duur circulatiestilstand (min)", lab)
  # D. mediation (main period only for time; both concomitant settings)
  if (DO_MED && P0 == P0S[1]) {
    MD <- list()
    for (v in intersect(c("dzh", "d30", "d1y"), names(OUTS))) for (md in intersect(c("cadur", "renal", "rethor"), c("cadur", names(xg)))) {
      r <- tryCatch(mediate(v, odat(xg, v)[!is.na(deep) & !is.na(arrest)], md), error = function(e) NULL)
      if (!is.null(r)) MD[[length(MD) + 1]] <- cbind(Uitkomst = OUTS[[v]], r) }
    MD <- rbindlist(MD); if (nrow(MD)) write_out(MD, SUB, paste0("mediatie_", tag))
    out <- c(out, "D. MEDIATIE: DIEPE HYPOTHERMIE -> MEDIATOR -> STERFTE (g-computatie, risicoverschil in %-punt; bootstrap patienten of centra)", if (nrow(MD)) pr(MD) else "-", "")
  }
}
out <- c(out, sprintf("Figuren (PNG) en alle curven per graad/minuut (CSV) in: %s", normalizePath(out_dir(SUB))),
         if (DO_MED) sprintf("Bootstraps mediatie: %d. Eenjaarssterfte t/m operatiejaar %d. Complete case.", NBOOT, D1Y_LAST) else "Delier: operaties 2022-2024 met geregistreerde waarde (handboek v22.2.0, vanaf juli 2022). Geen mediatie. Complete case.")
f_out <- file.path(out_dir(SUB), if (DO_MED) "overzicht_artikel3_mediatie_curven.txt" else "overzicht_artikel3_delier.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out, title = basename(f_out)), silent = TRUE)

options(a3.delier = NULL)
# ---- STEP 2: check summary -----------------------------------------------------------------
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table)); options(width = 250)
MAIN <- "Centrum vast + CR2 (HOOFD)"; UNADJ <- "Ongecorrigeerd (CR2)"; CV <- "Centrum vast"
RUNS <- list(list(sub = "paper3_mediation_curves", ov = "overzicht_artikel3_mediatie_curven.txt", out = "samenvatting_artikel3_curven.txt"),
             list(sub = "paper3_delier", ov = "overzicht_artikel3_delier.txt", out = "samenvatting_artikel3_delier.txt"))
esc <- function(s) gsub("([][(){}.+*?^$|\\\\])", "\\\\\\1", s)
pnum <- function(p) suppressWarnings(ifelse(p == "<.001", 0.0005, as.numeric(p)))
abbr <- function(s) {
  r <- c("Geen stilstand, diep \\(<=20 C\\)" = "GS diep", "Geen stilstand, matig \\(20.1-28 C\\)" = "GS matig",
         "Geen stilstand, mild \\(>28 C\\)" = "GS mild", "Geen stilstand, <=20 C" = "GS <=20", "Geen stilstand, >20 C" = "GS >20",
         "Stilstand, diep \\(<=20 C\\)" = "S diep", "Stilstand, matig \\(20.1-28 C\\)" = "S matig", "Stilstand, mild \\(>28 C\\)" = "S mild")
  for (k in names(r)) s <- gsub(k, r[[k]], s); s }
FIXED <- c("Stilstand, diep (<=20 C) vs Geen stilstand, >20 C", "Stilstand, diep (<=20 C) vs Stilstand, mild (>28 C)")
f2 <- function(v) sprintf("%.2f", as.numeric(v)); f1 <- function(v) sprintf("%.1f", as.numeric(v))

summarise_run <- function(R) {
  # Delirium (few events per centre): MAIN = centre fixed effect (model-based SE); CR2 shown alongside.
  dl <- identical(R$sub, "paper3_delier")
  MAIN <- if (dl) "Centrum vast" else MAIN; ALT <- if (dl) "Centrum vast + CR2 (HOOFD)" else CV
  ML <- if (dl) "HOOFD (centrum vast)" else "HOOFD"; AL <- if (dl) "CR2" else "CV"
  D <- res_path(R$sub); f_in <- file.path(D, R$ov)
  if (!file.exists(f_in)) return(NULL)
  L <- readLines(f_in, warn = FALSE)
  rd <- function(f) { f <- file.path(D, paste0(f, ".csv")); if (file.exists(f)) fread(f, colClasses = "character") else NULL }
  csvmap <- function(prefix, tag) {     # outcome label -> file stem
    fs <- sub("\\.csv$", "", list.files(D, pattern = paste0("^", prefix, "_.+_", tag, "\\.csv$")))
    if (prefix == "or_temperatuur") fs <- fs[!grepl("^or_temperatuur_ref", fs)]
    if (!length(fs)) return(character())
    setNames(fs, vapply(fs, function(f) rd(f)$Uitkomst[1], ""))
  }
  # values of the MAIN column at given x; 'excl' lists every x whose printed CI excludes 1
  pick <- function(stem, pts, col, digits) {
    x <- rd(stem); if (is.null(x)) return("niet beschikbaar"); x <- x[Analyse == MAIN]; xs <- as.numeric(x$x)
    pts <- unique(c(min(xs), pts[pts > min(xs) & pts < max(xs)], max(xs)))
    paste(vapply(pts, function(p) { r <- x[xs == p]; if (!nrow(r)) return(sprintf("%g: -", p))
      sprintf("%g: %s (%s-%s)", p, digits(r[[col]]), digits(r$lo), digits(r$hi)) }, ""), collapse = "; ")
  }
  excl <- function(stem) {
    x <- rd(stem); if (is.null(x)) return("-"); x <- x[Analyse == MAIN]
    lo <- round(as.numeric(x$lo), 2); hi <- round(as.numeric(x$hi), 2)
    k <- which(lo > 1 | hi < 1); if (!length(k)) return("geen")
    xs <- as.numeric(x$x); run <- cumsum(c(1, diff(k) != 1 | diff(xs[k]) > 1))   # consecutive x -> one range
    paste(vapply(split(k, run), function(r) { a <- r[1]; z <- r[length(r)]
      v <- function(i) sprintf("%s (%s-%s)", f2(x$OR[i]), f2(x$lo[i]), f2(x$hi[i]))
      if (a == z) sprintf("%s: %s", x$x[a], v(a)) else sprintf("%s-%s: %s ... %s", x$x[a], x$x[z], v(a), v(z)) }, ""), collapse = "; ")
  }
  ptab <- function(seg, a, b) {         # p rows of the p-table between section titles a and b
    i <- grep(a, seg); if (!length(i)) return("niet beschikbaar"); j <- grep(b, seg); j <- j[j > i[1]]
    s <- seg[i[1]:(if (length(j)) j[1] - 1 else length(seg))]
    g <- function(lab) { k <- grep(paste0("^ ", esc(lab), " "), s); if (!length(k)) return("- / -")
      v <- strsplit(trimws(sub(paste0("^ ", esc(lab)), "", s[k[1]])), "\\s+")[[1]]; paste(v[1], "/", v[2]) }
    sprintf("ongecorrigeerd %s | %s %s | %s %s", g(UNADJ), ML, g(MAIN), AL, g(ALT))
  }
  pairs <- function(stem, nm) {
    P <- rd(stem); if (is.null(P)) return(character())
    pm <- pnum(P[[paste0("p_", MAIN)]]); pc <- pnum(P[[paste0("p_", ALT)]])
    k <- which((!is.na(pm) & pm < 0.10) | P$Vergelijking %in% FIXED | (!is.na(pc) & pc < 0.05))
    if (!length(k)) return(sprintf("   %s: geen paar met p<0.10", nm))
    c(sprintf("   %s (%s OR, p; %s p):", nm, ML, AL),
      sprintf("     %s%s  %s vs %s  %s, p=%s; %s p=%s", ifelse(P$Vergelijking[k] %in% FIXED, "* ", "  "), abbr(P$Vergelijking[k]),
              P$`A: events/n`[k], P$`B: events/n`[k], P[[paste0("OR (95% BI)_", MAIN)]][k], P[[paste0("p_", MAIN)]][k], AL,
              paste0(P[[paste0("p_", ALT)]][k], ifelse(!is.na(pc[k]) & pc[k] < 0.05 & (is.na(pm[k]) | pm[k] >= 0.05), paste0(" [", AL, "]"), ""))))
  }
  out <- c(sprintf("ARTIKEL 3: CONTROLE-SAMENVATTING (%s) - %s", R$sub, format(Sys.time(), "%Y-%m-%d %H:%M")),
           if (dl) "HOOFD = centrum vast (modelgebaseerde SE; CR2 onbetrouwbaar bij weinig events per centrum); CR2 = centrum vast + CR2 ter vergelijking. [CR2] = alleen CR2 p<0.05." else "HOOFD = centrum vast + CR2. [CV] = alleen centrum vast p<0.05.",
           "S = stilstand, GS = geen stilstand; diep <=20, matig 20.1-28, mild >28 C. * = vaste rij.",
           "Risico in %; OR (95% BI). 'BI sluit 1 uit' volgens de afgeronde grenzen.", "")
  H <- grep("^#{10,} ", L); E <- grep("^==== ", L)
  for (h in seq_along(H)) {
    hl <- trimws(gsub("#", "", L[H[h]]))
    tag <- paste0(if (grepl("ZONDER", hl)) "zonder" else "met", "_", sub(".*\\| (\\d{4})-.*", "\\1", hl), "_",
                  if (grepl("^NON-ACUTE", hl)) "Nonacute" else "Acute")
    out <- c(out, paste0("######## ", hl, " ########"))
    hend <- if (h < length(H)) H[h + 1] - 1 else length(L)
    MT <- csvmap("or_temperatuur", tag); MT2 <- csvmap("or_temperatuur_ref24", tag); MD <- csvmap("or_duur", tag)
    CT <- csvmap("curve_temperatuur", tag); CD <- csvmap("curve_duur", tag); M6 <- csvmap("paren_S6", tag); M5 <- csvmap("paren_S5", tag)
    for (e in E[E > H[h] & E <= hend]) {
      ol <- sub("^==== (.*) ====$", "\\1", L[e]); lab <- sub(":.*", "", ol)
      nxt <- c(E[E > e], grep("^D\\. MEDIATIE", L), H[H > e], length(L) + 1); seg <- L[e:(min(nxt) - 1)]
      out <- c(out, paste0("== ", ol))
      if (grepl("minder dan", ol)) next
      g <- function(m) if (lab %in% names(m)) m[[lab]] else ""
      out <- c(out, pairs(g(M6), "A1 S6"), pairs(g(M5), "A2 S5"),
        paste0("   B1 p (verband / niet-lineair): ", ptab(seg, "^B1\\. ", "^B1b\\. ")),
        paste0("   B1 risico: ", pick(g(CT), c(20, 24, 28), "risk", f1)),
        paste0("   B1b OR vs 20 C: ", pick(g(MT), c(24, 28), "OR", f2), " | BI sluit 1 uit: ", excl(g(MT))),
        paste0("   B1c OR vs 24 C: ", pick(g(MT2), numeric(), "OR", f2), " | BI sluit 1 uit: ", excl(g(MT2))),
        paste0("   B2 p (verband / niet-lineair): ", ptab(seg, "^B2\\. ", "^B2b\\. ")),
        paste0("   B2 risico: ", pick(g(CD), c(30, 60, 90), "risk", f1)),
        paste0("   B2b OR vs 30 min: ", pick(g(MD), c(45, 60, 90), "OR", f2), " | BI sluit 1 uit: ", excl(g(MD))))
      ci <- grep("^C\\. DUURGROEPEN", seg)
      if (length(ci)) { cs <- seg[ci:length(seg)]
        grp <- trimws(grep("^ (<=30|31-60|>60) min", cs, value = TRUE))
        out <- c(out, paste0("   C: ", paste(gsub("\\s+", " ", grp), collapse = " | "), " | ", grep("^p \\(chi2\\)", cs, value = TRUE)[1]),
                 paste0("   C ", ML, " (31-60 en >60 vs <=30): ", gsub("\\s{2,}", " ", trimws(sub(paste0("^ ", esc(MAIN)), "", grep(paste0("^ ", esc(MAIN)), cs, value = TRUE)[1])))))
      }
    }
    m <- rd(paste0("mediatie_", tag))
    if (!is.null(m) && nrow(m)) out <- c(out, "== D. MEDIATIE (alle rijen; risicoverschil diep vs warmer, %-punt)",
                                         capture.output(print(m, nrows = 1000, row.names = FALSE, justify = "left")))
    out <- c(out, "")
  }
  f_out <- file.path(D, R$out); writeLines(out, f_out)
  cat(out, sep = "\n"); cat("\nKLAAR. Samenvatting:", normalizePath(f_out), "\n\n")
  if (interactive()) try(file.show(f_out, title = R$out), silent = TRUE)
  invisible(f_out)
}
done <- Filter(Negate(is.null), suppressWarnings(lapply(RUNS, summarise_run)))
if (!length(done)) stop("Geen uitvoer gevonden: eerst artikel3_mediatie_curven.R en/of artikel3_delier_samenvatting.R draaien.")
