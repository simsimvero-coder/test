# =============================================================================
# artikel3a_ref18.R  (standalone, ONE file; run after run_all.R)   Paper 3a (non-acute, D1). EXPLORATORY.
# Question: is each warmer nadir temperature better than 18 C, and up to which temperature does further warming help?
# Patients with circulatory arrest. Populations: isolated arch (no concomitant CABG/valve) and all arch operations;
# periods 2013-2024 (main) and 2018-2024 (sensitivity).
#  A  Restricted cubic spline (4 knots, 5/35/65/95th pct): OR for every degree 19-29 C versus 18 C.
#  B  Same spline: OR for every degree versus the previous degree (19 vs 18, 20 vs 19, ..., 29 vs 28).
#     A and B: contrasts from the full covariance matrix; CR2 with contrast-specific Satterthwaite df
#     (clubSandwich::linear_contrast) and simultaneous 95% CI over each series (max-t, multivariate t; Bonferroni if
#     package mvtnorm is not installed).
#  C  Temperature bands versus <=18 C.
#  D  Interaction deep hypothermia (<=20 C) x concomitant surgery, all arch operations (arrest patients deep vs moderate,
#     and all patients adjusted for arrest yes/no).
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
SUB <- "paper3a_ref18"; options(width = 250); MIN_EV <- 10; set.seed(CONFIG$seed)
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
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen", stroke_def = "Beroerte met restverschijnselen")
if ("vent24" %in% names(d0)) OUTS <- c(OUTS, vent24 = "Beademing >24 uur")
if ("rethor" %in% names(d0)) OUTS <- c(OUTS, rethor = "Reinterventie bloeding/tamponade")
COVS <- c("age10", "female", "logit_es2", "redo")
D1Y_LAST <- CONFIG$d1y_last_year; P1 <- max(CONFIG$study_years); P0S <- c(min(CONFIG$study_years), 2018L)
GRID <- 18:29; BR <- c(-Inf, 18, 20, 22, 24, 26, 28, Inf); LB <- c("<=18", "18.1-20", "20.1-22", "22.1-24", "24.1-26", "26.1-28", ">28")
FOUR <- list(list(lab = "Naief", fe = FALSE, cr2 = FALSE), list(lab = "Zonder centrum, CR2", fe = FALSE, cr2 = TRUE),
             list(lab = "Centrum vast", fe = TRUE, cr2 = FALSE), list(lab = "Centrum vast + CR2 (HOOFD)", fe = TRUE, cr2 = TRUE))
SHOW <- c("Zonder centrum, CR2", "Centrum vast + CR2 (HOOFD)")
VARS <- list(list(yr = FALSE, dur = FALSE, lab = "zonder jaar, zonder duur"), list(yr = TRUE, dur = FALSE, lab = "met jaar, zonder duur"),
             list(yr = FALSE, dur = TRUE, lab = "zonder jaar, met duur"), list(yr = TRUE, dur = TRUE, lab = "met jaar, met duur"))

# ---- helpers --------------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fci <- function(e, lo, hi) ifelse(is.na(e) | !is.finite(lo) | !is.finite(hi) | abs(e) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf("%.2f (%.2f-%.2f)", exp(e), exp(lo), exp(hi)))
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
fitg <- function(y, terms, x, fe) suppressWarnings(glm(as.formula(paste(y, "~", paste(c(terms, if (fe) "centrum"), collapse = " + "))), binomial, x))
vc <- function(m, x, cr2) { b <- coef(m); ok <- names(b)[!is.na(b)]
  V <- if (cr2) tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) NULL) else vcov(m)
  if (is.null(V)) NULL else V[ok, ok, drop = FALSE] }
waldp <- function(m, V, idx) { b <- coef(m); idx <- idx[idx %in% names(b)[!is.na(b)]]; if (!length(idx)) return(NA_real_)
  tryCatch(as.numeric(pchisq(t(b[idx]) %*% solve(V[idx, idx, drop = FALSE]) %*% b[idx], length(idx), lower.tail = FALSE)), error = function(e) NA_real_) }
odat <- function(x, v) { x <- x[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]; x[, centrum := droplevels(centrum)]; x }
rcs_basis <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0("sp", seq_len(ncol(m))); m }
# set of linear contrasts (rows of W, columns named by coefficient): estimate, pointwise CI and p (CR2: Satterthwaite df per
# contrast; otherwise normal), simultaneous CI over the set (max-t / max-z; Bonferroni without mvtnorm)
contrasts <- function(m, x, V, W, cr2) {
  b <- coef(m); ok <- names(b)[!is.na(b)]
  if (any(abs(W[, setdiff(colnames(W), ok), drop = FALSE]) > 0)) return(NULL)
  C <- matrix(0, nrow(W), length(ok), dimnames = list(rownames(W), ok)); C[, intersect(colnames(W), ok)] <- W[, intersect(colnames(W), ok)]
  e <- as.numeric(C %*% b[ok]); S <- C %*% V %*% t(C); se <- sqrt(pmax(diag(S), 0)); df <- rep(Inf, nrow(C)); how <- "normaal"
  if (cr2) { Cf <- matrix(0, nrow(C), length(b), dimnames = list(rownames(C), names(b))); Cf[, ok] <- C
    lc <- tryCatch(clubSandwich::linear_contrast(m, vcov = "CR2", cluster = x$centrum, contrasts = Cf, test = "Satterthwaite"), error = function(e) NULL)
    if (is.null(lc)) lc <- tryCatch(clubSandwich::linear_contrast(m, vcov = "CR2", cluster = x$centrum, contrasts = C, test = "Satterthwaite"), error = function(e) NULL)
    if (!is.null(lc) && "df" %in% names(lc)) { df <- as.numeric(lc$df); how <- "Satterthwaite" } else { df <- rep(uniqueN(x$centrum) - 1, nrow(C)); how <- "centra - 1" } }
  df[!is.finite(df) | df < 1] <- ifelse(cr2, 1, Inf)
  q <- qt(.975, df); p <- 2 * pt(-abs(e / se), df)
  k <- nrow(C); dmin <- min(df); qs <- NA_real_
  R <- tryCatch(cov2cor(S), error = function(e) NULL)
  if (k == 1) qs <- q[1] else if (HAS_MVT && !is.null(R)) qs <- tryCatch(if (is.finite(dmin)) mvtnorm::qmvt(.95, tail = "both.tails", corr = R, df = floor(dmin))$quantile
                                                                           else mvtnorm::qmvnorm(.95, tail = "both.tails", corr = R)$quantile, error = function(e) NA_real_)
  sim <- if (k == 1) "-" else if (HAS_MVT && is.finite(qs)) "max-t" else "Bonferroni"
  if (!is.finite(qs)) qs <- if (is.finite(dmin)) qt(1 - .025 / k, dmin) else qnorm(1 - .025 / k)
  data.table(Contrast = rownames(C), est = e, se = se, df = df, `OR (95% BI)` = fci(e, e - q * se, e + q * se),
             `Simultaan 95% BI` = fci(e, e - qs * se, e + qs * se), p = fp(p), dfmethode = how, simmethode = sim) }
coef_one <- function(m, x, V, term, cr2) { W <- matrix(1, 1, 1, dimnames = list(term, term)); contrasts(m, x, V, W, cr2) }
nev <- function(x, v) sprintf("%d patienten, %d events, %d centra", nrow(x), sum(x[[v]] == 1), uniqueN(x$centrum))

# A + B: spline contrasts
spline_block <- function(v, x, yr, dur) {
  kn <- as.numeric(quantile(x$temp_min, c(.05, .35, .65, .95))); if (uniqueN(kn) < 4) return(NULL)
  S <- rcs_basis(x$temp_min, kn); sp <- colnames(S); xx <- cbind(copy(x), S); terms <- c(sp, if (dur) "ca10", COVS, if (yr) "year")
  B <- sapply(GRID, function(g) rcs_basis(g, kn)[1, ]); colnames(B) <- GRID          # columns: degrees
  WA <- t(B[, -1, drop = FALSE] - B[, 1]); rownames(WA) <- paste0(GRID[-1], " vs 18")
  WB <- t(B[, -1, drop = FALSE] - B[, -ncol(B), drop = FALSE]); rownames(WB) <- paste0(GRID[-1], " vs ", GRID[-length(GRID)])
  colnames(WA) <- colnames(WB) <- sp
  RA <- list(); RB <- list(); P <- list()
  for (k in FOUR) { m <- fitg(v, terms, xx, k$fe); V <- vc(m, xx, k$cr2); if (is.null(V)) next
    P[[k$lab]] <- data.table(Model = k$lab, `p verband` = fp(waldp(m, V, sp)), `p niet-lineair` = fp(waldp(m, V, sp[-1])))
    a <- contrasts(m, xx, V, WA, k$cr2); b <- contrasts(m, xx, V, WB, k$cr2)
    if (!is.null(a)) RA[[k$lab]] <- cbind(Model = k$lab, a); if (!is.null(b)) RB[[k$lab]] <- cbind(Model = k$lab, b) }
  list(p = rbindlist(P), A = rbindlist(RA), B = rbindlist(RB), n = sprintf("%s; knopen %s C", nev(xx, v), paste(sprintf("%.1f", kn), collapse = "/"))) }
# compact view: two cluster-robust models side by side
side <- function(R) { if (is.null(R) || !nrow(R)) return(NULL); out <- unique(R[, .(Contrast)])
  for (l in SHOW) { y <- R[Model == l, .(Contrast, a = `OR (95% BI)`, s = `Simultaan 95% BI`, d = sprintf("%.1f", df), p)]
    if (!nrow(y)) next; setnames(y, c("a", "s", "d", "p"), paste0(c("", "", "", ""), c(l, "simultaan", "df", "p"))); out <- merge(out, y, by = "Contrast", all.x = TRUE, sort = FALSE) }
  out[order(as.numeric(sub(" vs.*", "", Contrast)))] }

# C: temperature bands versus <=18 C
band_block <- function(v, x, yr, dur) {
  x <- copy(x); x[, band := factor(cut(temp_min, BR, LB, right = TRUE), LB)]; x[, band := droplevels(band)]
  if (levels(x$band)[1] != "<=18") return(NULL)
  cnt <- x[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1), Centra = uniqueN(centrum)), by = .(Temperatuurgroep = band)][order(Temperatuurgroep)]
  terms <- c("band", if (dur) "ca10", COVS, if (yr) "year"); lv <- levels(x$band)[-1]
  R <- rbindlist(lapply(FOUR, function(k) { m <- fitg(v, terms, x, k$fe); V <- vc(m, x, k$cr2); if (is.null(V)) return(NULL)
    W <- diag(length(lv)); dimnames(W) <- list(paste0(lv, " vs <=18"), paste0("band", lv)); r <- contrasts(m, x, V, W, k$cr2)
    if (is.null(r)) NULL else cbind(Model = k$lab, r) }))
  list(cnt = cnt, R = R) }

# D: interaction deep hypothermia x concomitant surgery (all arch operations)
inter_block <- function(v, x, yr, extra) {
  terms <- c("deep", "conc", "deep:conc", extra, COVS, if (yr) "year")
  W <- rbind(`Interactie (ratio van OR's)` = c(deep = 0, `deep:conc` = 1), `OR diep, geisoleerd` = c(deep = 1, `deep:conc` = 0), `OR diep, met gelijktijdige chirurgie` = c(deep = 1, `deep:conc` = 1))
  rbindlist(lapply(FOUR, function(k) { m <- fitg(v, terms, x, k$fe); V <- vc(m, x, k$cr2); if (is.null(V)) return(NULL)
    r <- contrasts(m, x, V, W, k$cr2); if (is.null(r)) NULL else cbind(Model = k$lab, r[, .(Contrast, `OR (95% BI)`, df = sprintf("%.1f", df), p)]) })) }

# ---- run -------------------------------------------------------------------------------------------
out <- c(sprintf("ARTIKEL 3a (EXPLORATIEF): NADIRTEMPERATUUR TEN OPZICHTE VAN 18 C EN VAN GRAAD TOT GRAAD - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "Patienten met circulatiestilstand, non-acuut (D1). Correctie: leeftijd, geslacht, EuroSCORE II (logit), eerdere hartchirurgie; varianten met/zonder centrum, operatiejaar (lineair) en duur stilstand.",
  sprintf("Spline: 4 knopen (5/35/65/95e percentiel). CR2: Satterthwaite-vrijheidsgraden per contrast. Simultaan 95%% BI over de reeks: %s.", if (HAS_MVT) "max-t (multivariate t)" else "Bonferroni (pakket mvtnorm niet aanwezig)"),
  "Tekst: de twee cluster-robuuste modellen (zonder centrum, CR2 | centrum vast + CR2 = HOOFD). CSV: ook naief en centrum vast zonder CR2. Complete case.", "")
POPS <- list(list(lab = "GEISOLEERDE BOOGCHIRURGIE (ZONDER GELIJKTIJDIGE CABG/KLEPCHIRURGIE)", tag = "geisoleerd", iso = TRUE),
             list(lab = "ALLE BOOGOPERATIES (MET EN ZONDER GELIJKTIJDIGE CHIRURGIE)", tag = "alleboog", iso = FALSE))
for (pp in POPS) for (P0 in P0S) {
  lab <- sprintf("%s | %d-%d", pp$lab, P0, P1); tag <- paste0(pp$tag, "_", P0); log_msg(lab)
  xall <- d0[year >= P0 & year <= P1 & (conc == 0L | !pp$iso)]
  xg <- xall[complete.cases(xall[, c(COVS, "centrum", "temp_min", "arrest", "year"), with = FALSE])]
  out <- c(out, sprintf("######################## %s: %d patienten; %d met covariaten, temperatuur en stilstand ja/nee bekend; %d met stilstand ########################",
                        lab, nrow(xall), nrow(xg), sum(xg$arrest == 1)), "")
  for (v in names(OUTS)) {
    xv <- odat(xg, v); xa <- xv[arrest == 1]; xa[, centrum := droplevels(centrum)]; xd <- xa[!is.na(ca10)]; xd[, centrum := droplevels(centrum)]
    out <- c(out, sprintf("==== %s ====", OUTS[[v]]), "")
    for (mv in VARS) {
      x <- if (mv$dur) xd else xa; sfx <- paste0(v, "_", if (mv$yr) "metjaar" else "zonderjaar", "_", if (mv$dur) "metduur" else "zonderduur", "_", tag)
      if (sum(x[[v]] == 1) < MIN_EV) { out <- c(out, sprintf("-- %s: minder dan %d events --", mv$lab, MIN_EV), ""); next }
      SB <- tryCatch(spline_block(v, x, mv$yr, mv$dur), error = function(e) NULL)
      if (!is.null(SB)) {
        write_out(cbind(Uitkomst = OUTS[[v]], Reeks = "A: versus 18 C", SB$A), SUB, paste0("A_vs18_", sfx)); write_out(cbind(Uitkomst = OUTS[[v]], Reeks = "B: versus vorige graad", SB$B), SUB, paste0("B_vorige_", sfx))
        out <- c(out, sprintf("-- %s (%s) --", toupper(mv$lab), SB$n), "Spline: p voor verband en niet-lineariteit", pr(SB$p), "",
                 "A. ELKE GRAAD VERSUS 18 C", pr(side(SB$A)), "", "B. ELKE GRAAD VERSUS DE VORIGE GRAAD", pr(side(SB$B)), "") }
      BB <- tryCatch(band_block(v, x, mv$yr, mv$dur), error = function(e) NULL)
      if (!is.null(BB) && nrow(BB$R)) { write_out(cbind(Uitkomst = OUTS[[v]], BB$R), SUB, paste0("C_groepen_", sfx))
        out <- c(out, "C. TEMPERATUURGROEPEN VERSUS <=18 C", pr(BB$cnt), pr(side(BB$R)), "") }
    }
    if (!pp$iso) {   # D. interaction with concomitant surgery (all arch operations only)
      xdm <- xa[temp_min <= 28]; xdm[, centrum := droplevels(centrum)]
      if (sum(xdm[[v]] == 1) >= MIN_EV && uniqueN(xdm$deep) == 2 && uniqueN(xdm$conc) == 2) {
        tb <- xdm[, .(n = .N, Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1)), by = .(Gelijktijdig = fifelse(conc == 1, "ja", "nee"), Diep = fifelse(deep == 1, "<=20 C", "20.1-28 C"))][order(Gelijktijdig, Diep)]
        out <- c(out, sprintf("D. INTERACTIE DIEPE HYPOTHERMIE x GELIJKTIJDIGE CHIRURGIE (exploratief; zonder duur): stilstand-patienten, diep versus matig (%s)", nev(xdm, v)), pr(tb), "")
        xall2 <- xv[!is.na(deep)]; xall2[, centrum := droplevels(centrum)]
        for (yr in c(FALSE, TRUE)) {
          I1 <- tryCatch(inter_block(v, xdm, yr, NULL), error = function(e) NULL); I2 <- tryCatch(inter_block(v, xall2, yr, "arrest"), error = function(e) NULL)
          if (!is.null(I1)) { write_out(cbind(Uitkomst = OUTS[[v]], I1), SUB, paste0("D_interactie_stilstand_", v, if (yr) "_metjaar" else "_zonderjaar", "_", tag))
            out <- c(out, sprintf("D1. Stilstand, diep versus matig, %s", if (yr) "met jaar" else "zonder jaar"), pr(I1), "") }
          if (!is.null(I2)) { write_out(cbind(Uitkomst = OUTS[[v]], I2), SUB, paste0("D_interactie_allept_", v, if (yr) "_metjaar" else "_zonderjaar", "_", tag))
            out <- c(out, sprintf("D2. Alle patienten, diep versus niet-diep (+ stilstand ja/nee; %s), %s", nev(xall2, v), if (yr) "met jaar" else "zonder jaar"), pr(I2), "") } } }
    }
  }
}
out <- c(out, sprintf("Tabellen (CSV) in: %s", normalizePath(out_dir(SUB))), sprintf("Eenjaarssterfte t/m operatiejaar %d. Complete case. Exploratief.", D1Y_LAST))
f_out <- file.path(out_dir(SUB), "overzicht_artikel3a_ref18.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
