# =============================================================================
# artikel3a_temperatuur_vragen.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, non-acute (D1). ALL ANALYSES EXPLORATORY.
# Questions:
#   Q1  At which nadir temperature is the risk of mortality (operative = in-hospital or 30 days; in-hospital; 30 days; 1 year), major morbidity or mortality,
#       renal failure, GI complication, stroke and ventilation >24 h lowest?
#   Q2  At which temperature is there more reintervention for bleeding/tamponade and more delirium (delirium from 2022)?
#   Q3  How much of mortality is attributable to bleeding, renal failure and other complications?
#   Q4  How much of the effect of temperature on mortality and morbidity is mediated by circulatory arrest
#       (yes/no and duration) and by the complications?
# Temperature classes follow the consensus of Yan et al. (Ann Cardiothorac Surg 2013;2:163-8): profound <=14, deep 14.1-20,
# moderate 20.1-28, mild 28.1-34 C. Here: deep <=20 (incl. profound), moderate 20.1-28, mild 28.1-34; >34 C not analysed
# (counts shown). Moderate also split into low-moderate 20.1-24 and high-moderate 24.1-28 C.
# Populations: (1) all non-acute arch operations, (2) arch operations without concomitant CABG/valve surgery.
# Hemiarch versus total arch is not recorded in the registry. Periods 2013-2024 and 2018-2024.
# Patients with AND without circulatory arrest (main); sensitivity: patients with arrest only.
# ADJUSTMENT (as requested): age, sex, EuroSCORE II (logit), previous cardiac surgery ONLY. No centre, no year, no duration.
#   Inference: cluster-robust CR2 by centre (Satterthwaite df per contrast; HTZ global tests).
#   Sensitivity: (a) model-based SE without cluster correction; (b) random intercept per centre (lme4::glmer, as is usual in
#   multicentre registries; Seese et al. used GEE with surgeon clustering); (c) + centre as fixed effect (within-centre, CR2);
#   (d) patients with arrest only (CR2).
#   U-curve 'cut-off': lowest-risk temperature (with 95% interval) and the flat bottom of the U = degrees whose risk does not
#   differ significantly from the risk at the lowest-risk temperature.
# Analyses per outcome:
#   K3  deep / moderate / mild: n, events, crude %, standardised risk (95% CI), all pairwise OR and risk differences
#   K4  deep / low-moderate / high-moderate / mild: idem
#   U   restricted cubic spline (4 knots, 5/35/65/95th percentile) over 18-34 C: standardised risk per degree, OR per degree versus
#       18/20/22/24/26/28/30 C and versus the previous degree, highest vs lowest temperature and highest- vs lowest-risk temperature, global and non-linear HTZ test, lowest-risk temperature with 95% interval (1000 draws) within the
#       supported range (>= 20 patients within +-1 C)
#   A   attributable fraction of in-hospital and 30-day mortality per complication (g-computation; centre bootstrap)
#   M   mediation (g-computation, natural effects): deep vs moderate and mild vs moderate -> mediator -> outcome; mediators:
#       circulatory arrest (yes/no), duration of arrest (0 if no arrest), renal failure, reintervention for bleeding, stroke,
#       ventilation >24 h, GI complication; centre bootstrap 95% CI
# Complete case per analysis, no imputation. Output: results/complete_case/paper3a_temperatuur_vragen/
# Run: source(file.choose()) and choose this file. The console shows the core tables; everything is also written to file.
# =============================================================================
# ---- find the project folder: the folder with R/00_config.R AND data/derived/cohort.rds (where run_v36.R has run) ----
# Looks in the working directory and the folder of this script, their parent folders (3 levels up) and their
# sub-folders (up to 5 levels down; newest copy if several). If not found: a window opens; choose ANY file in the project folder (e.g. run_v36.R).
.zoek <- function(d) {
  if (is.null(d) || is.na(d) || !nzchar(d) || !dir.exists(d)) return(NULL)
  d <- normalizePath(d, winslash = "/", mustWork = FALSE); up <- d
  for (.k in 1:3) up <- c(up, dirname(up[length(up)]))
  ok <- function(z) file.exists(file.path(z, "R", "00_config.R")) & file.exists(file.path(z, "data", "derived", "cohort.rds"))
  for (u in unique(up)) if (ok(u)) return(u)
  hit <- character(0)
  for (u in unique(up)[1:min(3, length(unique(up)))]) {   # breadth-first, max. 5 levels down, max. 4000 folders
    lv <- u; seen <- 0
    for (.k in 1:5) { lv <- unlist(lapply(lv, function(z) tryCatch(list.dirs(z, recursive = FALSE), error = function(e) character(0))))
      lv <- lv[!grepl("/(\\.git|results|data|alle_data|figuren_artikel[0-9])$", lv)]; seen <- seen + length(lv)
      hit <- c(hit, lv[ok(lv)]); if (!length(lv) || seen > 20000) break }
    if (length(hit)) break }
  if (length(hit)) hit[which.max(file.mtime(file.path(hit, "data", "derived", "cohort.rds")))] else NULL }
.of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
.proj <- NULL; for (.d in c(getwd(), if (!is.null(.of)) dirname(.of))) { .proj <- .zoek(.d); if (!is.null(.proj)) break }
.n <- 0
while (is.null(.proj) && .n < 3) { .n <- .n + 1
  message("Projectmap met data/derived/cohort.rds niet gevonden. Kies in het venster run_v36.R in de projectmap waarin de pipeline al gedraaid heeft.")
  .f <- tryCatch(file.choose(), error = function(e) NA_character_); if (is.na(.f)) break
  .proj <- .zoek(dirname(.f)) }
if (is.null(.proj)) stop("Geen projectmap met R/00_config.R en data/derived/cohort.rds gevonden. Start opnieuw en kies run_v36.R in de map waarin de pipeline al gedraaid heeft.")
setwd(.proj); message("Projectmap: ", .proj)
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "paper3a_temperatuur_vragen"; options(width = 250); set.seed(CONFIG$seed)
NBOOT <- if (is.numeric(getOption("a3v.nboot"))) getOption("a3v.nboot") else 200     # centre bootstrap replicates (A and M)
NDRAW <- 1000; MIN_SUP <- 20; HERC_MIN <- 5
log_msg("Start artikel3a_temperatuur_vragen")
d0 <- copy(analysis_datasets()[[1]])
if (is.function(getOption("a3v.hook"))) d0 <- getOption("a3v.hook")(d0)   # test option only
need <- c("year", "centrum", "acute", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "d1y", "renal")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("variabele(n) niet in de data: ", paste(miss, collapse = ", "), ". Er is niets geschreven.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0 <- d0[acute %in% 0L]
d0[, `:=`(conc = as.integer(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)), arrest = as.integer(circ_arrest_b),
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)))]
# arrest recoding as in all paper-3a runs since 20-12: arrest 'no' with recorded duration > 5 min counted as arrest 'yes'
d0[, herc := as.integer(arrest %in% 0L & !is.na(ca_min) & ca_min > HERC_MIN)]; N_HERC <- d0[, .(n = sum(herc), c = uniqueN(centrum[herc == 1]))]
d0[herc == 1L, arrest := 1L]
d0[, cadur0 := fifelse(arrest %in% 0L, 0, fifelse(arrest %in% 1L & ca_min > 0, as.numeric(ca_min), NA_real_))]   # duration, 0 if no arrest
d0[, cad10 := cadur0 / 10]
d0[, strict := if (all(c("urgentie", "path3") %in% names(d0))) urgentie %in% 10 & path3 %in% "Aneurysm" else FALSE]
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
if ("delirium" %in% names(d0)) d0[, delier := fifelse(year >= 2022L, suppressWarnings(as.integer(as.character(delirium))), NA_integer_)]
STK <- if ("stroke_comp" %in% names(d0)) "stroke_comp" else "stroke_def"
compo <- function(cols) { m <- as.matrix(d0[, cols, with = FALSE]); apply(m, 1, function(r) if (any(r == 1, na.rm = TRUE)) 1L else if (anyNA(r)) NA_integer_ else 0L) }
C2 <- c("dzh", STK, "renal", "gi", "vent24", "rethor")
if (all(C2 %in% names(d0))) d0[, comp_mmm := compo(C2)]
d0[, operm := compo(c("dzh", "d30"))]   # operative mortality = in-hospital OR 30-day death
d0[, tcat3 := fcase(temp_min <= 20, "diep", temp_min <= 28, "matig", temp_min <= 34, "mild", default = NA_character_)]
d0[, tcat4 := fcase(temp_min <= 20, "diep", temp_min <= 24, "laag-matig", temp_min <= 28, "hoog-matig", temp_min <= 34, "mild", default = NA_character_)]
d0[, `:=`(tcat3 = factor(tcat3, c("diep", "matig", "mild")), tcat4 = factor(tcat4, c("diep", "laag-matig", "hoog-matig", "mild")))]
OUTS <- c(operm = "Operatieve sterfte (ziekenhuis of 30 dagen)", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", comp_mmm = "Major morbidity or mortality",
          renal = "Nierfalen", gi = "Gastro-intestinale complicatie", stroke_def = "Beroerte met restverschijnselen", vent24 = "Beademing >24 uur",
          rethor = "Reinterventie bloeding/tamponade", delier = "Delier (operaties vanaf 2022)")
OUTS <- OUTS[names(OUTS) %in% names(d0)]
COMPS <- intersect(c("renal", "rethor", STK, "gi", "vent24"), names(d0))
CNAME <- c(renal = "nierfalen", rethor = "reinterventie bloeding", stroke_comp = "beroerte", stroke_def = "beroerte", gi = "GI-complicatie", vent24 = "beademing >24 u",
           arrest = "circulatiestilstand (ja/nee)", cad10 = "duur circulatiestilstand")
COVS <- c("age10", "female", "logit_es2", "redo")
D1Y_LAST <- CONFIG$d1y_last_year; P1 <- max(CONFIG$study_years); P0S <- c(min(CONFIG$study_years), 2018L)
TG <- 18:34; FREFS <- c("18", "20", "22", "24", "26", "28", "30", "laagste")   # references of the OR curves in the figures (24 C as Seese et al.)
POPS <- list(list(lab = "NON-ACUUT, ALLE BOOGOPERATIES", tag = "na_alle", iso = FALSE, strict = FALSE, med = TRUE),
             list(lab = "NON-ACUUT, BOOG ZONDER GELIJKTIJDIGE CABG/KLEPCHIRURGIE", tag = "na_iso", iso = TRUE, strict = FALSE, med = TRUE))
if (isTRUE(getOption("a3v.quick"))) { POPS <- POPS[1]; P0S <- P0S[1] }   # test option only

# ---- helpers -----------------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
f2 <- function(e, lo, hi) ifelse(is.na(e) | !is.finite(lo) | !is.finite(hi) | abs(e) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf("%.2f (%.2f-%.2f)", exp(e), exp(lo), exp(hi)))
pct <- function(e, lo, hi) sprintf("%.1f (%.1f-%.1f)", 100 * e, 100 * lo, 100 * hi)
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
DIAG <- list(); CTX <- ""
diag_add <- function(type, msg) DIAG[[length(DIAG) + 1]] <<- data.table(Context = CTX, Type = type, Melding = substr(paste(msg, collapse = " "), 1, 400))
safe <- function(expr, what) tryCatch(expr, error = function(e) { diag_add(paste("analyse mislukt:", what), conditionMessage(e)); NULL })
rcs_basis <- function(x, knots, pre = "sp") { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0(pre, seq_len(ncol(m))); m }
rcs_deriv <- function(x, knots) { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) 3 * (pmax(x - knots[j], 0)^2 - pmax(x - knots[k - 1], 0)^2 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^2 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  cbind(rep(1, length(x)), matrix(b, ncol = k - 2)) }
fitg <- function(f, x) { m <- withCallingHandlers(glm(as.formula(f), binomial, x),
    warning = function(w) { diag_add("waarschuwing glm", paste(conditionMessage(w), "|", f)); invokeRestart("muffleWarning") })
  if (!isTRUE(m$converged)) diag_add("niet geconvergeerd", f); m }
# Model fit for one inference variant: "cr2" (cluster-robust CR2 by centre; Satterthwaite / HTZ; main), "naief" (model-based SE,
# no cluster correction; normal), "ri" (random intercept per centre, lme4::glmer; Wald, normal). Returns coefficients b and covariance V.
HAS_LME4 <- requireNamespace("lme4", quietly = TRUE)
fitv <- function(f, x, inf) { m <- fitg(f, x)
  if (inf == "ri") { if (!HAS_LME4) return(NULL)
    g <- tryCatch(withCallingHandlers(suppressMessages(lme4::glmer(as.formula(paste(f, "+ (1 | centrum)")), family = binomial, data = x, control = lme4::glmerControl(optimizer = "bobyqa"))),
                  warning = function(w) { diag_add("waarschuwing glmer", paste(conditionMessage(w), "|", f)); invokeRestart("muffleWarning") }),
                  error = function(e) { diag_add("glmer mislukt", conditionMessage(e)); NULL })
    if (is.null(g)) return(NULL); b <- lme4::fixef(g); V <- as.matrix(vcov(g)); dimnames(V) <- list(names(b), names(b))
    return(list(m = m, b = b, V = V, inf = inf)) }
  b <- coef(m); ok <- names(b)[!is.na(b)]
  V <- if (inf == "cr2") tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) { diag_add("CR2 mislukt", conditionMessage(e)); NULL }) else vcov(m)
  if (is.null(V)) return(NULL); list(m = m, b = b[ok], V = V[ok, ok, drop = FALSE], inf = inf) }
waldp <- function(b, V, idx) { idx <- idx[idx %in% names(b)]; if (!length(idx)) return(NA_real_)
  tryCatch(as.numeric(pchisq(t(b[idx]) %*% solve(V[idx, idx, drop = FALSE]) %*% b[idx], length(idx), lower.tail = FALSE)), error = function(e) NA_real_) }
htz <- function(F, x, idx) { idx <- idx[idx %in% names(F$b)]; if (!length(idx)) return("-")
  if (F$inf != "cr2") return(sprintf("%s (Wald)", fp(waldp(F$b, F$V, idx))))
  w <- tryCatch(clubSandwich::Wald_test(F$m, constraints = clubSandwich::constrain_zero(idx), vcov = "CR2", cluster = x$centrum, test = "HTZ"),
                error = function(e) { diag_add("HTZ mislukt", conditionMessage(e)); NULL })
  if (is.null(w)) "-" else sprintf("%s (df %.1f)", fp(as.numeric(w$p_val[1])), as.numeric(w$df_denom[1])) }
# contrasts W (rows; columns = coefficient names): log-OR, CI and p (CR2: Satterthwaite df, fallback centres - 1; otherwise normal)
lcon <- function(F, x, W) { b <- F$b; ok <- names(b); m <- F$m
  C <- matrix(0, nrow(W), length(ok), dimnames = list(rownames(W), ok)); cm <- intersect(colnames(W), ok); C[, cm] <- W[, cm, drop = FALSE]
  e <- as.numeric(C %*% b); se <- sqrt(pmax(diag(C %*% F$V %*% t(C)), 0)); G <- nlevels(droplevels(x$centrum)); df <- rep(if (F$inf == "cr2") G - 1 else Inf, nrow(C))
  if (F$inf == "cr2") { bf <- coef(m); Cf <- matrix(0, nrow(C), length(bf), dimnames = list(rownames(C), names(bf))); Cf[, ok] <- C
    lc <- tryCatch(clubSandwich::linear_contrast(m, vcov = "CR2", cluster = x$centrum, contrasts = Cf, test = "Satterthwaite"), error = function(e) NULL)
    if (!is.null(lc) && "df" %in% names(lc)) { d2 <- as.numeric(lc$df); bad <- !is.finite(d2) | d2 < 1; df[!bad] <- d2[!bad]
      if (any(bad)) diag_add("Satterthwaite-df ongeldig; centra - 1 gebruikt", paste(rownames(C)[bad], collapse = ", ")) } else diag_add("Satterthwaite mislukt; centra - 1 gebruikt", paste(rownames(C), collapse = ", ")) }
  q <- qt(.975, df); data.table(con = rownames(C), e = e, lo = e - q * se, hi = e + q * se, p = 2 * pt(-abs(e / se), df), df = df) }
# standardised risk with exposure fixed (list of newdata), delta method; CR2: t(centres - 1), otherwise normal.
# Random intercept: risk for an average centre (random effect 0).
mmx <- function(F, z) model.matrix(delete.response(terms(F$m)), z, xlev = F$m$xlevels)[, names(F$b), drop = FALSE]
stdrisk <- function(F, nd, x) { G <- nlevels(droplevels(x$centrum))
  P <- lapply(nd, function(z) { X <- mmx(F, z); p <- plogis(as.numeric(X %*% F$b)); list(r = mean(p), g = colMeans(X * (p * (1 - p)))) })
  df <- if (F$inf == "cr2") G - 1 else Inf; q <- qt(.975, df)
  list(R = rbindlist(lapply(seq_along(P), function(i) { r <- P[[i]]$r; s <- sqrt(as.numeric(t(P[[i]]$g) %*% F$V %*% P[[i]]$g)); sl <- s / (r * (1 - r))
         data.table(i = i, r = r, lo = plogis(qlogis(r) - q * sl), hi = plogis(qlogis(r) + q * sl)) })),
       D = function(i, j) { d <- P[[i]]$r - P[[j]]$r; g <- P[[i]]$g - P[[j]]$g; s <- sqrt(as.numeric(t(g) %*% F$V %*% g))
         data.table(d = d, lo = d - q * s, hi = d + q * s, p = 2 * pt(-abs(d / s), df)) }) }
odat <- function(x, v) { x <- x[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]; x[, centrum := droplevels(centrum)]; x }
nev <- function(x, v) sprintf("%d pt, %d events, %d centra", nrow(x), sum(x[[v]] == 1), uniqueN(x$centrum))

# ---- K: temperature classes ---------------------------------------------------------------------------
klas <- function(v, x, cv, fe, fac, inf = "cr2") {
  x <- x[!is.na(get(fac))]; x[, (fac) := droplevels(get(fac))]; L <- levels(x[[fac]]); if (length(L) < 2) return(NULL)
  f <- paste(v, "~", paste(c(fac, cv, if (fe) "centrum"), collapse = " + ")); F <- fitv(f, x, inf); if (is.null(F)) return(NULL)
  nd <- lapply(L, function(l) { z <- copy(x); z[, (fac) := factor(l, levels = L)]; z }); S <- stdrisk(F, nd, x)
  ct <- x[, .(n = .N, ev = sum(get(v) == 1)), by = c(fac)]; setnames(ct, fac, "k")
  R <- ct[data.table(k = L), on = "k"][, Klasse := k][, ev := fifelse(is.na(ev), 0L, ev)][, n := fifelse(is.na(n), 0L, n)][, `:=`(ruw = sprintf("%d/%d (%.1f%%)", ev, n, 100 * ev / n), st = pct(S$R$r, S$R$lo, S$R$hi))]
  pairs <- t(combn(seq_along(L), 2)); W <- matrix(0, nrow(pairs), length(F$b), dimnames = list(apply(pairs, 1, function(p) paste(L[p[1]], "vs", L[p[2]])), names(F$b)))
  for (r in seq_len(nrow(pairs))) { a <- paste0(fac, L[pairs[r, 2]]); b <- paste0(fac, L[pairs[r, 1]]); if (b %in% colnames(W)) W[r, b] <- 1; if (a %in% colnames(W)) W[r, a] <- -1 }
  O <- lcon(F, x, W)
  P <- rbindlist(lapply(seq_len(nrow(pairs)), function(r) { d <- S$D(pairs[r, 1], pairs[r, 2]); data.table(Vergelijking = O$con[r], OR = f2(O$e[r], O$lo[r], O$hi[r]), p = fp(O$p[r]),
         `Risicoverschil %-punt` = sprintf("%.1f (%.1f tot %.1f)", 100 * d$d, 100 * d$lo, 100 * d$hi), `p RV` = fp(d$p)) }))
  list(R = R[, .(Klasse, `n (events, ruw %)` = ruw, `Gestandaardiseerd risico %` = st)], P = P, glob = htz(F, x, grep(paste0("^", fac), names(F$b), value = TRUE)), n = nev(x, v)) }

# ---- U: restricted cubic spline over 18-34 C -------------------------------------------------------------
# Lowest-risk temperature (nadir of the U-curve) with 95% interval from 1000 draws; 'bereik niet slechter' = degrees whose risk does
# not differ significantly from the risk at the nadir (contrast versus the nadir temperature, p >= .05) = the flat bottom of the U.
ucurve <- function(v, x, cv, fe, inf = "cr2") {
  x <- x[temp_min >= 18 & temp_min <= 34]; if (sum(x[[v]] == 1) < 10) return(NULL)
  kn <- as.numeric(quantile(x$temp_min, c(.05, .35, .65, .95))); B <- rcs_basis(x$temp_min, kn); x <- cbind(x, B)
  f <- paste(v, "~", paste(c(colnames(B), cv, if (fe) "centrum"), collapse = " + ")); F <- fitv(f, x, inf); if (is.null(F)) return(NULL)
  BG <- rcs_basis(TG, kn); sup <- sapply(TG, function(t) sum(abs(x$temp_min - t) <= 1)) >= MIN_SUP
  nd <- lapply(seq_along(TG), function(i) { z <- copy(x); for (j in colnames(B)) z[, (j) := BG[i, j]]; z }); S <- stdrisk(F, nd, x)
  mk <- function(ref) { W <- matrix(0, length(TG), length(F$b), dimnames = list(paste(TG, "vs", ref), names(F$b)))
    W[, colnames(B)] <- sweep(BG, 2, BG[TG == ref, ], "-"); W <- W[TG != ref, , drop = FALSE]; lcon(F, x, W) }
  O18 <- mk(18); O24 <- mk(24)
  Wp <- matrix(0, length(TG) - 1, length(F$b), dimnames = list(paste(TG[-1], "vs", TG[-length(TG)]), names(F$b)))
  Wp[, colnames(B)] <- BG[-1, , drop = FALSE] - BG[-length(TG), , drop = FALSE]; Op <- lcon(F, x, Wp)
  RA <- rbindlist(lapply(setdiff(as.integer(FREFS[FREFS != "laagste"]), NA), function(r) { o <- mk(r)
    data.table(Referentie = paste(r, "C"), `T (C)` = as.integer(sub(" vs.*", "", o$con)), OR = f2(o$e, o$lo, o$hi), p = fp(o$p), sign = o$p < .05) }))
  # extremes: highest vs lowest supported temperature, and highest-risk vs lowest-risk temperature (supported range)
  EX <- NULL
  if (sum(sup) >= 2) { ts <- TG[sup]; rs <- S$R$r[sup]; tmax_r <- ts[which.max(rs)]; tmin_r <- ts[which.min(rs)]
    We <- matrix(0, 2, length(F$b), dimnames = list(c(sprintf("hoogste vs laagste temperatuur (%d vs %d C)", max(ts), min(ts)),
                                                          sprintf("temperatuur met hoogste vs laagste risico (%d vs %d C)", tmax_r, tmin_r)), names(F$b)))
    We[1, colnames(B)] <- BG[TG == max(ts), ] - BG[TG == min(ts), ]; We[2, colnames(B)] <- BG[TG == tmax_r, ] - BG[TG == tmin_r, ]
    oe <- lcon(F, x, We); i1 <- which(TG == max(ts)); i2 <- which(TG == min(ts)); i3 <- which(TG == tmax_r); i4 <- which(TG == tmin_r)
    d1 <- S$D(i1, i2); d2 <- S$D(i3, i4)
    EX <- data.table(Vergelijking = oe$con, OR = f2(oe$e, oe$lo, oe$hi), p = fp(oe$p),
                     `Risicoverschil %-punt` = sprintf("%.1f (%.1f tot %.1f)", 100 * c(d1$d, d2$d), 100 * c(d1$lo, d2$lo), 100 * c(d1$hi, d2$hi)), `p RV` = fp(c(d1$p, d2$p))) }
  b <- F$b; L <- tryCatch(chol(F$V), error = function(e) { ev <- eigen(F$V, symmetric = TRUE); t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0)))) }); lowi <- "-"; flat <- "-"
  if (any(sup)) { low <- TG[sup][which.min(S$R$r[sup])]
    Z <- matrix(rnorm(length(b) * NDRAW), NDRAW) %*% L; Bd <- sweep(Z, 2, b, "+")   # draws x coef
    Rd <- sapply(which(sup), function(i) colMeans(plogis(mmx(F, nd[[i]]) %*% t(Bd)))); ts <- TG[sup]; mn <- ts[apply(Rd, 1, which.min)]
    lowi <- sprintf("%d C (95%% interval %d-%d C; %.0f%% aan rand)", low, as.integer(quantile(mn, .025)), as.integer(quantile(mn, .975)), 100 * mean(mn %in% range(ts)))
    Ol <- mk(low); ns <- c(low, as.integer(sub(" vs.*", "", Ol$con[Ol$p >= .05]))); ns <- sort(intersect(ns, ts))
    flat <- sprintf("%d-%d C", min(ns), max(ns)) }
  R <- data.table(`T (C)` = TG, n_pm1 = sapply(TG, function(t) sum(abs(x$temp_min - t) <= 1)), ondersteund = ifelse(sup, "ja", "nee"), `Risico %` = pct(S$R$r, S$R$lo, S$R$hi),
                  `OR vs 18` = c("ref", f2(O18$e, O18$lo, O18$hi)), `p vs 18` = c("-", fp(O18$p)))
  R24 <- data.table(`T (C)` = TG[TG != 24], `OR vs 24` = f2(O24$e, O24$lo, O24$hi), `p vs 24` = fp(O24$p))
  R <- merge(R, R24, by = "T (C)", all.x = TRUE); R[is.na(`OR vs 24`), `:=`(`OR vs 24` = "ref", `p vs 24` = "-")]
  Rp <- data.table(`T (C)` = TG[-1], `OR vs vorige graad` = f2(Op$e, Op$lo, Op$hi), `p vs vorige` = fp(Op$p))
  R <- merge(R, Rp, by = "T (C)", all.x = TRUE); R[is.na(`OR vs vorige graad`), `:=`(`OR vs vorige graad` = "-", `p vs vorige` = "-")]
  first_lower <- { s <- TG[-1][O18$hi < 0 & sup[-1]]; if (length(s)) sprintf("%d C", min(s)) else "geen" }
  FG <- seq(18, 34, by = 0.2); BF <- rcs_basis(FG, kn); bb <- F$b[colnames(B)]; VB <- F$V[colnames(B), colnames(B)]
  qf <- if (F$inf == "cr2") qt(.975, nlevels(droplevels(x$centrum)) - 1) else qnorm(.975); supf <- sapply(FG, function(t) sum(abs(x$temp_min - t) <= 1)) >= MIN_SUP
  lownum <- if (any(sup)) TG[sup][which.min(S$R$r[sup])] else NA
  crv <- function(D) { se <- sqrt(pmax(rowSums((D %*% VB) * D), 0)); e <- as.numeric(D %*% bb); data.table(t = FG, or = exp(e), lo = exp(e - qf * se), hi = exp(e + qf * se), sup = supf) }
  CVL <- lapply(FREFS, function(r) { rr <- if (r == "laagste") lownum else as.numeric(r); if (!is.finite(rr)) return(NULL); crv(sweep(BF, 2, rcs_basis(rr, kn)[1, ], "-")) }); names(CVL) <- FREFS
  CVL$helling <- crv(rcs_deriv(FG, kn))   # OR per 1 C warmer at each temperature (local slope)
  CV <- CVL[["24"]]
  list(R = R, RA = RA, EX = EX, curve = CV, curves = CVL, lownum = lownum, glob = htz(F, x, colnames(B)), nl = htz(F, x, colnames(B)[-1]), knots = paste(sprintf("%.1f", kn), collapse = "/"), low = lowi, flat = flat,
       first_lower = first_lower, n = nev(x, v), r = S$R$r, sup = sup) }

# ---- A: attributable fraction of mortality per complication (g-computation) --------------------------------
paf_est <- function(x, y, comps) { f <- paste(y, "~", paste(c(comps, COVS), collapse = " + ")); m <- suppressWarnings(glm(as.formula(f), binomial, x))
  p0 <- mean(predict(m, x, type = "response"))
  one <- sapply(comps, function(k) { z <- copy(x); z[, (k) := 0L]; 1 - mean(predict(m, z, type = "response")) / p0 })
  z <- copy(x); for (k in comps) z[, (k) := 0L]; c(one, alle = 1 - mean(predict(m, z, type = "response")) / p0) }
paf <- function(y, x) { comps <- COMPS[sapply(COMPS, function(k) k != y)]; x <- x[complete.cases(x[, c(y, comps, COVS), with = FALSE])]
  if (y == "d1y") x <- x[year <= D1Y_LAST]; if (sum(x[[y]] == 1) < 10) return(NULL)
  est <- paf_est(x, y, comps); cen <- levels(droplevels(x$centrum)); sp <- split(x, droplevels(x$centrum))
  bt <- t(replicate(NBOOT, { s <- sample(cen, replace = TRUE); tryCatch(paf_est(rbindlist(sp[s]), y, comps), error = function(e) rep(NA, length(est))) }))
  dd <- x[get(y) == 1]
  data.table(Complicatie = c(unname(CNAME[comps]), "alle bovenstaande samen"),
             `% van overledenen met complicatie` = c(sprintf("%.1f", sapply(comps, function(k) 100 * mean(dd[[k]] == 1))), sprintf("%.1f", 100 * mean(rowSums(dd[, comps, with = FALSE] == 1) > 0))),
             `Toerekenbare fractie sterfte % (95% BI)` = sprintf("%.1f (%.1f tot %.1f)", 100 * est, 100 * apply(bt, 2, quantile, .025, na.rm = TRUE), 100 * apply(bt, 2, quantile, .975, na.rm = TRUE)),
             n = sprintf("%d pt / %d overleden", nrow(x), nrow(dd))) }

# ---- M: mediation (g-computation, natural direct/indirect effects; no exposure-mediator interaction) ---------
med_est <- function(x, y, med, a1, a0) {
  x <- copy(x); x[, A := as.integer(tcat3 == a1)]
  fy <- paste(y, "~ A +", med, "+", paste(COVS, collapse = " + ")); my <- suppressWarnings(glm(as.formula(fy), binomial, x))
  fm <- paste(med, "~ A +", paste(COVS, collapse = " + "))
  pY <- function(a, m) { z <- copy(x); z[, A := a]; z[, (med) := m]; predict(my, z, type = "response") }
  if (med == "cad10") { mm <- lm(as.formula(fm), x); res <- residuals(mm)
    Mdraw <- function(a) { z <- copy(x); z[, A := a]; pmax(predict(mm, z) + sample(res, nrow(x), replace = TRUE), 0) }
    EY <- function(a, am) mean(pY(a, Mdraw(am))) } else {
    mm <- suppressWarnings(glm(as.formula(fm), binomial, x)); pM <- function(a) { z <- copy(x); z[, A := a]; predict(mm, z, type = "response") }
    EY <- function(a, am) { q <- pM(am); mean(q * pY(a, 1L) + (1 - q) * pY(a, 0L)) } }
  y11 <- EY(1L, 1L); y00 <- EY(0L, 0L); y10 <- EY(1L, 0L); te <- y11 - y00; nde <- y10 - y00; nie <- y11 - y10
  c(te = te, nde = nde, nie = nie, prop = if (abs(te) > 1e-4) nie / te else NA) }
mediation <- function(y, med, x, a1, a0 = "matig") {
  x <- x[tcat3 %in% c(a1, a0) & complete.cases(x[, c(y, med, COVS), with = FALSE])]; if (y == "d1y") x <- x[year <= D1Y_LAST]
  if (sum(x[[y]] == 1) < 10 || sum(x$tcat3 == a1) < 20) return(NULL); if (med != "cad10" && sum(x[[med]] == 1) < 5) return(NULL)
  est <- med_est(x, y, med, a1, a0); cen <- levels(droplevels(x$centrum)); sp <- split(x, droplevels(x$centrum))
  bt <- t(replicate(NBOOT, { s <- sample(cen, replace = TRUE); tryCatch(med_est(rbindlist(sp[s]), y, med, a1, a0), error = function(e) rep(NA, 4)) }))
  sig <- { q <- quantile(bt[, 1], c(.025, .975), na.rm = TRUE); q[1] > 0 | q[2] < 0 }
  ci <- function(j, s = 100) sprintf("%.1f (%.1f tot %.1f)", s * est[j], s * quantile(bt[, j], .025, na.rm = TRUE), s * quantile(bt[, j], .975, na.rm = TRUE))
  data.table(Uitkomst = OUTS[[y]], Contrast = paste(a1, "vs", a0), Mediator = CNAME[[med]], n = sprintf("%d/%d", nrow(x), sum(x[[y]] == 1)),
             `Totaal %-punt` = ci(1), `Direct %-punt` = ci(2), `Indirect %-punt` = ci(3), `Aandeel gemedieerd %` = if (sig) ci(4) else "n.v.t. (totaal effect n.s.)") }

# ---- figure: OR (95% CI) versus 24 C over the nadir temperature, one panel per outcome (supported range only) -------
fig_u <- function(UL, lab, tag) { if (!length(UL)) return(NULL)
  pine <- "#01796F"; light <- "#A8D5BA"; n <- length(UL); nc <- if (n <= 4) 2 else 3; nr <- ceiling(n / nc)
  for (ref in c(FREFS, "helling")) {
    f <- file.path(out_dir(SUB), paste0("figuur_U_", if (ref == "helling") "per_graad_warmer" else paste0("vs_", ref), "_", tag, ".png")); png(f, width = 520 * nc, height = 430 * nr, res = 110)
    op <- par(mfrow = c(nr, nc), mar = c(4.2, 4.6, 2.6, 1), las = 1, oma = c(0, 0, 2, 0))
    for (i in seq_along(UL)) { v <- names(UL)[i]; U <- UL[[v]]; cv <- U$curves[[ref]]; if (is.null(cv)) { plot.new(); next }; cv <- cv[sup == TRUE]; if (!nrow(cv)) { plot.new(); next }
      yl <- if (ref == "helling") range(c(0.5, 1.5, pmin(pmax(c(cv$lo, cv$hi), 0.3), 3))) else c(0, min(5, max(2, max(cv$hi, na.rm = TRUE) * 1.05)))
      ylab <- if (ref == "helling") "OR per 1 C warmer (95% BI)" else sprintf("OR (95%% BI) vs %s", if (ref == "laagste") sprintf("%s C (laagste risico)", U$lownum) else paste(ref, "C"))
      plot(cv$t, cv$or, type = "n", ylim = yl, xlab = "Nadirtemperatuur (C)", ylab = ylab, main = paste0(LETTERS[i], ". ", OUTS[[v]]), cex.main = 1, font.main = 1)
      polygon(c(cv$t, rev(cv$t)), c(pmax(pmin(cv$lo, yl[2]), yl[1]), rev(pmax(pmin(cv$hi, yl[2]), yl[1]))), col = light, border = NA)
      lines(cv$t, cv$or, col = pine, lwd = 2.2); abline(h = 1, lty = 2, col = "grey30")
      if (is.finite(U$lownum)) { abline(v = U$lownum, lty = 3, col = pine, lwd = 1.6); mtext(U$lownum, side = 1, at = U$lownum, line = 0.3, cex = 0.7, col = pine) }
      pv <- function(z) sub(" .*", "", z)
      legend("topleft", bty = "n", cex = 0.8, legend = c(sprintf("Verband p = %s", pv(U$glob)), sprintf("Niet-lineair p = %s", pv(U$nl))), text.font = 3) }
    mtext(sprintf("%s | correctie: leeftijd, geslacht, EuroSCORE II, redo | CR2 | stippellijn = laagste risico", lab), outer = TRUE, cex = 0.8)
    par(op); dev.off() }
  invisible(TRUE) }

# ---- run ------------------------------------------------------------------------------------------------
out <- c(sprintf("ARTIKEL 3a - TEMPERATUUR: WELKE TEMPERATUUR, WELKE SCHADE, HOEVEEL VIA STILSTAND/COMPLICATIES - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
         "Non-acuut (D1). Correctie ALLEEN leeftijd, geslacht, EuroSCORE II (logit), eerdere hartchirurgie; CR2 per centrum (Satterthwaite; HTZ). Gevoeligheid: + centrum vast; alleen patienten met stilstand.",
         "Klassen (Yan 2013 consensus): diep <=20, matig 20.1-28 (laag-matig 20.1-24, hoog-matig 24.1-28), mild 28.1-34 C; >34 C niet geanalyseerd. Curve: spline 18-34 C, 4 knopen.",
         sprintf("Hercodering stilstand: %d patienten (stilstand 'nee', duur > %d min) als stilstand 'ja' (%d centra). Complete case. Centrum-bootstrap %d replicaties (A, M).", N_HERC$n, HERC_MIN, N_HERC$c, NBOOT), "")
kern <- out; K <- function(...) kern <<- c(kern, ...)
for (pp in POPS) for (P0 in P0S) {
  lab <- sprintf("%s | %d-%d", pp$lab, P0, P1); tag <- paste0(pp$tag, "_", P0); log_msg(lab); CTX <- lab
  xa <- d0[year >= P0 & year <= P1 & (conc == 0L | !pp$iso) & (strict | !pp$strict)]
  x <- xa[complete.cases(xa[, c(COVS, "centrum", "temp_min"), with = FALSE])]
  hdr <- c(sprintf("######## %s ########", lab),
           sprintf("Geincludeerd %d van %d (%.1f%%); ontbrekend: nadir %d, EuroSCORE II %d. >34 C: %d pt (niet in analyses).", nrow(x), nrow(xa), 100 * nrow(x) / nrow(xa),
                   sum(is.na(xa$temp_min)), sum(is.na(xa$logit_es2)), sum(x$temp_min > 34)))
  ct <- x[!is.na(tcat4), .(n = .N, `met stilstand` = sum(arrest %in% 1), `mediane duur (min)` = as.numeric(median(cadur0[arrest %in% 1], na.rm = TRUE))), by = tcat4][order(tcat4)]
  out <- c(out, hdr, pr(ct), ""); K(hdr, paste("Per klasse (n / met stilstand):", paste(sprintf("%s %d/%d", ct$tcat4, ct$n, ct$`met stilstand`), collapse = " | ")))
  UFIG <- list()
  for (v in names(OUTS)) { CTX <- paste(lab, v); xv <- odat(x, v); if (sum(xv[[v]] == 1) < 10) { K(sprintf("%s: < 10 events, niet geanalyseerd", OUTS[[v]])); next }
    out <- c(out, sprintf("==== %s (%s) ====", OUTS[[v]], nev(xv, v)))
    K3 <- safe(klas(v, xv, COVS, FALSE, "tcat3"), "K3"); K4 <- safe(klas(v, xv, COVS, FALSE, "tcat4"), "K4"); U <- safe(ucurve(v, xv, COVS, FALSE), "U")
    K3f <- safe(klas(v, xv, COVS, TRUE, "tcat3"), "K3 centrum"); Uf <- safe(ucurve(v, xv, COVS, TRUE), "U centrum")
    xs <- xv[arrest %in% 1]; K3s <- safe(klas(v, xs, COVS, FALSE, "tcat3"), "K3 stilstand"); Us <- safe(ucurve(v, xs, COVS, FALSE), "U stilstand")
    K3n <- safe(klas(v, xv, COVS, FALSE, "tcat3", "naief"), "K3 zonder CR2"); Un <- safe(ucurve(v, xv, COVS, FALSE, "naief"), "U zonder CR2")
    K3r <- safe(klas(v, xv, COVS, FALSE, "tcat3", "ri"), "K3 random intercept"); Ur <- safe(ucurve(v, xv, COVS, FALSE, "ri"), "U random intercept")
    if (!is.null(K3)) { out <- c(out, sprintf("K3 diep/matig/mild (globaal HTZ %s)", K3$glob), pr(K3$R), pr(K3$P), "")
      write_out(cbind(Uitkomst = OUTS[[v]], K3$R), SUB, paste0("K3_risico_", v, "_", tag)); write_out(cbind(Uitkomst = OUTS[[v]], K3$P), SUB, paste0("K3_contrast_", v, "_", tag)) }
    if (!is.null(K4)) { out <- c(out, sprintf("K4 diep/laag-matig/hoog-matig/mild (globaal HTZ %s)", K4$glob), pr(K4$R), pr(K4$P), "")
      write_out(cbind(Uitkomst = OUTS[[v]], K4$R), SUB, paste0("K4_risico_", v, "_", tag)); write_out(cbind(Uitkomst = OUTS[[v]], K4$P), SUB, paste0("K4_contrast_", v, "_", tag)) }
    if (!is.null(U)) UFIG[[v]] <- U
    if (!is.null(U)) { out <- c(out, sprintf("U-curve 18-34 C (%s; knopen %s): verband HTZ %s, niet-lineair HTZ %s | laagste risico %s | eerste graad sign. lager dan 18 C: %s",
                                             U$n, U$knots, U$glob, U$nl, U$low, U$first_lower), sprintf("Bodem van de U (niet sign. slechter dan laagste punt): %s", U$flat), pr(U$R), "")
      write_out(cbind(Uitkomst = OUTS[[v]], U$R), SUB, paste0("U_curve_", v, "_", tag)); write_out(cbind(Uitkomst = OUTS[[v]], U$RA[, !"sign"]), SUB, paste0("U_or_vs_referenties_", v, "_", tag))
      out <- c(out, "OR per graad versus elke referentie (18/20/22/24/26/28/30 C)", pr(dcast(U$RA, `T (C)` ~ Referentie, value.var = "OR")), "", "p-waarden", pr(dcast(U$RA, `T (C)` ~ Referentie, value.var = "p")), "")
      if (!is.null(U$EX)) { out <- c(out, "Uitersten", pr(U$EX), ""); write_out(cbind(Uitkomst = OUTS[[v]], U$EX), SUB, paste0("U_uitersten_", v, "_", tag)) } }
    for (s in list(list(k = K3n, u = Un, l = "Gevoeligheid zonder CR2 (modelgebaseerde SE)"), list(k = K3r, u = Ur, l = "Gevoeligheid random intercept per centrum"),
                  list(k = K3f, u = Uf, l = "Gevoeligheid + centrum vast (CR2)"), list(k = K3s, u = Us, l = "Gevoeligheid alleen stilstand (CR2)")))
      if (!is.null(s$k) || !is.null(s$u)) out <- c(out, s$l, if (!is.null(s$k)) c(s$k$n, pr(s$k$P)), if (!is.null(s$u)) sprintf("U-curve: verband %s, nl %s, laagste %s, bodem %s", s$u$glob, s$u$nl, s$u$low, s$u$flat), "")
    # core lines
    kl <- function(k) if (is.null(k)) "-" else paste(sprintf("%s %s", k$P$Vergelijking, sub(" \\(", " (", k$P$OR)), sprintf("p %s", k$P$p), collapse = " | ")
    K(sprintf("%s (%s)", toupper(OUTS[[v]]), nev(xv, v)))
    if (!is.null(K3)) { K(paste("  Risico %:", paste(sprintf("%s %s", K3$R$Klasse, K3$R$`Gestandaardiseerd risico %`), collapse = " | ")),
                          paste("  OR:", paste(sprintf("%s %s p %s; RV %s", K3$P$Vergelijking, K3$P$OR, K3$P$p, K3$P$`Risicoverschil %-punt`), collapse = " | "))) }
    if (!is.null(K4)) K(paste("  4 klassen risico %:", paste(sprintf("%s %s", K4$R$Klasse, K4$R$`Gestandaardiseerd risico %`), collapse = " | ")),
                        paste("  4 klassen OR (sign.):", { s <- K4$P[p != "-" & suppressWarnings(as.numeric(sub("<", "", p))) < .05]; if (nrow(s)) paste(sprintf("%s %s p %s", s$Vergelijking, s$OR, s$p), collapse = " | ") else "geen" }))
    if (!is.null(U)) { sel <- U$R[`T (C)` %in% c(18, 20, 22, 24, 26, 28, 30, 32, 34)]
      K(sprintf("  U-curve: verband %s, nl %s | laagste %s | bodem (niet sign. slechter dan laagste) %s | eerste graad sign. lager dan 18 C: %s", U$glob, U$nl, U$low, U$flat, U$first_lower),
        paste("  Risico % per graad:", paste(sprintf("%d %s%s", sel$`T (C)`, sel$`Risico %`, ifelse(sel$ondersteund == "ja", "", "*")), collapse = " | ")),
        paste("  OR graad vs vorige graad (sign.):", { s <- U$R[`p vs vorige` != "-" & suppressWarnings(as.numeric(sub("<", "", `p vs vorige`))) < .05]; if (nrow(s)) paste(sprintf("%d vs %d %s p %s", s$`T (C)`, s$`T (C)` - 1L, s$`OR vs vorige graad`, s$`p vs vorige`), collapse = " | ") else "geen" }),
        if (!is.null(U$EX)) paste("  Uitersten:", paste(sprintf("%s: OR %s p %s; RV %s", U$EX$Vergelijking, U$EX$OR, U$EX$p, U$EX$`Risicoverschil %-punt`), collapse = " | ")) else NULL,
        paste("  Sign. per referentie:", { z <- U$RA[sign == TRUE]; if (nrow(z)) paste(z[, .(t = paste(sprintf("%d %s", `T (C)`, OR), collapse = "; ")), by = Referentie][, sprintf("vs %s: %s", Referentie, t)], collapse = " || ") else "geen" }),
        paste("  OR vs 24 (sign.):", { s <- U$R[`p vs 24` != "-" & suppressWarnings(as.numeric(sub("<", "", `p vs 24`))) < .05]; if (nrow(s)) paste(sprintf("%d %s p %s", s$`T (C)`, s$`OR vs 24`, s$`p vs 24`), collapse = " | ") else "geen" })) }
    vl <- function(k, u, lab) if (!is.null(k)) K(paste0("  ", lab, ": ", paste(sprintf("%s %s p %s", k$P$Vergelijking, k$P$OR, k$P$p), collapse = " | "), if (!is.null(u)) sprintf(" | curve %s, laagste %s, bodem %s", u$glob, u$low, u$flat) else ""))
    vl(K3n, Un, "zonder CR2"); vl(K3r, Ur, "random intercept")
    if (!is.null(K3f)) K(paste("  + centrum vast:", paste(sprintf("%s %s p %s", K3f$P$Vergelijking, K3f$P$OR, K3f$P$p), collapse = " | "), if (!is.null(Uf)) sprintf("| curve %s, laagste %s", Uf$glob, Uf$low) else ""))
    if (!is.null(K3s)) K(paste("  alleen stilstand:", paste(sprintf("%s %s p %s", K3s$P$Vergelijking, K3s$P$OR, K3s$P$p), collapse = " | "), if (!is.null(Us)) sprintf("| curve %s, laagste %s", Us$glob, Us$low) else ""))
  }
  safe(fig_u(UFIG, lab, tag), "figuur")
  # A: attributable fractions
  CTX <- paste(lab, "toerekenbare fractie"); K("TOEREKENBARE FRACTIE STERFTE PER COMPLICATIE (g-computatie; correctie lft/geslacht/ES II/redo + overige complicaties; centrum-bootstrap)")
  for (y in intersect(c("operm", "dzh", "d30"), names(OUTS))) { A <- safe(paf(y, x), "paf"); if (is.null(A)) next
    out <- c(out, sprintf("Toerekenbare fractie: %s", OUTS[[y]]), pr(A), ""); write_out(cbind(Uitkomst = OUTS[[y]], A), SUB, paste0("A_toerekenbaar_", y, "_", tag))
    K(sprintf("  %s (%s): %s", OUTS[[y]], A$n[1], paste(sprintf("%s %s%%", A$Complicatie, A$`Toerekenbare fractie sterfte % (95% BI)`), collapse = " | "))) }
  # M: mediation
  if (pp$med) { CTX <- paste(lab, "mediatie"); M <- list()
    MO <- intersect(c("operm", "dzh", "d30", "d1y"), names(OUTS)); MM <- intersect(c("comp_mmm", "renal", "gi", STK, "vent24", "rethor", "delier"), names(OUTS))
    for (a1 in c("diep", "mild")) {
      for (y in MO) for (md in c("arrest", "cad10", COMPS)) M[[length(M) + 1]] <- safe(mediation(y, md, x, a1), "mediatie")
      for (y in MM) for (md in c("arrest", "cad10")) M[[length(M) + 1]] <- safe(mediation(y, md, x, a1), "mediatie") }
    M <- rbindlist(M); if (nrow(M)) { out <- c(out, "MEDIATIE (g-computatie; risicoverschil in %-punt; aandeel = indirect / totaal, alleen als het totale effect significant is)", pr(M), ""); write_out(M, SUB, paste0("M_mediatie_", tag))
      K("MEDIATIE (diep of mild vs matig -> mediator -> uitkomst; %-punt; aandeel gemedieerd %)", pr(M[, .(Uitkomst, Contrast, Mediator, n, `Totaal %-punt`, `Indirect %-punt`, `Aandeel gemedieerd %`)])) } }
  K("")
}
DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek")
DS <- if (nrow(DG)) DG[, .N, by = Type][order(-N)] else data.table(Type = "geen meldingen", N = 0L)
kern <- c(kern, "DIAGNOSTIEK (volledig: diagnostiek.csv)", pr(DS))
f_out <- file.path(out_dir(SUB), "overzicht_temperatuur_vragen.txt"); f_kern <- file.path(out_dir(SUB), "kern_temperatuur_vragen.txt")
writeLines(c(out, "DIAGNOSTIEK", pr(DS)), f_out); writeLines(kern, f_kern)
cat(kern, sep = "\n")
cat("\nKLAAR. Kerntabellen (hierboven):", normalizePath(f_kern), "\n  Volledige uitvoer:", normalizePath(f_out), "\n  CSV-bestanden in:", normalizePath(out_dir(SUB)), "\n")
