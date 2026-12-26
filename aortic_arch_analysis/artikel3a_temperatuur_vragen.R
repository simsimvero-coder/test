# =============================================================================
# artikel3a_temperatuur_vragen.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, non-acute (D1). ALL ANALYSES EXPLORATORY.
# Research question: among patients undergoing non-acute aortic arch surgery with hypothermic circulatory arrest, what is the
# association between nadir temperature and operative mortality and major morbidity, and does it vary with the duration of
# arrest? Is deep hypothermia (<=20 C) associated with worse outcomes than moderate or mild hypothermia, and to what extent is
# this association mediated by postoperative complications?
# Populations (each for 2013-2024 and 2018-2024):
#   PRIMARY      non-acute arch operations WITH circulatory arrest (nadir temperature during arrest)
#   SENSITIVITY  idem, without concomitant CABG/valve surgery
#   SECONDARY    all non-acute arch operations with and without arrest: pooled models + arrest (yes/no) as main effect;
#                temperature x arrest interaction
# Primary outcomes: operative mortality (in-hospital or 30 days) and major morbidity or mortality (operative mortality, stroke,
# renal failure, GI complication, ventilation >24 h, intervention for bleeding/tamponade). Secondary: in-hospital, 30-day and
# 1-year mortality, MMM with in-hospital mortality (sensitivity), renal failure, GI, any stroke, stroke with residual deficit,
# ventilation >24 h, intervention for bleeding/tamponade within 30 days (incl. percutaneous), delirium (from 2022).
# Temperature classes (Yan et al., Ann Cardiothorac Surg 2013;2:163-8): deep <=20 (profound <=14 also separately), moderate
# 20.1-28 (low-moderate 20.1-24, high-moderate 24.1-28), mild 28.1-34 C; >34 C not analysed.
# ADJUSTMENT (as requested): age, sex, EuroSCORE II (logit), previous cardiac surgery ONLY.
#   Main inference: cluster-robust CR2 by centre (Satterthwaite df; HTZ tests). CR2 corrects the standard errors for clustering;
#   it does NOT adjust for differences between centres. Sensitivity: model-based SE; random intercept per centre (lme4);
#   + centre as fixed effect (within-centre comparison); + operation year; + duration of arrest (spline, as Seese et al.; risk of
#   over-adjustment); + duration + centre fixed (Seese-like, within centres).
# U-curve: restricted cubic spline 18-34 C (4 knots). Lowest-risk temperature searched per 0.2 C within the supported range
#   (>= 20 patients and >= 3 events and >= 3 non-events within +-1 C); 95% interval by cluster bootstrap refitting the whole
#   spline model (knots included) for the primary outcomes, by 1000 coefficient draws otherwise. Bottom of the U: (a) not
#   significantly worse than the lowest risk; (b) equivalent within a margin of 20% of the lowest risk (TOST, 90% CI).
# Duration of arrest = EFFECT MODIFIER (not a mediator, not a confounder; temperature and duration are decided together, so
#   adjustment for observed duration could over-adjust). Temperature spline x duration (linear; tensor spline as sensitivity),
#   standardised risk curves and lowest-risk temperature at 15/30/45/60 min; <=30 vs >30 min. Interpretation: differences in
#   the temperature-risk association at different observed durations, not causal.
# Attributable fraction of mortality per complication (g-computation). Mediation (g-computation, natural effects) of deep vs
#   moderate and mild vs moderate ONLY via postoperative complications: each separately, all jointly (joint multiple-mediator;
#   the order is a model factorisation, not a clinical time order), and with
#   exposure-mediator interaction as sensitivity. Arrest and duration are not mediators. The timing of complications relative
#   to death is not recorded and centre/year are not adjusted for: attributable fractions and mediation are exploratory
#   model-based estimates, not proven causal effects.
# Centre bootstrap: 1000 replicates for the primary outcomes, 200 otherwise (marked exploratory); every drawn copy of a centre
#   gets its own bootstrap centre ID. Cerebral perfusion strategy is not recorded for non-acute surgery (not analysed).
# Complete case, no imputation; included vs excluded patients compared. Output: results/complete_case/paper3a_temperatuur_vragen/
# Run: source(file.choose()) and choose this file. Then show the results in parts with toon_temperatuur_vragen.R.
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
NB_OPT <- getOption("a3v.nboot")                                   # test option only (overrides both)
NBOOT_P <- if (is.numeric(NB_OPT)) NB_OPT else 1000               # centre bootstrap, primary outcomes
NBOOT_S <- if (is.numeric(NB_OPT)) NB_OPT else 200                # centre bootstrap, other outcomes and mediation (exploratory)
NDRAW <- 1000; MIN_SUP <- 20; MIN_EV <- 3; HERC_MIN <- 5; EQ_REL <- 0.20
DUR_AT <- c(15, 30, 45, 60); DUR_WIN <- 15; DUR_CUT <- 30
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
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)), jaar_c = year - 2018L)]
# arrest recoding as in all paper-3a runs since 20-12: arrest 'no' with recorded duration > 5 min counted as arrest 'yes'
d0[, herc := as.integer(arrest %in% 0L & !is.na(ca_min) & ca_min > HERC_MIN)]; N_HERC <- d0[, .(n = sum(herc), c = uniqueN(centrum[herc == 1]))]
d0[herc == 1L, arrest := 1L]
d0[, cadur := fifelse(arrest %in% 1L & !is.na(ca_min) & ca_min > 0, as.numeric(ca_min), NA_real_)]   # duration, arrest patients only
d0[, dur30 := fifelse(is.na(cadur), NA_integer_, as.integer(cadur > DUR_CUT))]
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
if ("delirium" %in% names(d0)) d0[, delier := fifelse(year >= 2022L, suppressWarnings(as.integer(as.character(delirium))), NA_integer_)]
STK <- if ("stroke_comp" %in% names(d0)) "stroke_comp" else "stroke_def"        # stroke in the composite (CONFIG: any stroke)
if (!"stroke_any" %in% names(d0) && "stroke_comp" %in% names(d0) && identical(CONFIG$composite_stroke, "any")) d0[, stroke_any := stroke_comp]
compo <- function(cols) { m <- as.matrix(d0[, cols, with = FALSE]); apply(m, 1, function(r) if (any(r == 1, na.rm = TRUE)) 1L else if (anyNA(r)) NA_integer_ else 0L) }
d0[, operm := compo(c("dzh", "d30"))]   # operative mortality = in-hospital OR 30-day death
C2 <- c("operm", STK, "renal", "gi", "vent24", "rethor"); C2zh <- c("dzh", STK, "renal", "gi", "vent24", "rethor")
if (all(C2 %in% names(d0))) d0[, `:=`(comp_mmm = compo(C2), comp_mmm_zh = compo(C2zh))]
d0[, tcat3 := fcase(temp_min <= 20, "diep", temp_min <= 28, "matig", temp_min <= 34, "mild", default = NA_character_)]
d0[, tcat4 := fcase(temp_min <= 20, "diep", temp_min <= 24, "laag-matig", temp_min <= 28, "hoog-matig", temp_min <= 34, "mild", default = NA_character_)]
d0[, tcat5 := fcase(temp_min <= 14, "profound", temp_min <= 20, "diep 14.1-20", temp_min <= 28, "matig", temp_min <= 34, "mild", default = NA_character_)]
d0[, `:=`(tcat3 = factor(tcat3, c("diep", "matig", "mild")), tcat4 = factor(tcat4, c("diep", "laag-matig", "hoog-matig", "mild")),
          tcat5 = factor(tcat5, c("profound", "diep 14.1-20", "matig", "mild")))]
OUTS <- c(operm = "Operatieve sterfte (ziekenhuis of 30 dagen)", comp_mmm = "Major morbidity or mortality (met operatieve sterfte)",
          dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", comp_mmm_zh = "Major morbidity or mortality (met ziekenhuissterfte; gevoeligheid)",
          renal = "Nierfalen", gi = "Gastro-intestinale complicatie", stroke_any = "Beroerte (elk)", stroke_def = "Beroerte met restverschijnselen",
          vent24 = "Beademing >24 uur", rethor = "Interventie voor bloeding/tamponade binnen 30 dagen (incl. percutaan)", delier = "Delier (operaties vanaf 2022)")
OUTS <- OUTS[names(OUTS) %in% names(d0)]
PRIM <- intersect(c("operm", "comp_mmm"), names(OUTS)); SEC1 <- intersect(c("dzh", "d30", "d1y", "comp_mmm_zh"), names(OUTS))
MEDS <- intersect(c("rethor", STK, "renal", "gi", "vent24"), names(d0))   # order = model factorisation in the joint mediation, not a clinical time order
CNAME <- c(renal = "nierfalen", rethor = "bloeding/tamponade", stroke_comp = "beroerte", stroke_def = "beroerte", gi = "GI-complicatie", vent24 = "beademing >24 u")
COVS <- c("age10", "female", "logit_es2", "redo")
D1Y_LAST <- CONFIG$d1y_last_year; P1 <- max(CONFIG$study_years); P0S <- c(min(CONFIG$study_years), 2018L)
TG <- 18:34; FG <- seq(18, 34, by = 0.2); FREFS <- c("18", "20", "22", "24", "26", "28", "30", "laagste")
POPS <- list(list(lab = "PRIMAIR: NON-ACUUT, ALLE BOOGOPERATIES MET CIRCULATIESTILSTAND", tag = "prim_stilstand", sel = quote(arrest %in% 1L), int = c("dur", "conc"), med = TRUE),
             list(lab = "SENSITIVITEIT: NON-ACUUT, BOOG ZONDER GELIJKTIJDIGE CABG/KLEP, MET CIRCULATIESTILSTAND", tag = "sens_iso_stilstand", sel = quote(arrest %in% 1L & conc == 0L), int = "dur", med = TRUE),
             list(lab = "SECUNDAIR: NON-ACUUT, ALLE BOOGOPERATIES MET EN ZONDER CIRCULATIESTILSTAND", tag = "sec_alle", sel = quote(!is.na(arrest)), int = "arrest", med = FALSE, adj_arrest = TRUE))
if (isTRUE(getOption("a3v.quick"))) { POPS <- POPS[if (is.numeric(getOption("a3v.pops"))) getOption("a3v.pops") else 1]; P0S <- P0S[1] }   # test options only

# ---- helpers -----------------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
f2 <- function(e, lo, hi) ifelse(is.na(e) | !is.finite(lo) | !is.finite(hi) | abs(e) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf("%.2f (%.2f-%.2f)", exp(e), exp(lo), exp(hi)))
fpo <- function(p, e, lo, hi) ifelse(f2(e, lo, hi) == "niet schatbaar", "-", fp(p))   # no p-value when the OR is not estimable
pct <- function(e, lo, hi) sprintf("%.1f (%.1f-%.1f)", 100 * e, 100 * lo, 100 * hi)
pnum <- function(z) suppressWarnings(as.numeric(sub("<", "", sub(" .*", "", z))))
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
TKN <- function(t) as.numeric(quantile(t, c(.05, .35, .65, .95)))
# centre bootstrap sample: every drawn copy of a centre gets its own bootstrap centre ID
cboot <- function(sp, cen) { s <- sample(cen, replace = TRUE); zz <- unname(sp[s]); names(zz) <- seq_along(zz)
  z <- rbindlist(zz, idcol = "bk"); z[, centrum := factor(paste0("boot_", bk, "_", centrum))]; z }
# support: >= MIN_SUP patients and >= MIN_EV events and non-events within +-1 C of each grid temperature
support <- function(t, y, grid) vapply(grid, function(g) { w <- abs(t - g) <= 1; n <- sum(w); e <- sum(y[w] == 1); n >= MIN_SUP && e >= MIN_EV && (n - e) >= MIN_EV }, logical(1))
fitg <- function(f, x) { m <- withCallingHandlers(glm(as.formula(f), binomial, x),
    warning = function(w) { diag_add("waarschuwing glm", paste(conditionMessage(w), "|", f)); invokeRestart("muffleWarning") })
  if (!isTRUE(m$converged)) diag_add("niet geconvergeerd", f); m }
# Model fit for one inference variant: "cr2" (cluster-robust CR2 by centre; Satterthwaite / HTZ; main), "naief" (model-based SE;
# normal), "ri" (random intercept per centre, lme4::glmer; Wald, normal; risks for an average centre). Returns b and V.
HAS_LME4 <- requireNamespace("lme4", quietly = TRUE)
fitv <- function(f, x, inf) { m <- fitg(f, x)
  if (inf == "ri") { if (!HAS_LME4) return(NULL)
    g <- tryCatch(withCallingHandlers(suppressMessages(lme4::glmer(as.formula(paste(f, "+ (1 | centrum)")), family = binomial, data = x, control = lme4::glmerControl(optimizer = "bobyqa"))),
                  warning = function(w) { diag_add("waarschuwing glmer", paste(conditionMessage(w), "|", f)); invokeRestart("muffleWarning") }),
                  error = function(e) { diag_add("glmer mislukt", conditionMessage(e)); NULL })
    if (is.null(g)) return(NULL); b <- lme4::fixef(g); V <- as.matrix(vcov(g)); dimnames(V) <- list(names(b), names(b))
    return(list(m = m, b = b, V = V, inf = inf)) }
  b <- coef(m); ok <- names(b)[!is.na(b)]
  vc <- if (inf == "cr2") tryCatch(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2"), error = function(e) { diag_add("CR2 mislukt", conditionMessage(e)); NULL }) else NULL
  V <- if (inf == "cr2") { if (is.null(vc)) return(NULL); as.matrix(vc) } else vcov(m)
  list(m = m, b = b[ok], V = V[ok, ok, drop = FALSE], inf = inf, vc = vc) }   # vc: CR2 object, computed once and reused
qdf <- function(F, x) if (F$inf == "cr2") nlevels(droplevels(x$centrum)) - 1 else Inf
waldp <- function(b, V, idx) { idx <- idx[idx %in% names(b)]; if (!length(idx)) return(NA_real_)
  tryCatch(as.numeric(pchisq(t(b[idx]) %*% solve(V[idx, idx, drop = FALSE]) %*% b[idx], length(idx), lower.tail = FALSE)), error = function(e) NA_real_) }
htz <- function(F, x, idx) { idx <- idx[idx %in% names(F$b)]; if (!length(idx)) return("-")
  if (F$inf != "cr2") return(sprintf("%s (Wald)", fp(waldp(F$b, F$V, idx))))
  w <- tryCatch(clubSandwich::Wald_test(F$m, constraints = clubSandwich::constrain_zero(idx), vcov = F$vc, test = "HTZ"),
                error = function(e) { diag_add("HTZ mislukt", conditionMessage(e)); NULL })
  if (is.null(w) || !is.finite(as.numeric(w$p_val[1]))) { p <- waldp(F$b, F$V, idx); return(if (is.na(p)) "-" else sprintf("%s (Wald-CR2)", fp(p))) }
  sprintf("%s (df %.1f)", fp(as.numeric(w$p_val[1])), as.numeric(w$df_denom[1])) }
# contrasts W (rows; columns = coefficient names): log-OR, CI and p (CR2: Satterthwaite df, fallback centres - 1; otherwise normal)
lcon <- function(F, x, W) { b <- F$b; ok <- names(b); m <- F$m
  C <- matrix(0, nrow(W), length(ok), dimnames = list(rownames(W), ok)); cm <- intersect(colnames(W), ok); C[, cm] <- W[, cm, drop = FALSE]
  e <- as.numeric(C %*% b); se <- sqrt(pmax(diag(C %*% F$V %*% t(C)), 0)); df <- rep(qdf(F, x), nrow(C))
  if (F$inf == "cr2") { bf <- coef(m); Cf <- matrix(0, nrow(C), length(bf), dimnames = list(rownames(C), names(bf))); Cf[, ok] <- C
    lc <- tryCatch(clubSandwich::linear_contrast(m, vcov = F$vc, contrasts = Cf, test = "Satterthwaite"), error = function(e) NULL)
    if (!is.null(lc) && "df" %in% names(lc)) { d2 <- as.numeric(lc$df); bad <- !is.finite(d2) | d2 < 1; df[!bad] <- d2[!bad]
      if (any(bad)) diag_add("Satterthwaite-df ongeldig; centra - 1 gebruikt", paste(rownames(C)[bad], collapse = ", ")) } else diag_add("Satterthwaite mislukt; centra - 1 gebruikt", paste(rownames(C), collapse = ", ")) }
  q <- qt(.975, df); data.table(con = rownames(C), e = e, lo = e - q * se, hi = e + q * se, p = 2 * pt(-abs(e / se), df), df = df) }
# standardised risk with exposure fixed (list of newdata), delta method
mmx <- function(F, z) model.matrix(delete.response(terms(F$m)), z, xlev = F$m$xlevels)[, names(F$b), drop = FALSE]
stdrisk <- function(F, nd, x) { df <- qdf(F, x); q <- qt(.975, df)
  P <- lapply(nd, function(z) { X <- mmx(F, z); p <- plogis(as.numeric(X %*% F$b)); list(r = mean(p), g = colMeans(X * (p * (1 - p)))) })
  list(R = rbindlist(lapply(seq_along(P), function(i) { r <- P[[i]]$r; s <- sqrt(as.numeric(t(P[[i]]$g) %*% F$V %*% P[[i]]$g)); sl <- s / (r * (1 - r))
         data.table(i = i, r = r, lo = plogis(qlogis(r) - q * sl), hi = plogis(qlogis(r) + q * sl)) })),
       D = function(i, j) { d <- P[[i]]$r - P[[j]]$r; g <- P[[i]]$g - P[[j]]$g; s <- sqrt(as.numeric(t(g) %*% F$V %*% g))
         data.table(d = d, lo = d - q * s, hi = d + q * s, p = 2 * pt(-abs(d / s), df)) }) }
# standardised risk on a grid where the columns gc of the design are set to the rows of DG for every patient (fast, exact)
gridrisk <- function(F, X, gc, DG) { b <- F$b; ns <- setdiff(names(b), gc)
  l0 <- as.numeric(X[, ns, drop = FALSE] %*% b[ns]); cs <- as.numeric(DG[, gc, drop = FALSE] %*% b[gc])
  P <- plogis(outer(l0, cs, "+")); W <- P * (1 - P); G <- matrix(0, nrow(DG), length(b), dimnames = list(NULL, names(b)))
  G[, ns] <- t(crossprod(X[, ns, drop = FALSE], W)) / nrow(X); G[, gc] <- DG[, gc, drop = FALSE] * colMeans(W)
  list(r = colMeans(P), G = G) }
# mean over patients of plogis(l0 + c) for many c: patients binned on l0 (NBIN groups of equal size; error negligible, much faster)
NBIN <- 250
binmean <- function(l0) { n <- length(l0); if (n <= NBIN) return(list(m = l0, w = rep(1 / n, n))); o <- sort(l0); g <- ceiling(seq_len(n) * NBIN / n)
  cnt <- tabulate(g, NBIN); list(m = as.numeric(rowsum(o, g)) / cnt, w = cnt / n) }
stdmean <- function(l0, cs) { b <- binmean(l0); as.numeric(crossprod(b$w, plogis(outer(b$m, cs, "+")))) }
cholish <- function(V) tryCatch(chol(V), error = function(e) { ev <- eigen(V, symmetric = TRUE); t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nrow(V))) })
# lowest-risk temperature per coefficient draw, for each grid design in DGL (same draws -> differences between designs)
sim_low <- function(F, X, gc, DGL, ts) { Bd <- sweep(matrix(rnorm(length(F$b) * NDRAW), NDRAW) %*% cholish(F$V), 2, F$b, "+"); colnames(Bd) <- names(F$b)
  ns <- setdiff(names(F$b), gc); L0 <- X[, ns, drop = FALSE] %*% t(Bd[, ns, drop = FALSE])
  sapply(seq_along(DGL), function(k) { if (!any(ts[[k]])) return(rep(NA_real_, NDRAW)); CS <- DGL[[k]][ts[[k]], gc, drop = FALSE] %*% t(Bd[, gc, drop = FALSE])
    vapply(seq_len(NDRAW), function(d) FG[ts[[k]]][which.min(stdmean(L0[, d], CS[, d]))], numeric(1)) }) }
# bottom of the U on the fine grid (supported points): contiguous range around the lowest-risk temperature that is (a) not
# significantly worse (p >= .05) and (b) equivalent within EQ_REL x lowest risk (TOST: 90% CI of the risk difference within +-margin)
bottoms <- function(R, V, sup, df) { if (!any(sup)) return(list(low = NA, ns = "-", eq = "-", eqr = NULL, marg = NA))
  j <- which(sup)[which.min(R$r[sup])]; d <- R$r - R$r[j]; gd <- sweep(R$G, 2, R$G[j, ], "-"); se <- sqrt(pmax(rowSums((gd %*% V) * gd), 0))
  p <- ifelse(se > 0, 2 * pt(-abs(d / se), df), 1); m <- EQ_REL * R$r[j]; q <- qt(.95, df); eqv <- (d + q * se) < m & (d - q * se) > -m
  run <- function(ok) { ok <- ok & sup; ok[j] <- TRUE; a <- j; b <- j; while (a > 1 && ok[a - 1]) a <- a - 1; while (b < length(ok) && ok[b + 1]) b <- b + 1; c(FG[a], FG[b]) }
  rn <- run(p >= .05); re <- run(eqv)
  list(low = FG[j], rlow = R$r[j], ns = sprintf("%.1f-%.1f C", rn[1], rn[2]), eq = if (re[1] == re[2]) sprintf("alleen %.1f C", re[1]) else sprintf("%.1f-%.1f C", re[1], re[2]),
       eqr = re, marg = 100 * m) }
odat <- function(x, v) { x <- x[!is.na(get(v))]; if (v == "d1y") x <- x[year <= D1Y_LAST]; x[, centrum := droplevels(centrum)]; x }
nev <- function(x, v) sprintf("%d pt, %d events, %d centra", nrow(x), sum(x[[v]] == 1), uniqueN(x$centrum))
qint <- function(z) { z <- z[is.finite(z)]; if (length(z) < 10) return(c(NA, NA)); as.numeric(quantile(z, c(.025, .975))) }

# ---- inclusion: included versus excluded (complete case) --------------------------------------------------
inex <- function(xa, ok) {
  if (all(ok)) return(data.table(Kenmerk = "geen uitgesloten patienten", Geincludeerd = sprintf("n = %d", nrow(xa)), Uitgesloten = "n = 0", p = "-"))
  g <- ok; es <- 100 * plogis(xa$logit_es2)
  cont <- function(v, lab, med) { a <- v[g]; b <- v[!g]; if (sum(!is.na(b)) < 3) return(data.table(Kenmerk = lab, Geincludeerd = "-", Uitgesloten = "onbekend", p = "-"))
    s <- function(z) if (med) sprintf("%.1f (%.1f-%.1f)", median(z, na.rm = TRUE), quantile(z, .25, na.rm = TRUE), quantile(z, .75, na.rm = TRUE)) else sprintf("%.1f (%.1f)", mean(z, na.rm = TRUE), sd(z, na.rm = TRUE))
    p <- tryCatch(if (med) wilcox.test(a, b)$p.value else t.test(a, b)$p.value, error = function(e) NA)
    data.table(Kenmerk = lab, Geincludeerd = s(a), Uitgesloten = sprintf("%s [ontbr. %d]", s(b), sum(is.na(b))), p = fp(p)) }
  bin <- function(v, lab) { a <- v[g]; b <- v[!g]; if (sum(!is.na(b)) < 3) return(data.table(Kenmerk = lab, Geincludeerd = "-", Uitgesloten = "onbekend", p = "-"))
    tb <- table(factor(c(rep("i", sum(!is.na(a))), rep("u", sum(!is.na(b)))), c("i", "u")), factor(c(a[!is.na(a)], b[!is.na(b)]), c(0, 1)))
    p <- tryCatch(if (min(suppressWarnings(chisq.test(tb))$expected) < 5) fisher.test(tb)$p.value else chisq.test(tb)$p.value, error = function(e) NA)
    data.table(Kenmerk = lab, Geincludeerd = sprintf("%.1f%%", 100 * mean(a == 1, na.rm = TRUE)), Uitgesloten = sprintf("%.1f%% [ontbr. %d]", 100 * mean(b == 1, na.rm = TRUE), sum(is.na(b))), p = fp(p)) }
  rbind(data.table(Kenmerk = "n", Geincludeerd = as.character(sum(g)), Uitgesloten = as.character(sum(!g)), p = "-"),
        cont(xa$age, "Leeftijd, gemiddelde (SD)", FALSE), bin(xa$female, "Vrouw"), bin(xa$redo, "Eerdere hartchirurgie"),
        cont(es, "EuroSCORE II %, mediaan (IQR)", TRUE), bin(xa$conc, "Gelijktijdige CABG/klep"), bin(xa$arrest, "Circulatiestilstand"),
        cont(xa$temp_min, "Nadirtemperatuur C, mediaan (IQR)", TRUE), cont(as.numeric(xa$year), "Operatiejaar, mediaan (IQR)", TRUE),
        bin(xa$operm, "Operatieve sterfte"), if ("comp_mmm" %in% names(xa)) bin(xa$comp_mmm, "MMM") else NULL) }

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
  P <- rbindlist(lapply(seq_len(nrow(pairs)), function(r) { d <- S$D(pairs[r, 1], pairs[r, 2]); data.table(Vergelijking = O$con[r], OR = f2(O$e[r], O$lo[r], O$hi[r]), p = fpo(O$p[r], O$e[r], O$lo[r], O$hi[r]),
         `Risicoverschil %-punt` = sprintf("%.1f (%.1f tot %.1f)", 100 * d$d, 100 * d$lo, 100 * d$hi), `p RV` = fp(d$p)) }))
  list(R = R[, .(Klasse, `n (events, ruw %)` = ruw, `Gestandaardiseerd risico %` = st)], P = P, glob = htz(F, x, grep(paste0("^", fac), names(F$b), value = TRUE)), n = nev(x, v)) }

# ---- U: restricted cubic spline over 18-34 C -------------------------------------------------------------
# nb > 0: 95% interval of the lowest-risk temperature by cluster bootstrap refitting the whole spline model (knots re-estimated)
boot_low <- function(v, x, cv, supf, nb) { cen <- levels(droplevels(x$centrum)); sp <- split(x, droplevels(x$centrum)); ts <- FG[supf]
  replicate(nb, tryCatch({ z <- cboot(sp, cen); kn <- TKN(z$temp_min); B <- rcs_basis(z$temp_min, kn)
    m <- suppressWarnings(glm.fit(cbind(1, B, as.matrix(z[, cv, with = FALSE])), z[[v]], family = binomial())); b <- m$coefficients
    if (!m$converged || anyNA(b)) NA_real_ else { k <- ncol(B); l0 <- as.numeric(cbind(1, as.matrix(z[, cv, with = FALSE])) %*% b[-(2:(k + 1))])
      cs <- as.numeric(rcs_basis(ts, kn) %*% b[2:(k + 1)]); ts[which.min(stdmean(l0, cs))] } }, error = function(e) NA_real_)) }
ucurve <- function(v, x, cv, fe, inf = "cr2", nb = 0) {
  x <- x[temp_min >= 18 & temp_min <= 34]; if (sum(x[[v]] == 1) < 10) return(NULL)
  kn <- TKN(x$temp_min); B <- rcs_basis(x$temp_min, kn); x <- cbind(x, B); spn <- colnames(B)
  f <- paste(v, "~", paste(c(spn, cv, if (fe) "centrum"), collapse = " + ")); F <- fitv(f, x, inf); if (is.null(F)) return(NULL)
  BG <- rcs_basis(TG, kn); sup <- support(x$temp_min, x[[v]], TG); supf <- support(x$temp_min, x[[v]], FG); df <- qdf(F, x)
  nd <- lapply(seq_along(TG), function(i) { z <- copy(x); for (j in spn) z[, (j) := BG[i, j]]; z }); S <- stdrisk(F, nd, x)
  mk <- function(ref) { W <- matrix(0, length(TG), length(F$b), dimnames = list(paste(TG, "vs", ref), names(F$b)))
    W[, spn] <- sweep(BG, 2, BG[TG == ref, ], "-"); W <- W[TG != ref, , drop = FALSE]; lcon(F, x, W) }
  O18 <- mk(18); O24 <- mk(24)
  Wp <- matrix(0, length(TG) - 1, length(F$b), dimnames = list(paste(TG[-1], "vs", TG[-length(TG)]), names(F$b)))
  Wp[, spn] <- BG[-1, , drop = FALSE] - BG[-length(TG), , drop = FALSE]; Op <- lcon(F, x, Wp)
  RA <- rbindlist(lapply(as.integer(FREFS[FREFS != "laagste"]), function(r) { o <- mk(r)
    data.table(Referentie = paste(r, "C"), `T (C)` = as.integer(sub(" vs.*", "", o$con)), OR = f2(o$e, o$lo, o$hi), p = fpo(o$p, o$e, o$lo, o$hi), sign = o$p < .05 & f2(o$e, o$lo, o$hi) != "niet schatbaar") }))
  EX <- NULL
  if (sum(sup) >= 2) { ts <- TG[sup]; rs <- S$R$r[sup]; tmax_r <- ts[which.max(rs)]; tmin_r <- ts[which.min(rs)]
    We <- matrix(0, 2, length(F$b), dimnames = list(c(sprintf("hoogste vs laagste temperatuur (%d vs %d C)", max(ts), min(ts)),
                                                          sprintf("temperatuur met hoogste vs laagste risico (%d vs %d C)", tmax_r, tmin_r)), names(F$b)))
    We[1, spn] <- BG[TG == max(ts), ] - BG[TG == min(ts), ]; We[2, spn] <- BG[TG == tmax_r, ] - BG[TG == tmin_r, ]
    oe <- lcon(F, x, We); d1 <- S$D(which(TG == max(ts)), which(TG == min(ts))); d2 <- S$D(which(TG == tmax_r), which(TG == tmin_r))
    EX <- data.table(Vergelijking = oe$con, OR = f2(oe$e, oe$lo, oe$hi), p = fpo(oe$p, oe$e, oe$lo, oe$hi),
                     `Risicoverschil %-punt` = sprintf("%.1f (%.1f tot %.1f)", 100 * c(d1$d, d2$d), 100 * c(d1$lo, d2$lo), 100 * c(d1$hi, d2$hi)), `p RV` = fp(c(d1$p, d2$p))) }
  # lowest-risk temperature per 0.2 C and the bottom of the U
  X <- mmx(F, x); BF <- rcs_basis(FG, kn); RF <- gridrisk(F, X, spn, BF); BT <- bottoms(RF, F$V, supf, df); lownum <- BT$low; lowi <- "-"
  if (is.finite(lownum)) {
    if (nb > 0) { bl <- boot_low(v, x, cv, supf, nb); ci <- qint(bl); meth <- sprintf("clusterbootstrap %d repl., %d mislukt", nb, sum(!is.finite(bl))); fr <- bl[is.finite(bl)] }
    else { sl <- sim_low(F, X, spn, list(BF), list(supf))[, 1]; ci <- qint(sl); meth <- sprintf("%d trekkingen", NDRAW); fr <- sl }
    lowi <- sprintf("%.1f C (95%% interval %.1f-%.1f C; %s; %.0f%% aan rand)", lownum, ci[1], ci[2], meth, 100 * mean(fr %in% range(FG[supf]))) }
  R <- data.table(`T (C)` = TG, n_pm1 = sapply(TG, function(t) sum(abs(x$temp_min - t) <= 1)), ondersteund = ifelse(sup, "ja", "nee"), `Risico %` = pct(S$R$r, S$R$lo, S$R$hi),
                  `OR vs 18` = c("ref", f2(O18$e, O18$lo, O18$hi)), `p vs 18` = c("-", fpo(O18$p, O18$e, O18$lo, O18$hi)))
  R <- merge(R, data.table(`T (C)` = TG[TG != 24], `OR vs 24` = f2(O24$e, O24$lo, O24$hi), `p vs 24` = fpo(O24$p, O24$e, O24$lo, O24$hi)), by = "T (C)", all.x = TRUE); R[is.na(`OR vs 24`), `:=`(`OR vs 24` = "ref", `p vs 24` = "-")]
  R <- merge(R, data.table(`T (C)` = TG[-1], `OR vs vorige graad` = f2(Op$e, Op$lo, Op$hi), `p vs vorige` = fpo(Op$p, Op$e, Op$lo, Op$hi)), by = "T (C)", all.x = TRUE)
  R[is.na(`OR vs vorige graad`), `:=`(`OR vs vorige graad` = "-", `p vs vorige` = "-")]
  first_lower <- { s <- TG[-1][O18$hi < 0 & sup[-1]]; if (length(s)) sprintf("%d C", min(s)) else "geen" }
  bb <- F$b[spn]; VB <- F$V[spn, spn]; qf <- qt(.975, df)
  crv <- function(D) { se <- sqrt(pmax(rowSums((D %*% VB) * D), 0)); e <- as.numeric(D %*% bb); data.table(t = FG, or = exp(e), lo = exp(e - qf * se), hi = exp(e + qf * se), sup = supf) }
  CVL <- lapply(FREFS, function(r) { rr <- if (r == "laagste") lownum else as.numeric(r); if (!is.finite(rr)) return(NULL); crv(sweep(BF, 2, rcs_basis(rr, kn)[1, ], "-")) }); names(CVL) <- FREFS
  CVL$helling <- crv(rcs_deriv(FG, kn))   # OR per 1 C warmer at each temperature (local slope)
  list(R = R, RA = RA, EX = EX, curves = CVL, lownum = lownum, glob = htz(F, x, spn), nl = htz(F, x, spn[-1]), knots = paste(sprintf("%.1f", kn), collapse = "/"),
       low = lowi, flat = BT$ns, eq = BT$eq, eqr = BT$eqr, marg = BT$marg, first_lower = first_lower, n = nev(x, v)) }

# ---- I: effect modification of the temperature curve (duration of arrest, arrest yes/no, concomitant surgery) ----------
# type "dur": spline(temp) + spline(duration, 3 knots) + spline(temp) x duration (linear; tensor = x both duration columns);
# "arrest"/"conc"/"dur30": spline(temp) * modifier. Standardised risk per 0.2 C with the modifier set for everyone.
IMOD <- list(dur = "duur circulatiestilstand", dur30 = "duur <=30 vs >30 min", arrest = "circulatiestilstand ja/nee", conc = "gelijktijdige CABG/klep")
ilab <- function(type, a) switch(type, dur = sprintf("%d min", a), dur30 = c("<=30 min", ">30 min")[a + 1], arrest = c("zonder stilstand", "met stilstand")[a + 1], conc = c("zonder CABG/klep", "met CABG/klep")[a + 1])
inter <- function(v, x, type, tensor = FALSE, sim = TRUE) {
  x <- x[temp_min >= 18 & temp_min <= 34]; if (type %in% c("dur", "dur30")) x <- x[!is.na(cadur)]
  if (sum(x[[v]] == 1) < 20) return(NULL); x <- copy(x)
  kn <- TKN(x$temp_min); B <- rcs_basis(x$temp_min, kn); spn <- colnames(B); x[, (spn) := as.data.table(B)]
  if (type == "dur") { dk <- as.numeric(quantile(x$cadur, c(.1, .5, .9))); D <- rcs_basis(x$cadur, dk, "du"); mc <- colnames(D); x[, (mc) := as.data.table(D)]
    ic <- if (tensor) mc else mc[1]; at <- DUR_AT
  } else { x[, mm := as.numeric(get(type))]; if (min(table(factor(x$mm, 0:1))) < 30) return(NULL); mc <- ic <- "mm"; at <- 0:1 }
  icols <- character(0); for (s in spn) for (m in ic) { nm <- paste0("i_", s, "_", m); x[, (nm) := get(s) * get(m)]; icols <- c(icols, nm) }
  f <- paste(v, "~", paste(c(spn, mc, icols, COVS), collapse = " + ")); F <- fitv(f, x, "cr2"); if (is.null(F)) return(NULL)
  gc <- intersect(c(spn, mc, icols), names(F$b)); X <- mmx(F, x); BF <- rcs_basis(FG, kn); df <- qdf(F, x)
  DGL <- lapply(at, function(a) { mv <- if (type == "dur") rcs_basis(a, dk, "du")[1, ] else c(mm = a)
    DG <- matrix(0, length(FG), length(c(spn, mc, icols)), dimnames = list(NULL, c(spn, mc, icols))); DG[, spn] <- BF
    for (m in mc) DG[, m] <- mv[[m]]; for (s in spn) for (m in ic) DG[, paste0("i_", s, "_", m)] <- BF[, s] * mv[[m]]; DG })
  SUPL <- lapply(at, function(a) { xs <- if (type == "dur") x[abs(cadur - a) <= DUR_WIN] else x[mm == a]; support(xs$temp_min, xs[[v]], FG) })
  RL <- lapply(DGL, function(DG) gridrisk(F, X, gc, DG)); BL <- lapply(seq_along(at), function(k) bottoms(RL[[k]], F$V, SUPL[[k]], df))
  SL <- if (sim) sim_low(F, X, gc, DGL, SUPL) else matrix(NA_real_, NDRAW, length(at)); q <- qt(.975, df)
  per <- rbindlist(lapply(seq_along(at), function(k) { R <- RL[[k]]; se <- sqrt(pmax(rowSums((R$G %*% F$V) * R$G), 0)) / (R$r * (1 - R$r))
    sel <- match(c(20, 24, 28), round(FG, 1)); ci <- qint(SL[, k])
    data.table(Stratum = ilab(type, at[k]), n = if (type == "dur") sum(abs(x$cadur - at[k]) <= DUR_WIN) else sum(x$mm == at[k]),
               `Laagste risico (95% int.)` = if (!is.finite(BL[[k]]$low)) "geen ondersteund bereik" else if (sim) sprintf("%.1f C (%.1f-%.1f)", BL[[k]]$low, ci[1], ci[2]) else sprintf("%.1f C", BL[[k]]$low),
               `Risico % bij laagste` = if (is.finite(BL[[k]]$low)) sprintf("%.1f", 100 * BL[[k]]$rlow) else "-", `Bodem n.s.` = BL[[k]]$ns, `Bodem equivalent` = BL[[k]]$eq,
               `Risico % 20/24/28 C` = paste(ifelse(SUPL[[k]][sel], sprintf("%.1f (%.1f-%.1f)", 100 * R$r[sel], 100 * plogis(qlogis(R$r[sel]) - q * se[sel]), 100 * plogis(qlogis(R$r[sel]) + q * se[sel])), "n.o."), collapse = " / ")) }))
  ks <- which(sapply(BL, function(z) is.finite(z$low)))
  dtxt <- if (length(ks) < 2) "verschil laagste-risicotemperatuur: niet schatbaar (te weinig strata met ondersteund bereik)" else {
    k1 <- ks[1]; k2 <- ks[length(ks)]; dci <- qint(SL[, k2] - SL[, k1])
    sprintf("verschil laagste-risicotemperatuur %s vs %s: %.1f C%s", ilab(type, at[k2]), ilab(type, at[k1]), BL[[k2]]$low - BL[[k1]]$low,
            if (sim) sprintf(" (95%% interval %.1f tot %.1f)", dci[1], dci[2]) else "") }
  curves <- lapply(seq_along(at), function(k) data.table(t = FG, r = RL[[k]]$r, sup = SUPL[[k]], s = ilab(type, at[k]), low = BL[[k]]$low))
  list(p = htz(F, x, icols), per = per, dtxt = dtxt, curves = curves, n = nev(x, v), lab = IMOD[[type]]) }
# temperature classes x modifier (binary): OR deep vs moderate and mild vs moderate per stratum, ratio of OR (interaction)
klas_int <- function(v, x, type) {
  x <- x[!is.na(tcat3) & !is.na(get(type))]; x <- copy(x); x[, `:=`(t3 = relevel(droplevels(tcat3), "matig"), mm = as.numeric(get(type)))]
  if (sum(x[[v]] == 1) < 20 || min(table(factor(x$mm, 0:1))) < 30) return(NULL)
  F <- fitv(paste(v, "~ t3 * mm +", paste(COVS, collapse = " + ")), x, "cr2"); if (is.null(F)) return(NULL)
  rows <- list(); for (k in c("diep", "mild")) { a <- paste0("t3", k); ia <- paste0(a, ":mm"); if (!all(c(a, ia) %in% names(F$b))) next
    W <- matrix(0, 3, length(F$b), dimnames = list(c(sprintf("%s vs matig, %s", k, ilab(type, 0)), sprintf("%s vs matig, %s", k, ilab(type, 1)), sprintf("%s vs matig: ratio van OR (interactie)", k)), names(F$b)))
    W[1, a] <- 1; W[2, c(a, ia)] <- 1; W[3, ia] <- 1; o <- lcon(F, x, W); rows[[k]] <- data.table(Vergelijking = o$con, OR = f2(o$e, o$lo, o$hi), p = fpo(o$p, o$e, o$lo, o$hi)) }
  rbindlist(rows) }

# ---- A: attributable fraction of mortality per complication (g-computation) --------------------------------
paf_est <- function(x, y, comps) { f <- paste(y, "~", paste(c(comps, COVS), collapse = " + ")); m <- suppressWarnings(glm(as.formula(f), binomial, x))
  p0 <- mean(predict(m, x, type = "response"))
  one <- sapply(comps, function(k) { z <- copy(x); z[, (k) := 0L]; 1 - mean(predict(m, z, type = "response")) / p0 })
  z <- copy(x); for (k in comps) z[, (k) := 0L]; c(one, alle = 1 - mean(predict(m, z, type = "response")) / p0) }
paf <- function(y, x, nb) { comps <- MEDS[MEDS != y]; x <- x[complete.cases(x[, c(y, comps, COVS), with = FALSE])]
  if (y == "d1y") x <- x[year <= D1Y_LAST]; if (sum(x[[y]] == 1) < 10) return(NULL)
  comps <- comps[sapply(comps, function(k) sum(x[[k]] == 1) >= 5)]; if (!length(comps)) return(NULL)
  est <- paf_est(x, y, comps); cen <- levels(droplevels(x$centrum)); sp <- split(x, droplevels(x$centrum))
  bt <- t(replicate(nb, tryCatch(paf_est(cboot(sp, cen), y, comps), error = function(e) rep(NA, length(est)))))
  dd <- x[get(y) == 1]
  data.table(Complicatie = c(unname(CNAME[comps]), "alle bovenstaande samen"),
             `% van overledenen met complicatie` = c(sprintf("%.1f", sapply(comps, function(k) 100 * mean(dd[[k]] == 1))), sprintf("%.1f", 100 * mean(rowSums(dd[, comps, with = FALSE] == 1) > 0))),
             `Toerekenbare fractie sterfte % (95% BI)` = sprintf("%.1f (%.1f tot %.1f)", 100 * est, 100 * apply(bt, 2, quantile, .025, na.rm = TRUE), 100 * apply(bt, 2, quantile, .975, na.rm = TRUE)),
             n = sprintf("%d pt / %d overleden; %d repl.%s", nrow(x), nrow(dd), nb, if (nb < 1000) " (exploratief)" else "")) }

# ---- M: mediation via postoperative complications (g-computation, natural effects) ----------------------------
# Joint multiple-mediator analysis. The order of MEDS is a model factorisation of the joint mediator distribution, NOT an
# established clinical time order (timing of complications is not recorded). Joint distribution under exposure a': sequential logistic models M_j ~ A + M_1..M_(j-1) + covariates, exact
# summation over all mediator combinations. inter = TRUE adds exposure x mediator terms to the outcome model (sensitivity).
med_core <- function(x, y, meds, inter) { n <- nrow(x); C <- cbind(1, as.matrix(x[, COVS, with = FALSE])); A <- x$A
  M <- as.matrix(x[, meds, with = FALSE]); Xy <- cbind(C[, 1, drop = FALSE], A = A, M, if (inter) M * A, C[, -1, drop = FALSE])
  by <- suppressWarnings(glm.fit(Xy, x[[y]], family = binomial()))$coefficients; if (anyNA(by)) stop("coefficient niet schatbaar")
  k <- length(meds); bA <- by[2]; bM <- by[2 + seq_len(k)]; bI <- if (inter) by[2 + k + seq_len(k)] else rep(0, k); bC <- by[c(1, (length(by) - length(COVS) + 1):length(by))]
  bm <- lapply(seq_len(k), function(j) { b <- suppressWarnings(glm.fit(cbind(C[, 1], A, M[, seq_len(j - 1), drop = FALSE], C[, -1, drop = FALSE]), M[, j], family = binomial()))$coefficients
    if (anyNA(b)) stop("mediatormodel niet schatbaar"); b })
  cmb <- as.matrix(expand.grid(rep(list(0:1), k))); K <- nrow(cmb); lcy <- as.numeric(C %*% bC)
  pY <- function(a) plogis(outer(lcy, as.numeric(bA * a + cmb %*% bM + a * cmb %*% bI), "+"))
  pM <- function(a) { Pr <- matrix(1, n, K)
    for (j in seq_len(k)) { b <- bm[[j]]; lc <- as.numeric(C %*% b[c(1, (length(b) - length(COVS) + 1):length(b))]) + b[2] * a
      cs <- if (j > 1) as.numeric(cmb[, seq_len(j - 1), drop = FALSE] %*% b[2 + seq_len(j - 1)]) else rep(0, K)
      p1 <- plogis(outer(lc, cs, "+")); M1 <- matrix(cmb[, j], n, K, byrow = TRUE); Pr <- Pr * (M1 * p1 + (1 - M1) * (1 - p1)) }
    Pr }
  Y1 <- pY(1); Y0 <- pY(0); M1 <- pM(1); M0 <- pM(0)
  y11 <- mean(rowSums(M1 * Y1)); y00 <- mean(rowSums(M0 * Y0)); y10 <- mean(rowSums(M0 * Y1)); te <- y11 - y00
  c(te = te, nde = y10 - y00, nie = y11 - y10, prop = if (abs(te) > 1e-4) (y11 - y10) / te else NA) }
mediation <- function(y, meds, x, a1, nb, a0 = "matig") {
  x <- x[tcat3 %in% c(a1, a0) & complete.cases(x[, c(y, meds, COVS), with = FALSE])]; if (y == "d1y") x <- x[year <= D1Y_LAST]
  if (sum(x[[y]] == 1) < 10 || sum(x$tcat3 == a1) < 20) return(NULL); meds <- meds[sapply(meds, function(m) sum(x[[m]] == 1) >= 5)]; if (!length(meds)) return(NULL)
  x <- copy(x); x[, A := as.integer(tcat3 == a1)]; est <- c(med_core(x, y, meds, FALSE), med_core(x, y, meds, TRUE))
  cen <- levels(droplevels(x$centrum)); sp <- split(x, droplevels(x$centrum))
  bt <- t(replicate(nb, { z <- cboot(sp, cen); tryCatch(c(med_core(z, y, meds, FALSE), med_core(z, y, meds, TRUE)), error = function(e) rep(NA, 8)) }))
  ci <- function(j) sprintf("%.1f (%.1f tot %.1f)", 100 * est[j], 100 * quantile(bt[, j], .025, na.rm = TRUE), 100 * quantile(bt[, j], .975, na.rm = TRUE))
  sig <- function(j) { q <- quantile(bt[, j], c(.025, .975), na.rm = TRUE); q[1] > 0 | q[2] < 0 }
  data.table(Uitkomst = OUTS[[y]], Contrast = paste(a1, "vs", a0), Mediator = if (length(meds) > 1) paste0("SAMEN, joint multiple-mediator (factorisatie: ", paste(CNAME[meds], collapse = ", "), ")") else CNAME[[meds]],
             n = sprintf("%d/%d", nrow(x), sum(x[[y]] == 1)), `Totaal %-punt` = ci(1), `Direct %-punt` = ci(2), `Indirect %-punt` = ci(3),
             `Aandeel gemedieerd %` = if (sig(1)) ci(4) else "n.v.t. (totaal n.s.)", `Indirect met AxM %-punt` = ci(7), `Aandeel met AxM %` = if (sig(5)) ci(8) else "n.v.t. (totaal n.s.)",
             `Mislukte repl.` = sum(is.na(bt[, 1]))) }

# ---- figures ------------------------------------------------------------------------------------------------
PINE <- "#01796F"; LIGHT <- "#A8D5BA"; SHADES <- c("#0B3D2E", "#01796F", "#3FA37C", "#7CC4A0"); LTY <- c(1, 2, 4, 3)
fig_u <- function(UL, lab, tag) { if (!length(UL)) return(NULL)
  n <- length(UL); nc <- if (n <= 4) 2 else 3; nr <- ceiling(n / nc)
  for (ref in c(FREFS, "helling")) {
    f <- file.path(out_dir(SUB), paste0("figuur_U_", if (ref == "helling") "per_graad_warmer" else paste0("vs_", ref), "_", tag, ".png")); png(f, width = 520 * nc, height = 430 * nr, res = 110)
    op <- par(mfrow = c(nr, nc), mar = c(4.2, 4.6, 2.6, 1), las = 1, oma = c(0, 0, 2, 0))
    for (i in seq_along(UL)) { v <- names(UL)[i]; U <- UL[[v]]; cv <- U$curves[[ref]]; if (is.null(cv)) { plot.new(); next }; cv <- cv[sup == TRUE]; if (!nrow(cv)) { plot.new(); next }
      yl <- if (ref == "helling") range(c(0.5, 1.5, pmin(pmax(c(cv$lo, cv$hi), 0.3), 3))) else c(0, min(5, max(2, max(cv$hi, na.rm = TRUE) * 1.05)))
      ylab <- if (ref == "helling") "OR per 1 C warmer (95% BI)" else sprintf("OR (95%% BI) vs %s", if (ref == "laagste") sprintf("%.1f C (laagste risico)", U$lownum) else paste(ref, "C"))
      plot(cv$t, cv$or, type = "n", ylim = yl, xlab = "Nadirtemperatuur (C)", ylab = ylab, main = paste0(LETTERS[i], ". ", OUTS[[v]]), cex.main = 0.95, font.main = 1)
      polygon(c(cv$t, rev(cv$t)), c(pmax(pmin(cv$lo, yl[2]), yl[1]), rev(pmax(pmin(cv$hi, yl[2]), yl[1]))), col = LIGHT, border = NA)
      lines(cv$t, cv$or, col = PINE, lwd = 2.2); abline(h = 1, lty = 2, col = "grey30")
      if (!is.null(U$eqr) && ref != "helling") segments(U$eqr[1], yl[1], U$eqr[2], yl[1], col = PINE, lwd = 6, lend = 1)
      if (is.finite(U$lownum)) { abline(v = U$lownum, lty = 3, col = PINE, lwd = 1.6); mtext(sprintf("%.1f", U$lownum), side = 1, at = U$lownum, line = 0.3, cex = 0.7, col = PINE) }
      legend("topleft", bty = "n", cex = 0.8, legend = c(sprintf("Verband p = %s", sub(" .*", "", U$glob)), sprintf("Niet-lineair p = %s", sub(" .*", "", U$nl))), text.font = 3) }
    mtext(sprintf("%s | correctie: leeftijd, geslacht, EuroSCORE II, redo | CR2 | stippellijn = laagste risico | balk = bodem (gelijkwaardig binnen 20%%)", lab), outer = TRUE, cex = 0.75)
    par(op); dev.off() }
  invisible(TRUE) }
fig_int <- function(IL, lab, tag, type) { IL <- IL[!sapply(IL, is.null)]; if (!length(IL)) return(NULL)
  n <- length(IL); nc <- if (n <= 4) 2 else 3; nr <- ceiling(n / nc)
  png(file.path(out_dir(SUB), sprintf("figuur_interactie_%s_%s.png", type, tag)), width = 520 * nc, height = 430 * nr, res = 110)
  op <- par(mfrow = c(nr, nc), mar = c(4.2, 4.6, 2.6, 1), las = 1, oma = c(0, 0, 2, 0))
  for (i in seq_along(IL)) { v <- names(IL)[i]; cl <- IL[[v]]$curves; cs <- rbindlist(cl)[sup == TRUE]; if (!nrow(cs)) { plot.new(); next }
    plot(cs$t, 100 * cs$r, type = "n", xlim = c(18, 34), ylim = c(0, max(100 * cs$r) * 1.15), xlab = "Nadirtemperatuur (C)", ylab = "Gestandaardiseerd risico (%)",
         main = paste0(LETTERS[i], ". ", OUTS[[v]]), cex.main = 0.95, font.main = 1)
    for (k in seq_along(cl)) { c1 <- cl[[k]][sup == TRUE]; if (!nrow(c1)) next; lines(c1$t, 100 * c1$r, col = SHADES[k], lty = LTY[k], lwd = 2.2)
      if (is.finite(c1$low[1])) points(c1$low[1], 100 * c1$r[which.min(abs(c1$t - c1$low[1]))], pch = 19, col = SHADES[k]) }
    legend("topright", bty = "n", cex = 0.8, legend = sapply(cl, function(z) z$s[1]), col = SHADES[seq_along(cl)], lty = LTY[seq_along(cl)], lwd = 2.2)
    legend("topleft", bty = "n", cex = 0.8, legend = sprintf("Interactie p = %s", sub(" .*", "", IL[[v]]$p)), text.font = 3) }
  mtext(sprintf("%s | %s | correctie: leeftijd, geslacht, EuroSCORE II, redo | stip = laagste risico", lab, IMOD[[type]]), outer = TRUE, cex = 0.75)
  par(op); dev.off(); invisible(TRUE) }

# ---- run ------------------------------------------------------------------------------------------------
out <- c(sprintf("ARTIKEL 3a - NADIRTEMPERATUUR BIJ NON-ACUTE BOOGCHIRURGIE - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
         "Primair: patienten met circulatiestilstand. Correctie ALLEEN leeftijd, geslacht, EuroSCORE II (logit), eerdere hartchirurgie; CR2 per centrum (Satterthwaite; HTZ).",
         "CR2 corrigeert de standaardfouten voor clustering, niet voor verschillen tussen centra. Gevoeligheid: zonder CR2; random intercept; + centrum vast; + operatiejaar;",
         "  + duur stilstand (spline; zoals Seese et al.; kans op overcorrectie omdat temperatuur en duur samen worden bepaald); + duur + centrum vast (Seese-achtig, binnen centra).",
         "Klassen (Yan 2013): diep <=20 (profound <=14 apart), matig 20.1-28 (laag 20.1-24, hoog 24.1-28), mild 28.1-34 C. Spline 18-34 C, 4 knopen; laagste risico per 0.2 C;",
         sprintf("  ondersteund = >= %d pt en >= %d events en >= %d non-events binnen +-1 C. Bodem: n.s. slechter (p >= .05) en gelijkwaardig binnen %.0f%% van het laagste risico (TOST, 90%% BI).", MIN_SUP, MIN_EV, MIN_EV, 100 * EQ_REL),
         "Duur stilstand = effectmodificator (geen mediator, geen confounder); interpretatie: verschil in temperatuur-risicorelatie bij verschillende waargenomen duren, niet causaal.",
         "Toerekenbare fractie en mediatie (alleen via postoperatieve complicaties): exploratieve modelmatige schattingen, geen bewezen causale effecten (tijdsvolgorde onbekend; geen correctie centrum/jaar).",
         "Gezamenlijke mediatie = joint multiple-mediator analyse; de volgorde is een modelfactorisatie. Secundaire populatie: gepoolde modellen + stilstand als hoofdeffect. Cerebrale perfusiestrategie niet geregistreerd voor non-acuut.",
         sprintf("Hercodering stilstand: %d patienten (stilstand 'nee', duur > %d min) als stilstand 'ja' (%d centra). Complete case. Centrum-bootstrap: %d repl. primaire uitkomsten, %d overig (exploratief).",
                 N_HERC$n, HERC_MIN, N_HERC$c, NBOOT_P, NBOOT_S), "")
kern <- out; K <- function(...) kern <<- c(kern, ...)
for (pp in POPS) for (P0 in P0S) {
  lab <- sprintf("%s | %d-%d", pp$lab, P0, P1); tag <- paste0(pp$tag, "_", P0); log_msg(lab); CTX <- lab
  xa <- d0[year >= P0 & year <= P1][eval(pp$sel)]
  okc <- complete.cases(xa[, c(COVS, "centrum", "temp_min"), with = FALSE]); x <- xa[okc]
  # duration of arrest for the Seese-like sensitivity analyses: 0 if no arrest; restricted cubic spline, 3 knots (10/50/90th pct)
  x[, dur0 := fifelse(arrest %in% 0L, 0, cadur)]; dkn <- as.numeric(quantile(x$cadur, c(.1, .5, .9), na.rm = TRUE))
  x[, c("dd1", "dd2") := as.data.table(rcs_basis(dur0, dkn, "dd"))]; N_DMIS <- sum(x$arrest %in% 1L & is.na(x$cadur))
  IE <- inex(xa, okc); write_out(IE, SUB, paste0("inclusie_", tag))
  hdr <- c(sprintf("######## %s ########", lab),
           sprintf("INCLUSIE: geincludeerd %d van %d (%.1f%%); ontbrekend: nadir %d, EuroSCORE II %d, leeftijd %d, geslacht %d, redo %d. >34 C: %d pt (niet in analyses).", nrow(x), nrow(xa),
                   100 * nrow(x) / nrow(xa), sum(is.na(xa$temp_min)), sum(is.na(xa$logit_es2)), sum(is.na(xa$age10)), sum(is.na(xa$female)), sum(is.na(xa$redo)), sum(x$temp_min > 34)))
  ct <- x[!is.na(tcat5), .(n = .N, `met stilstand` = sum(arrest %in% 1), `mediane duur (min)` = as.numeric(median(cadur, na.rm = TRUE))), by = tcat5][order(tcat5)]
  hdr <- c(hdr, sprintf("Gevoeligheid + duur stilstand (spline, knopen %s min; zoals Seese et al.): duur ontbreekt bij %d patienten met stilstand (niet in die analyses).", paste(round(dkn), collapse = "/"), N_DMIS))
  if (isTRUE(pp$adj_arrest)) hdr <- c(hdr, "Gepoolde klassen en U-curve in deze populatie: correctie + circulatiestilstand (ja/nee) als hoofdeffect; interactie temperatuur x stilstand onder INTERACTIE.")
  out <- c(out, hdr, pr(IE), "", pr(ct), ""); K(hdr, pr(IE), paste("Per klasse (n / met stilstand / mediane duur):", paste(sprintf("%s %d/%d/%s", ct$tcat5, ct$n, ct$`met stilstand`, ifelse(is.na(ct$`mediane duur (min)`), "-", sprintf("%.0f", ct$`mediane duur (min)`))), collapse = " | ")), "")
  UFIG <- list(); ILIST <- list()
  for (v in names(OUTS)) { CTX <- paste(lab, v); xv <- odat(x, v)
    if (v == names(OUTS)[!names(OUTS) %in% c(PRIM, SEC1)][1]) K("---- SECUNDAIRE UITKOMSTEN (morbiditeit) ----")
    if (sum(xv[[v]] == 1) < 10) { K(sprintf("%s: < 10 events, niet geanalyseerd", OUTS[[v]])); next }
    CV <- if (isTRUE(pp$adj_arrest)) c(COVS, "arrest") else COVS   # secondary population: arrest as main effect in the pooled models
    log_msg("  ", v); out <- c(out, sprintf("==== %s (%s) ====", OUTS[[v]], nev(xv, v))); nbv <- if (v %in% PRIM) NBOOT_P else 0
    K3 <- safe(klas(v, xv, CV, FALSE, "tcat3"), "K3"); K4 <- safe(klas(v, xv, CV, FALSE, "tcat4"), "K4"); U <- safe(ucurve(v, xv, CV, FALSE, nb = nbv), "U")
    K5 <- if (sum(xv$temp_min <= 14, na.rm = TRUE) >= 20) safe(klas(v, xv, CV, FALSE, "tcat5"), "K5 profound") else NULL
    K3n <- safe(klas(v, xv, CV, FALSE, "tcat3", "naief"), "K3 zonder CR2"); Un <- safe(ucurve(v, xv, CV, FALSE, "naief"), "U zonder CR2")
    K3r <- safe(klas(v, xv, CV, FALSE, "tcat3", "ri"), "K3 random intercept"); Ur <- safe(ucurve(v, xv, CV, FALSE, "ri"), "U random intercept")
    K3f <- safe(klas(v, xv, CV, TRUE, "tcat3"), "K3 centrum"); Uf <- safe(ucurve(v, xv, CV, TRUE), "U centrum")
    K3j <- safe(klas(v, xv, c(CV, "jaar_c"), FALSE, "tcat3"), "K3 jaar"); Uj <- safe(ucurve(v, xv, c(CV, "jaar_c"), FALSE), "U jaar")
    xd <- xv[!is.na(dd1)]; xd[, centrum := droplevels(centrum)]
    K3d <- safe(klas(v, xd, c(CV, "dd1", "dd2"), FALSE, "tcat3"), "K3 duur"); Ud <- safe(ucurve(v, xd, c(CV, "dd1", "dd2"), FALSE), "U duur")
    K3df <- safe(klas(v, xd, c(CV, "dd1", "dd2"), TRUE, "tcat3"), "K3 duur centrum"); Udf <- safe(ucurve(v, xd, c(CV, "dd1", "dd2"), TRUE), "U duur centrum")
    for (kk in list(list(K3, "K3 diep/matig/mild"), list(K4, "K4 diep/laag-matig/hoog-matig/mild"), list(K5, "K5 profound/diep/matig/mild"))) if (!is.null(kk[[1]])) {
      out <- c(out, sprintf("%s (globaal HTZ %s)", kk[[2]], kk[[1]]$glob), pr(kk[[1]]$R), pr(kk[[1]]$P), "")
      write_out(cbind(Uitkomst = OUTS[[v]], kk[[1]]$R), SUB, paste0(substr(kk[[2]], 1, 2), "_risico_", v, "_", tag)); write_out(cbind(Uitkomst = OUTS[[v]], kk[[1]]$P), SUB, paste0(substr(kk[[2]], 1, 2), "_contrast_", v, "_", tag)) }
    if (!is.null(U)) { UFIG[[v]] <- U
      out <- c(out, sprintf("U-curve 18-34 C (%s; knopen %s): verband HTZ %s, niet-lineair HTZ %s | laagste risico %s | eerste graad sign. lager dan 18 C: %s", U$n, U$knots, U$glob, U$nl, U$low, U$first_lower),
               sprintf("Bodem van de U: niet sign. slechter %s | gelijkwaardig binnen %.0f%% (marge %.1f %%-punt) %s", U$flat, 100 * EQ_REL, U$marg, U$eq), pr(U$R), "")
      write_out(cbind(Uitkomst = OUTS[[v]], U$R), SUB, paste0("U_curve_", v, "_", tag)); write_out(cbind(Uitkomst = OUTS[[v]], U$RA[, !"sign"]), SUB, paste0("U_or_vs_referenties_", v, "_", tag))
      out <- c(out, "OR per graad versus elke referentie (18/20/22/24/26/28/30 C)", pr(dcast(U$RA, `T (C)` ~ Referentie, value.var = "OR")), "", "p-waarden", pr(dcast(U$RA, `T (C)` ~ Referentie, value.var = "p")), "")
      if (!is.null(U$EX)) { out <- c(out, "Uitersten", pr(U$EX), ""); write_out(cbind(Uitkomst = OUTS[[v]], U$EX), SUB, paste0("U_uitersten_", v, "_", tag)) } }
    SV <- list(list(k = K3n, u = Un, l = "zonder CR2"), list(k = K3r, u = Ur, l = "random intercept"), list(k = K3f, u = Uf, l = "+ centrum vast (CR2)"), list(k = K3j, u = Uj, l = "+ operatiejaar (CR2)"),
               list(k = K3d, u = Ud, l = "+ duur stilstand (CR2; zoals Seese)"), list(k = K3df, u = Udf, l = "+ duur + centrum vast (CR2; Seese-achtig, binnen centra)"))
    for (s in SV) if (!is.null(s$k) || !is.null(s$u)) out <- c(out, paste("Gevoeligheid", s$l), if (!is.null(s$k)) c(s$k$n, pr(s$k$P)),
                                                              if (!is.null(s$u)) sprintf("U-curve: verband %s, nl %s, laagste %s, bodem n.s. %s, gelijkwaardig %s", s$u$glob, s$u$nl, s$u$low, s$u$flat, s$u$eq), "")
    # core lines
    K(sprintf("%s (%s)%s", toupper(OUTS[[v]]), nev(xv, v), if (v %in% PRIM) " [PRIMAIR]" else ""))
    if (!is.null(K3)) K(paste("  Risico %:", paste(sprintf("%s %s", K3$R$Klasse, K3$R$`Gestandaardiseerd risico %`), collapse = " | ")),
                        paste("  OR:", paste(sprintf("%s %s p %s; RV %s", K3$P$Vergelijking, K3$P$OR, K3$P$p, K3$P$`Risicoverschil %-punt`), collapse = " | ")))
    if (!is.null(K4)) K(paste("  4 klassen risico %:", paste(sprintf("%s %s", K4$R$Klasse, K4$R$`Gestandaardiseerd risico %`), collapse = " | ")),
                        paste("  4 klassen OR (sign.):", { s <- K4$P[pnum(p) < .05]; if (nrow(s)) paste(sprintf("%s %s p %s", s$Vergelijking, s$OR, s$p), collapse = " | ") else "geen" }))
    if (!is.null(K5)) K(paste("  Profound vs diep 14.1-20:", { s <- K5$P[Vergelijking == "profound vs diep 14.1-20"]; if (nrow(s)) sprintf("OR %s p %s; RV %s", s$OR, s$p, s$`Risicoverschil %-punt`) else "-" }))
    else K("  Profound (<=14 C): < 20 patienten, niet apart geanalyseerd")
    if (!is.null(U)) { sel <- U$R[`T (C)` %in% c(18, 20, 22, 24, 26, 28, 30, 32, 34)]
      K(sprintf("  U-curve: verband %s, nl %s | laagste %s", U$glob, U$nl, U$low),
        sprintf("  Bodem: niet sign. slechter %s | gelijkwaardig binnen %.0f%% (marge %.1f %%-punt) %s | eerste graad sign. lager dan 18 C: %s", U$flat, 100 * EQ_REL, U$marg, U$eq, U$first_lower),
        paste("  Risico % per graad (* = niet ondersteund):", paste(sprintf("%d %s%s", sel$`T (C)`, sel$`Risico %`, ifelse(sel$ondersteund == "ja", "", "*")), collapse = " | ")),
        paste("  OR graad vs vorige graad (sign.):", { s <- U$R[pnum(`p vs vorige`) < .05]; if (nrow(s)) paste(sprintf("%d vs %d %s p %s", s$`T (C)`, s$`T (C)` - 1L, s$`OR vs vorige graad`, s$`p vs vorige`), collapse = " | ") else "geen" }),
        if (!is.null(U$EX)) paste("  Uitersten:", paste(sprintf("%s: OR %s p %s; RV %s", U$EX$Vergelijking, U$EX$OR, U$EX$p, U$EX$`Risicoverschil %-punt`), collapse = " | ")) else NULL,
        paste("  Sign. per referentie:", { z <- U$RA[sign == TRUE]; if (nrow(z)) paste(z[, .(t = paste(sprintf("%d %s", `T (C)`, OR), collapse = "; ")), by = Referentie][, sprintf("vs %s: %s", Referentie, t)], collapse = " || ") else "geen" })) }
    for (s in SV) if (!is.null(s$k)) K(paste0("  ", s$l, if (grepl("duur", s$l)) sprintf(" [%s]", s$k$n) else "", ": ", paste(sprintf("%s %s p %s", s$k$P$Vergelijking, s$k$P$OR, s$k$P$p), collapse = " | "),
                                              if (!is.null(s$u)) sprintf(" | curve %s, laagste %s, bodem n.s. %s, gelijkwaardig %s", s$u$glob, s$u$low, s$u$flat, s$u$eq) else ""))
  }
  safe(fig_u(UFIG, lab, tag), "figuur U"); log_msg("  uitkomsten klaar")
  # I: effect modification
  K(sprintf("INTERACTIE (effectmodificatie; %s)", paste(sapply(pp$int, function(t) IMOD[[t]]), collapse = "; ")))
  for (type in pp$int) { IL <- list()
    for (v in names(OUTS)) { CTX <- paste(lab, "interactie", type, v); xv <- odat(x, v)
      I1 <- safe(inter(v, xv, type), paste("interactie", type)); if (is.null(I1)) next; IL[[v]] <- I1
      It <- if (type == "dur") safe(inter(v, xv, "dur", tensor = TRUE, sim = FALSE), "interactie tensor") else NULL
      I30 <- if (type == "dur") safe(inter(v, xv, "dur30"), "interactie dur30") else NULL
      KI <- safe(klas_int(v, xv, if (type == "dur") "dur30" else type), "klassen x modificator")
      out <- c(out, sprintf("==== INTERACTIE %s: %s (%s) ====", I1$lab, OUTS[[v]], I1$n), sprintf("Interactie temperatuur x %s: p %s%s", I1$lab, I1$p, if (!is.null(It)) sprintf(" | tensor-spline p %s", It$p) else ""),
               pr(I1$per), I1$dtxt, if (!is.null(I30)) c(sprintf("<=30 vs >30 min: interactie p %s", I30$p), pr(I30$per), I30$dtxt), if (!is.null(KI)) pr(KI), "")
      write_out(cbind(Uitkomst = OUTS[[v]], I1$per), SUB, paste0("I_", type, "_", v, "_", tag))
      K(sprintf("%s x %s (%s): interactie p %s%s", OUTS[[v]], I1$lab, I1$n, I1$p, if (!is.null(It)) sprintf("; tensor p %s", It$p) else ""),
        paste("  Laagste risico per stratum:", paste(sprintf("%s %s [risico %s%%; bodem n.s. %s; gelijkw. %s]", I1$per$Stratum, I1$per$`Laagste risico (95% int.)`, I1$per$`Risico % bij laagste`, I1$per$`Bodem n.s.`, I1$per$`Bodem equivalent`), collapse = " | ")),
        paste("  Risico % bij 20/24/28 C:", paste(sprintf("%s %s", I1$per$Stratum, I1$per$`Risico % 20/24/28 C`), collapse = " | ")), paste(" ", I1$dtxt),
        if (!is.null(I30)) paste("  <=30 vs >30 min: interactie p", I30$p, "|", paste(sprintf("%s %s", I30$per$Stratum, I30$per$`Laagste risico (95% int.)`), collapse = " | ")) else NULL,
        if (!is.null(KI) && nrow(KI)) paste("  Klassen:", paste(sprintf("%s %s p %s", KI$Vergelijking, KI$OR, KI$p), collapse = " | ")) else NULL) }
    safe(fig_int(IL, lab, tag, type), "figuur interactie"); log_msg("  interactie klaar: ", type) }
  # A: attributable fractions
  CTX <- paste(lab, "toerekenbare fractie"); K("TOEREKENBARE FRACTIE STERFTE PER COMPLICATIE (exploratieve modelmatige schatting, geen bewezen causaal effect; g-computatie; correctie lft/geslacht/ES II/redo + overige complicaties; centrum-bootstrap; geen correctie voor centrum/jaar; tijdsvolgorde onbekend)")
  for (y in intersect(c("operm", "dzh", "d30"), names(OUTS))) { A <- safe(paf(y, x, if (y %in% PRIM) NBOOT_P else NBOOT_S), "paf"); if (is.null(A)) next
    out <- c(out, sprintf("Toerekenbare fractie: %s", OUTS[[y]]), pr(A), ""); write_out(cbind(Uitkomst = OUTS[[y]], A), SUB, paste0("A_toerekenbaar_", y, "_", tag))
    K(sprintf("  %s (%s): %s", OUTS[[y]], A$n[1], paste(sprintf("%s %s%%", A$Complicatie, A$`Toerekenbare fractie sterfte % (95% BI)`), collapse = " | "))) }
  log_msg("  toerekenbare fractie klaar")
  # M: mediation via postoperative complications only
  if (pp$med) { CTX <- paste(lab, "mediatie"); M <- list()
    for (a1 in c("diep", "mild")) for (y in intersect(c("operm", "dzh", "d30", "d1y"), names(OUTS))) {
      for (md in MEDS) M[[length(M) + 1]] <- safe(mediation(y, md, x, a1, NBOOT_S), "mediatie")
      if (length(MEDS) > 1) M[[length(M) + 1]] <- safe(mediation(y, MEDS, x, a1, NBOOT_S), "mediatie samen") }
    M <- rbindlist(M); log_msg("  mediatie klaar"); if (nrow(M)) {
      mh <- sprintf("MEDIATIE via postoperatieve complicaties (exploratieve modelmatige schatting, geen bewezen causaal effect; joint multiple-mediator: volgorde = modelfactorisatie, geen klinische tijdsvolgorde; geen correctie voor centrum/jaar; g-computatie; %%-punt; aandeel alleen als totaal effect sign.; AxM = met interactie blootstelling x mediator; %d repl., exploratief; tijdsvolgorde complicatie-overlijden onbekend)", NBOOT_S)
      out <- c(out, mh, pr(M), ""); write_out(M, SUB, paste0("M_mediatie_", tag))
      K(mh, pr(M[, .(Uitkomst, Contrast, Mediator, n, `Totaal %-punt`, `Indirect %-punt`, `Aandeel gemedieerd %`, `Indirect met AxM %-punt`, `Aandeel met AxM %`)])) } }
  K("")
}
DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek")
DS <- if (nrow(DG)) DG[, .N, by = Type][order(-N)] else data.table(Type = "geen meldingen", N = 0L)
kern <- c(kern, "DIAGNOSTIEK (volledig: diagnostiek.csv)", pr(DS))
f_out <- file.path(out_dir(SUB), "overzicht_temperatuur_vragen.txt"); f_kern <- file.path(out_dir(SUB), "kern_temperatuur_vragen.txt")
writeLines(c(out, "DIAGNOSTIEK", pr(DS)), f_out); writeLines(kern, f_kern)
cat(kern, sep = "\n")
cat("\nKLAAR. Kerntabellen (hierboven):", normalizePath(f_kern), "\n  Volledige uitvoer:", normalizePath(f_out), "\n  CSV-bestanden en figuren in:", normalizePath(out_dir(SUB)),
    "\n  Toon de resultaten in delen met toon_temperatuur_vragen.R\n")
