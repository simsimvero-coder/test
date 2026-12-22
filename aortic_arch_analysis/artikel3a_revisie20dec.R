# =============================================================================
# artikel3a_revisie20dec.R  (standalone, ONE file; run after run_all.R)   Paper 3a (non-acute, D1). ALL ANALYSES EXPLORATORY.
# Formerly artikel3a_ref18.R. Three parts in one run:
#   DEEL 1  (this header, below)  patients with arrest, 18-28 C, 18 C as reference; output paper3a_ref18_hercod
#   DEEL 2  18-34 C, ALL patients (with and without arrest), all arch operations; output paper3a_ref18_breed_hercod
#   DEEL 3  temperature curves per fixed duration of arrest (18-34 C), all arch operations; output paper3a_temp_per_duur_hercod
# Outcomes in all parts include two composites: in-hospital mortality or major organ injury (renal failure, GI
# complication, stroke), and major morbidity or mortality (+ ventilation >24 h, reintervention for bleeding/tamponade).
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
# Model variants: without / with centre (naive, CR2 | centre fixed, centre fixed + CR2 = HOOFD) x models A (all arrest, no duration),
# A + year, B (known duration, no duration adjustment), C (B + duration; PRIMARY), D (C + year); same spline knots. Global tests: HTZ (main), LR, Wald (comparison).
# All adjusted for age, sex, EuroSCORE II (logit), previous cardiac surgery. Complete case per analysis, no imputation.
# Text overview: the two cluster-robust models (CR2 without centre; centre fixed + CR2); CSV files: all four.
# Output: results/complete_case/paper3a_ref18/   Run: source(file.choose()) and choose this file.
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
# Recoding of inconsistent arrest registration (decided after artikel3a_stilstand_check.R): arrest = no but a recorded
# arrest duration > 5 min -> arrest = yes with that duration. Raw data are not changed. Set HERCODEER <- FALSE for the
# sensitivity analysis without recoding (results then go to paper3a_ref18; with recoding to paper3a_ref18_hercod).
HERCODEER <- TRUE; HERC_MIN <- 5
SUB <- if (HERCODEER) "paper3a_ref18_hercod" else "paper3a_ref18"; options(width = 250); MIN_EV <- 10; MIN_CELL <- 20; set.seed(CONFIG$seed)
HAS_MVT <- requireNamespace("mvtnorm", quietly = TRUE)
log_msg("Start artikel3a_ref18")
d0 <- copy(analysis_datasets()[[1]])
need <- c("year", "centrum", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "d1y", "renal", "stroke_def")
miss <- setdiff(need, names(d0))
if (length(miss)) stop("artikel3a_ref18: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
if (!"acute" %in% names(d0)) stop("Variabele acute niet in de data.")
d0[, `:=`(grp = fcase(acute %in% 1L, "Acute", acute %in% 0L, "Non-acute", default = NA_character_), conc = as.integer(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
d0 <- d0[grp %in% "Non-acute"]
d0[, `:=`(arrest = as.integer(circ_arrest_b), age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)),
          deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)))]
d0[, herc := as.integer(HERCODEER & arrest %in% 0L & !is.na(ca_min) & ca_min > HERC_MIN)]
N_HERC <- d0[, .(n = sum(herc), centra = uniqueN(centrum[herc == 1]))]
d0[herc == 1L, arrest := 1L]
d0[, cadur := fifelse(arrest %in% 1 & ca_min > 0, as.numeric(ca_min), NA_real_)]
d0[, ca10 := cadur / 10]; d0[, id_tmp := .I]
HAS_STRICT <- all(c("urgentie", "path3") %in% names(d0))
d0[, strict := if (HAS_STRICT) urgentie %in% 10 & path3 %in% "Aneurysm" else FALSE]
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", stroke_def = "Beroerte met restverschijnselen", renal = "Nierfalen")
if ("vent24" %in% names(d0)) OUTS <- c(OUTS, vent24 = "Beademing >24 uur")
if ("rethor" %in% names(d0)) OUTS <- c(OUTS, rethor = "Reinterventie bloeding/tamponade")
# Composite outcomes: 1 if any component is positive; 0 only if all components are known and negative; otherwise missing.
# Stroke component = stroke_comp from 01_data_validation.R (CONFIG$composite_stroke), as in the primary endpoint of paper 1.
compo <- function(cols) { m <- as.matrix(d0[, cols, with = FALSE]); apply(m, 1, function(r) if (any(r == 1, na.rm = TRUE)) 1L else if (anyNA(r)) NA_integer_ else 0L) }
STK <- if ("stroke_comp" %in% names(d0)) "stroke_comp" else "stroke_def"
C1 <- c("dzh", STK, "renal", "gi"); C2 <- c(C1, "vent24", "rethor")
if (all(C1 %in% names(d0))) { d0[, comp_mort_organ := compo(C1)]; OUTS <- c(OUTS, comp_mort_organ = "Ziekenhuissterfte of major organ injury") }
if (all(C2 %in% names(d0))) { d0[, comp_mmm := compo(C2)]; OUTS <- c(OUTS, comp_mmm = "Major morbidity or mortality") }
COVS <- c("age10", "female", "logit_es2", "redo")
D1Y_LAST <- CONFIG$d1y_last_year; P1 <- max(CONFIG$study_years); P0S <- c(min(CONFIG$study_years), 2018L)
GRID <- 18:28; REF24 <- setdiff(18:28, 24); DGRID <- c(10, 15, 20, 25, 30, 35, 40, 45, 50, 60); DBR <- c(-Inf, 10, 15, 20, 25, 30, 40, 50, 60, Inf)
GAM_T <- c(18, 20, 22, 24, 26, 28); GAM_D <- c(10, 20, 30, 40, 50); GAM_OUT <- c("dzh", "stroke_def", "renal", "comp_mort_organ", "comp_mmm"); NSIM <- 1000; HAS_GAM <- requireNamespace("mgcv", quietly = TRUE)
TGRID6 <- c(18, 22, 26); DGRID6 <- c(15, 30, 45, 60)
BR <- c(-Inf, 18, 20, 22, 24, 26, 28, Inf); LB <- c("<=18", "18.1-20", "20.1-22", "22.1-24", "24.1-26", "26.1-28", ">28")
FOUR <- list(list(lab = "Naief", fe = FALSE, cr2 = FALSE), list(lab = "Zonder centrum, CR2", fe = FALSE, cr2 = TRUE),
             list(lab = "Centrum vast", fe = TRUE, cr2 = FALSE), list(lab = "Centrum vast + CR2 (HOOFD)", fe = TRUE, cr2 = TRUE))
ROB <- Filter(function(k) k$cr2, FOUR); SHOW <- sapply(ROB, `[[`, "lab")
# Model variants. Spline knots fixed (from all arrest patients) so that selection (A vs B) and adjustment (B vs C, C vs D) can be judged separately.
VARS <- list(list(id = "A", pop = "alle", yr = FALSE, dur = FALSE, lab = "Model A: alle stilstand-patienten, zonder duur"),
             list(id = "A+jaar", pop = "alle", yr = TRUE, dur = FALSE, lab = "Model A + operatiejaar"),
             list(id = "B", pop = "duur", yr = FALSE, dur = FALSE, lab = "Model B: stilstand met bekende duur, zonder correctie voor duur"),
             list(id = "C", pop = "duur", yr = FALSE, dur = TRUE, lab = "Model C (PRIMAIR): stilstand met bekende duur, met correctie voor duur"),
             list(id = "D", pop = "duur", yr = TRUE, dur = TRUE, lab = "Model D: model C + operatiejaar"))

# ---- helpers --------------------------------------------------------------------------------------
cc <- function(x) sub(" \\(", "(", gsub(" tot ", " to ", x))   # compact "est (lo-hi)": keeps the 95% CI
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fci <- function(e, lo, hi) ifelse(is.na(e) | !is.finite(lo) | !is.finite(hi) | abs(e) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf("%.2f (%.2f-%.2f)", exp(e), exp(lo), exp(hi)))
fpp <- function(e, lo, hi) sprintf("%.1f (%.1f tot %.1f)", 100 * e, 100 * lo, 100 * hi)
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
# diagnostics: every warning, non-convergence, aliased coefficient, failed analysis and the df method actually used
DIAG <- list(); CTX <- ""
diag_add <- function(type, msg) DIAG[[length(DIAG) + 1]] <<- data.table(Context = CTX, Type = type, Melding = substr(paste(msg, collapse = " "), 1, 400))
safe <- function(expr, what) tryCatch(expr, error = function(e) { diag_add(paste("analyse mislukt:", what), conditionMessage(e)); NULL })
fitg <- function(y, terms, x, fe) { f <- paste(y, "~", paste(c(terms, if (fe) "centrum"), collapse = " + "))
  m <- withCallingHandlers(glm(as.formula(f), binomial, x), warning = function(w) { diag_add("waarschuwing glm", paste(conditionMessage(w), "|", f)); invokeRestart("muffleWarning") })
  if (!isTRUE(m$converged)) diag_add("niet geconvergeerd", f)
  na <- names(coef(m))[is.na(coef(m))]; if (length(na)) diag_add("ontbrekende coefficient(en)", paste(paste(na, collapse = ", "), "|", f))
  m }
vc <- function(m, x, cr2) { b <- coef(m); ok <- names(b)[!is.na(b)]
  V <- if (cr2) tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) { diag_add("CR2-variantie mislukt", conditionMessage(e)); NULL }) else vcov(m)
  if (is.null(V)) NULL else V[ok, ok, drop = FALSE] }
# global tests of a set of coefficients: HTZ (CR2, main), likelihood ratio (sensitivity), asymptotic Wald (comparison only)
globt <- function(m, x, V, idx, cr2, y, terms, fe) {
  b <- coef(m); idx <- idx[idx %in% names(b)[!is.na(b)]]; if (!length(idx)) return(list(htz = "-", lr = "-", wald = "-"))
  htz <- "-"
  if (cr2) { w <- tryCatch(clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(idx), vcov = "CR2", cluster = x$centrum, test = "HTZ"),
                           error = function(e) { diag_add("HTZ mislukt", conditionMessage(e)); NULL })
    if (!is.null(w)) htz <- sprintf("%s (df %.1f)", fp(as.numeric(w$p_val[1])), as.numeric(w$df_denom[1])) }
  red <- safe(fitg(y, setdiff(terms, idx), x, fe), "LR gereduceerd model")
  lr <- if (is.null(red)) "-" else fp(pchisq(deviance(red) - deviance(m), df.residual(red) - df.residual(m), lower.tail = FALSE))
  list(htz = htz, lr = lr, wald = fp(waldp(m, V, idx))) }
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
    if (is.null(lc)) lc <- tryCatch(clubSandwich::linear_contrast(m, vcov = "CR2", cluster = x$centrum, contrasts = C, test = "Satterthwaite"), error = function(e) { diag_add("linear_contrast mislukt", conditionMessage(e)); NULL })
    if (!is.null(lc) && "df" %in% names(lc)) { df <- as.numeric(lc$df); how <- "Satterthwaite" } else {
      df <- rep(NA_real_, nrow(C)); how <- "Satterthwaite mislukt"; diag_add("Satterthwaite mislukt: niet betrouwbaar schatbaar (alleen gevoeligheid met centra - 1)", paste(rownames(C), collapse = ", ")) }
    bad <- !is.finite(df) | df < 1
    if (any(bad) && how == "Satterthwaite") diag_add("ongeldige Satterthwaite-df: niet betrouwbaar schatbaar", paste(sprintf("%s (df %s)", rownames(C)[bad], format(df[bad], digits = 3)), collapse = ", "))
    diag_add("vrijheidsgraden", sprintf("%s: %s; %d geldig, %d ongeldig%s", paste(unique(rownames(C)[c(1, nrow(C))]), collapse = " .. "), how, sum(!bad), sum(bad),
                                        if (any(!bad)) sprintf("; df %.1f-%.1f", min(df[!bad]), max(df[!bad])) else ""))
  } else bad <- rep(FALSE, nrow(C))
  # invalid or missing Satterthwaite df: no CI or p in the primary inference ("niet betrouwbaar schatbaar"); simultaneous CI over the valid contrasts only
  q <- ifelse(bad, NA_real_, qt(.975, pmax(df, 1))); s <- if (any(!bad)) simq(S[!bad, !bad, drop = FALSE], df[!bad]) else list(q = NA_real_, how = "-")
  out <- data.table(Contrast = rownames(C), est = e, se = se, df = ifelse(bad, NA_real_, df),
                    `OR (95% BI)` = ifelse(bad, "niet betrouwbaar schatbaar", fci(e, e - q * se, e + q * se)),
                    `Simultaan 95% BI` = ifelse(bad, "-", fci(e, e - s$q * se, e + s$q * se)), p = ifelse(bad, "-", fp(2 * pt(-abs(e / se), pmax(df, 1)))),
                    dfmethode = ifelse(bad, if (how == "Satterthwaite") "ongeldige Satterthwaite-df" else how, how), simmethode = if (any(bad) && any(!bad)) paste(s$how, "(alleen geldige contrasten)") else s$how)
  dfa <- uniqueN(x$centrum) - 1; qa <- qt(.975, dfa)   # sensitivity only, never primary (CR2 models only)
  out[, `:=`(`OR (95% BI), centra - 1 (alleen gevoeligheid)` = if (cr2) fci(e, e - qa * se, e + qa * se) else "-", `p, centra - 1 (alleen gevoeligheid)` = if (cr2) fp(2 * pt(-abs(e / se), dfa)) else "-")]
  out }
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
    z <- data.table(Contrast = y$Contrast, a = y$`OR (95% BI)`, s = y$`Simultaan 95% BI`, d = ifelse(is.finite(y$df), sprintf("%.1f", y$df), "-"), p = y$p)
    nm <- c(l, "simultaan", "df", "p"); if ("Richting" %in% names(y)) { z[, r := y$Richting]; nm <- c(nm, "richting") }
    setnames(z, c("a", "s", "d", "p", if ("r" %in% names(z)) "r"), nm); out <- merge(out, z, by = "Contrast", all.x = TRUE, sort = FALSE) }
  out }
setT <- function(kn, sp) function(z, g) { S2 <- rcs_basis(rep(g, nrow(z)), kn); for (j in seq_along(sp)) set(z, j = sp[j], value = S2[, j]); z }
dfof <- function(x, k) if (k$cr2) uniqueN(x$centrum) - 1 else Inf

# temperature with the lowest standardised risk (GRID) and its 95% interval: NSIM draws from N(b, V) (V = CR2 of the HOOFD model)
minsim <- function(m, V, xx, setter) {
  b <- coef(m); ok <- names(b)[!is.na(b)]; tt <- delete.response(terms(m)); e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  Bs <- sweep(matrix(rnorm(NSIM * length(ok)), NSIM) %*% t(e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(ok))), 2, b[ok], "+")
  Xg <- lapply(GRID, function(g) model.matrix(tt, model.frame(tt, setter(copy(xx), g), xlev = m$xlevels))[, ok, drop = FALSE])
  est <- vapply(Xg, function(X) mean(plogis(X %*% b[ok])), numeric(1)); sims <- vapply(Xg, function(X) colMeans(plogis(X %*% t(Bs))), numeric(NSIM))
  am <- GRID[apply(sims, 1, which.min)]
  data.table(`Laagste risico bij (C)` = GRID[which.min(est)], `95% interval (C)` = sprintf("%g-%g", quantile(am, .025, type = 1), quantile(am, .975, type = 1)),
             `% simulaties met minimum aan de rand van het bereik` = round(100 * mean(am %in% range(GRID)), 1)) }
# 1. spline contrasts A (vs 18), B (vs previous), E (vs 24) + risk differences versus 18 C
spline_block <- function(v, x, yr, dur, risk = TRUE, kn = NULL, mins = FALSE) {
  if (is.null(kn)) kn <- as.numeric(quantile(x$temp_min, c(.05, .35, .65, .95))); if (uniqueN(kn) < 4) return(NULL)
  S <- rcs_basis(x$temp_min, kn); sp <- colnames(S); xx <- cbind(copy(x), S); terms <- c(sp, if (dur) "ca10", COVS, if (yr) "year")
  Bm <- sapply(c(GRID, 24), function(g) rcs_basis(g, kn)[1, ]); colnames(Bm) <- c(GRID, "r24"); Bm <- Bm[, !duplicated(colnames(Bm))]
  col <- function(g) Bm[, as.character(g)]
  WA <- t(sapply(GRID[-1], function(g) col(g) - col(18))); rownames(WA) <- paste0(GRID[-1], " vs 18")
  WB <- t(sapply(GRID[-1], function(g) col(g) - col(g - 1))); rownames(WB) <- paste0(GRID[-1], " vs ", GRID[-1] - 1)
  WE <- t(sapply(REF24, function(g) col(g) - col(24))); rownames(WE) <- paste0(REF24, " vs 24")
  WF <- t(sapply(setdiff(GRID, 22), function(g) col(g) - col(22))); rownames(WF) <- paste0(setdiff(GRID, 22), " vs 22")
  WD <- rcs_deriv(GRID, kn); rownames(WD) <- paste0("helling bij ", GRID, " C")
  colnames(WA) <- colnames(WB) <- colnames(WE) <- colnames(WF) <- colnames(WD) <- sp
  RA <- RB <- RE <- RF <- RD <- RK <- RK24 <- P <- list(); MN <- NULL
  for (k in FOUR) { m <- fitg(v, terms, xx, k$fe); V <- vc(m, xx, k$cr2); if (is.null(V)) next
    g1 <- globt(m, xx, V, sp, k$cr2, v, terms, k$fe); g2 <- globt(m, xx, V, sp[-1], k$cr2, v, terms, k$fe)
    P[[k$lab]] <- data.table(Model = k$lab, `p verband HTZ` = g1$htz, `p niet-lineair HTZ` = g2$htz, `p verband LR` = g1$lr, `p niet-lineair LR` = g2$lr,
                             `p verband Wald (vergelijking)` = g1$wald, `p niet-lineair Wald (vergelijking)` = g2$wald)
    for (nm in c("A", "B", "E", "F", "D")) { r <- contrasts(m, xx, V, get(paste0("W", nm)), k$cr2); if (!is.null(r)) assign(paste0("R", nm), c(get(paste0("R", nm)), list(cbind(Model = k$lab, r)))) }
    if (mins && k$fe && k$cr2) MN <- safe(minsim(m, V, xx, setT(kn, sp)), "minsim")
    if (risk && k$cr2) { r <- safe(riskset(m, V, xx, setT(kn, sp), GRID, 18, dfof(xx, k), "Temperatuur (C)"), "riskset"); if (!is.null(r)) RK[[k$lab]] <- cbind(Model = k$lab, r)
      r <- safe(riskset(m, V, xx, setT(kn, sp), GRID, 24, dfof(xx, k), "Temperatuur (C)"), "riskset"); if (!is.null(r)) RK24[[k$lab]] <- cbind(Model = k$lab, r) } }
  RD <- rbindlist(RD); if (nrow(RD)) { q <- qt(.975, RD$df); RD[, Richting := fifelse(is.na(q), "niet betrouwbaar schatbaar", fifelse(est + q * se < 0, "warmer: lager risico", fifelse(est - q * se > 0, "warmer: hoger risico", "geen aantoonbare helling")))] }
  list(p = rbindlist(P), A = rbindlist(RA), B = rbindlist(RB), E = rbindlist(RE), F = rbindlist(RF), D = RD, MN = MN, RK = rbindlist(RK), RK24 = rbindlist(RK24),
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
    sb <- safe(spline_block(v, y, FALSE, dur, risk = TRUE), "spline_block"); if (is.null(sb)) return(NULL)
    a <- sb$A[Model == "Centrum vast + CR2 (HOOFD)" & Contrast %in% paste0(c(20, 22, 24, 26, 28), " vs 18"), .(Contrast, `OR (95% BI)`, p)]
    rk <- sb$RK[Model == "Centrum vast + CR2 (HOOFD)" & `Temperatuur (C)` %in% c(18, 20, 22, 24, 26, 28)]
    data.table(Selectie = nm, Populatie = sb$n, `p verband HTZ (HOOFD)` = sb$p[Model == "Centrum vast + CR2 (HOOFD)", `p verband HTZ`],
               `Risico % bij 18/20/22/24/26/28 C (HOOFD)` = paste(cc(rk$`Risico % (95% BI)`), collapse = " / "),
               `OR vs 18 C bij 20/22/24/26/28 (HOOFD)` = paste(sprintf("%s p %s", cc(a$`OR (95% BI)`), a$p), collapse = " | ")) }))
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
  P <- R <- RK <- list(); RC <- NULL
  for (k in FOUR) { m <- fitg(v, terms, xx, k$fe); V <- vc(m, xx, k$cr2); if (is.null(V)) next
    g1 <- globt(m, xx, V, ds, k$cr2, v, terms, k$fe); g2 <- globt(m, xx, V, ds[-1], k$cr2, v, terms, k$fe)
    P[[k$lab]] <- data.table(Model = k$lab, `p verband duur HTZ` = g1$htz, `p niet-lineair duur HTZ` = g2$htz, `p verband duur LR` = g1$lr, `p niet-lineair duur LR` = g2$lr,
                             `p verband Wald (vergelijking)` = g1$wald, `p niet-lineair Wald (vergelijking)` = g2$wald)
    r <- contrasts(m, xx, V, W, k$cr2); if (!is.null(r)) R[[k$lab]] <- cbind(Model = k$lab, r)
    if (k$cr2) { r <- safe(riskset(m, V, xx, setD, grid, 20, dfof(xx, k), "Duur stilstand (min)"), "riskset"); if (!is.null(r)) RK[[k$lab]] <- cbind(Model = k$lab, r) }
    if (k$fe && k$cr2) {   # continuous curve per minute (5th-95th percentile of duration), reference 20 min
      cg <- seq(max(5, floor(quantile(xx$cadur, .05))), min(90, ceiling(quantile(xx$cadur, .95))), 1); cg <- sort(unique(c(cg, 20)))
      RC <- safe(riskset(m, V, xx, setD, cg, 20, dfof(xx, k), "Duur stilstand (min)"), "riskset curve") } }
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
  list(p = rbindlist(P), R = rbindlist(R), RK = rbindlist(RK), RC = RC, cnt = cnt, SG = SG, PB = PB, n = sprintf("%s; knopen duur %s min", nev(xx, v), paste(sprintf("%.0f", knD), collapse = "/"))) }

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

# duration curves: standardised risk per minute (HOOFD) with 95% CI; dashed line = best-fitting breakpoint (profile likelihood)
num <- function(z, i) as.numeric(vapply(strsplit(gsub("[()]", "", sub(" tot ", " ", z)), " "), `[`, "", i))
plot_dur <- function(DL, file) {
  DL <- DL[!vapply(DL, function(z) is.null(z$RC), logical(1))]; if (!length(DL)) return(invisible(NULL)); n <- length(DL); nc <- min(3, n); nr <- ceiling(n / nc)
  png(file, width = 560 * nc, height = 470 * nr, res = 110); op <- par(mfrow = c(nr, nc), mar = c(4.5, 4.5, 3, 1)); on.exit({ par(op); dev.off() })
  for (nm in names(DL)) { z <- DL[[nm]]$RC; x <- z$`Duur stilstand (min)`; r <- z$`Risico % (95% BI)`; e <- num(r, 1); lo <- num(r, 2); hi <- num(r, 3)
    plot(x, e, type = "n", ylim = c(0, max(hi, na.rm = TRUE) * 1.05), xlab = "Duur circulatiestilstand (min)", ylab = "Gestandaardiseerd risico (%)", main = nm, las = 1, bty = "l")
    polygon(c(x, rev(x)), c(lo, rev(hi)), col = "#CDEBDD", border = NA); lines(x, e, lwd = 2.5, col = "#0A5C43")
    bp <- DL[[nm]]$bp; if (is.finite(bp)) { abline(v = bp, lty = 2, col = "#3FA37C"); mtext(sprintf("omslagpunt %g min (%s)", bp, DL[[nm]]$bpci), 3, .1, cex = .75, col = "#3FA37C") }
    rug(DL[[nm]]$obs, col = "#8FCDB4") } }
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
kern_lines <- function(lab, SB, CB, RB, DB, GM, I1, SBV) {
  k <- character(0); h <- "Centrum vast + CR2 (HOOFD)"
  if (length(SBV)) {   # all model variants side by side (HOOFD): global tests and OR versus 18 C
    G <- rbindlist(lapply(names(SBV), function(id) { p <- SBV[[id]]$p[Model == h]; if (!nrow(p)) return(NULL)
      data.table(Model = id, Populatie = SBV[[id]]$n, `p verband HTZ` = p$`p verband HTZ`, `p niet-lin. HTZ` = p$`p niet-lineair HTZ`, `p verband LR` = p$`p verband LR`,
                 `p niet-lin. LR` = p$`p niet-lineair LR`, `p Wald (ter vergelijking)` = p$`p verband Wald (vergelijking)`) }))
    O <- data.table(`T (C)` = GRID[-1]); for (id in names(SBV)) { a <- SBV[[id]]$A[Model == h]; if (nrow(a)) O[, (id) := sprintf("%s p %s", a$`OR (95% BI)`, a$p)] }
    dm <- unique(unlist(lapply(SBV, function(z) z$A[Model == h, dfmethode])))
    k <- c(k, sprintf("%s: GLOBALE TOETSEN TEMPERATUURCURVE PER MODEL (HOOFD; HTZ = hoofdtoets, LR = gevoeligheid, Wald alleen ter vergelijking)", lab), pr(G),
           "OR versus 18 C per model (HOOFD; 'niet betrouwbaar schatbaar' = Satterthwaite-df ongeldig of mislukt, zie diagnostiek)", pr(O), sprintf("Vrijheidsgraden contrasten: %s", paste(dm, collapse = "; "))) }
  if (!is.null(SB) && nrow(SB$A)) { A <- SB$A[Model == h]; B <- SB$B[Model == h]; D <- SB$D[Model == h]; R <- SB$RK[Model == h]; E <- SB$E[Model == h]
    T <- data.table(`T (C)` = GRID, `OR vs 18 (95% BI)` = c("referentie", A$`OR (95% BI)`), simultaan = c("-", A$`Simultaan 95% BI`), p = c("-", A$p),
                    `Risico %` = cc(R$`Risico % (95% BI)`), `Verschil vs 18, %-punt (95% BI)` = R$`Risicoverschil, %-punt (95% BI)`, `p verschil` = R$p,
                    `OR vs vorige graad` = c("-", B$`OR (95% BI)`), `p vorige` = c("-", B$p), `Helling (OR per 1 C warmer)` = D$`OR (95% BI)`, Richting = D$Richting)
    k <- c(k, sprintf("%s, MODEL C (PRIMAIR) | %s | p verband HTZ %s, niet-lineair HTZ %s", lab, SB$n, SB$p[Model == h, `p verband HTZ`], SB$p[Model == h, `p niet-lineair HTZ`]), pr(T),
           paste0("Versus 24 C: ", paste(sprintf("%s %s p %s", E$Contrast, E$`OR (95% BI)`, E$p), collapse = " | ")),
           paste0("Versus 22 C: ", paste(sprintf("%s %s p %s", SB$F[Model == h]$Contrast, SB$F[Model == h]$`OR (95% BI)`, SB$F[Model == h]$p), collapse = " | ")),
           if (!is.null(SB$MN)) sprintf("Laagste risico bij %s C (95%% interval %s C; %s%% van simulaties aan de rand)", SB$MN$`Laagste risico bij (C)`, SB$MN$`95% interval (C)`, SB$MN$`% simulaties met minimum aan de rand van het bereik`)) }
  if (!is.null(CB) && nrow(CB$R)) { C <- CB$R[Model == h]; k <- c(k, paste0("Drie groepen: ", paste(sprintf("%s %s p %s", C$Contrast, C$`OR (95% BI)`, C$p), collapse = " | "))) }
  if (!is.null(RB) && nrow(RB$RS)) k <- c(k, "Temperatuurselectie (met duur): p verband | risico % 18/20/22/24/26/28 | OR vs 18 bij 20/22/24/26/28", sprintf("  %s: p %s | %s | %s", RB$RS$Selectie, RB$RS$`p verband HTZ (HOOFD)`, RB$RS$`Risico % bij 18/20/22/24/26/28 C (HOOFD)`, RB$RS$`OR vs 18 C bij 20/22/24/26/28 (HOOFD)`))
  if (!is.null(DB)) { P <- DB$p[Model == h]; S <- DB$SG[Model == h]; R <- DB$RK[Model == h]
    k <- c(k, sprintf("Duur (spline, 3 knopen): p verband HTZ %s, niet-lineair HTZ %s (LR %s / %s) | risico %% bij %s min: %s", P$`p verband duur HTZ`, P$`p niet-lineair duur HTZ`, P$`p verband duur LR`, P$`p niet-lineair duur LR`, paste(R$`Duur stilstand (min)`, collapse = "/"), paste(cc(R$`Risico % (95% BI)`), collapse = " / ")),
           paste0("Duur gesegmenteerd bij 25 min: ", paste(sprintf("%s %s p %s", S$Contrast, S$`OR (95% BI)`, S$p), collapse = " | ")),
           sprintf("Omslagpunt profiel-likelihood: %s min (95%% BI %s)", DB$PB$`Best passend omslagpunt (min)`, DB$PB$`95% profiel-BI (min)`)) }
  if (!is.null(GM)) k <- c(k, paste0("GAM: ", paste(sprintf("%s edf %s p %s", GM$st$Term, GM$st$edf, GM$st$p), collapse = " | ")))
  if (!is.null(I1) && nrow(I1)) { I <- I1[Model == h]; k <- c(k, paste0("Interactie diep x gelijktijdige chirurgie (stilstand): ", paste(sprintf("%s %s p %s", I$Contrast, I$`OR (95% BI)`, I$p), collapse = " | "))) }
  c(k, "") }
# missing data: per variable, and included versus excluded patients (complete case)
miss_block <- function(xall, xg) {
  vv <- c(age10 = "Leeftijd", female = "Geslacht", logit_es2 = "EuroSCORE II", redo = "Eerdere hartchirurgie", centrum = "Centrum", year = "Operatiejaar",
          temp_min = "Nadirtemperatuur", arrest = "Stilstand ja/nee")
  M <- data.table(Variabele = vv, Ontbrekend = vapply(names(vv), function(z) sum(is.na(xall[[z]])), integer(1)))[, `%` := round(100 * Ontbrekend / nrow(xall), 1)]
  M <- rbind(M, data.table(Variabele = "Duur stilstand (bij stilstand)", Ontbrekend = xall[arrest %in% 1, sum(is.na(cadur))], `%` = round(100 * xall[arrest %in% 1, mean(is.na(cadur))], 1)))
  inc <- xall$id_tmp %in% xg$id_tmp
  pt <- function(a, b, cont) tryCatch(if (cont) wilcox.test(a, b)$p.value else { t <- table(c(rep(0, length(a)), rep(1, length(b))), c(a, b)); if (min(dim(t)) < 2) NA else suppressWarnings(if (min(chisq.test(t)$expected) < 5) fisher.test(t)$p.value else chisq.test(t)$p.value) }, error = function(e) NA)
  row <- function(lab, z, cont) { a <- z[inc]; b <- z[!inc]; a <- a[!is.na(a)]; b <- b[!is.na(b)]
    f <- function(u) if (!length(u)) "-" else if (cont) sprintf("%.1f [%.1f-%.1f]", median(u), quantile(u, .25), quantile(u, .75)) else sprintf("%d/%d (%.1f%%)", sum(u == 1), length(u), 100 * mean(u == 1))
    data.table(Kenmerk = lab, Geincludeerd = f(a), Uitgesloten = f(b), p = fp(pt(a, b, cont))) }
  C <- rbind(row("Leeftijd, jaar", xall$age10 * 10, TRUE), row("Vrouw", xall$female, FALSE), row("EuroSCORE II (logit)", xall$logit_es2, TRUE), row("Eerdere hartchirurgie", xall$redo, FALSE),
             row("Operatiejaar", xall$year, TRUE), rbindlist(lapply(names(OUTS), function(o) row(OUTS[[o]], xall[[o]], FALSE))))
  list(M = M, C = C, n = sprintf("%d van %d patienten geincludeerd (%.1f%%)", sum(inc), nrow(xall), 100 * mean(inc))) }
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
  if (HERCODEER) sprintf("HERCODERING: %d non-acute patienten met stilstand 'nee' maar duur > %d min als stilstand 'ja' meegeteld (%d centra).", N_HERC$n, HERC_MIN, N_HERC$centra) else "ZONDER hercodering van stilstand (gevoeligheidsanalyse).",
  "Primair model: spline nadirtemperatuur (4 knopen) + duur stilstand per 10 min + leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie + centrum vast; CR2 (HOOFD); stilstand met geregistreerde duur.",
  "Modellen: A = alle stilstand zonder duur; B = bekende duur zonder correctie; C = bekende duur met correctie (PRIMAIR); D = C + operatiejaar; zelfde splineknopen. Globale toets: HTZ (hoofd), LR (gevoeligheid), Wald alleen ter vergelijking.",
  "OR: Satterthwaite-df per contrast; ongeldige of mislukte df = 'niet betrouwbaar schatbaar' (centra - 1 alleen als gevoeligheid in CSV; zie diagnostiek); simultaan = 95% BI over de reeks. Risicoverschil: gestandaardiseerd, deltamethode. Volledige uitvoer (alle modelvarianten): overzicht_artikel3a_ref18.txt.", "")
if (isTRUE(getOption("ref18.quick"))) { POPS <- POPS[2]; P0S <- P0S[1]; OUTS <- OUTS[intersect(c("dzh", "comp_mmm"), names(OUTS))] }   # test option only
for (pp in POPS) for (P0 in P0S) {
  lab <- sprintf("%s | %d-%d", pp$lab, P0, P1); tag <- paste0(pp$tag, "_", P0); log_msg(lab)
  xall <- d0[year >= P0 & year <= P1 & (conc == 0L | !pp$iso) & (strict | !pp$strict)]
  xg <- xall[complete.cases(xall[, c(COVS, "centrum", "temp_min", "arrest", "year"), with = FALSE])]
  out <- c(out, sprintf("######################## %s: %d patienten; %d met covariaten, temperatuur en stilstand ja/nee bekend; %d met stilstand ########################",
                        lab, nrow(xall), nrow(xg), sum(xg$arrest == 1)), "")
  HEAT <- list(); DURC <- list(); kern <- c(kern, sprintf("######## %s ########", lab))
  MB <- miss_block(xall, xg); wo(MB$M, paste0("0_ontbrekend_", tag)); wo(MB$C, paste0("0_in_vs_uitgesloten_", tag))
  out <- c(out, sprintf("0. ONTBREKENDE GEGEVENS EN COMPLETE CASE (%s)", MB$n), pr(MB$M), "", pr(MB$C), "")
  kern <- c(kern, sprintf("Ontbrekende gegevens: %s; %s", MB$n, paste(sprintf("%s %d (%.1f%%)", MB$M$Variabele, MB$M$Ontbrekend, MB$M$`%`)[MB$M$Ontbrekend > 0], collapse = "; ")), "")
  for (v in names(OUTS)) {
    SBp <- CBp <- RBp <- DBp <- GMp <- I1p <- NULL; SBV <- list(); CTX <- paste(tag, v)
    xv <- odat(xg, v); xa <- xv[arrest == 1]; xa[, centrum := droplevels(centrum)]; xd <- xa[!is.na(ca10)]; xd[, centrum := droplevels(centrum)]
    out <- c(out, sprintf("==== %s ====", OUTS[[v]]), "")
    knA <- if (nrow(xa)) as.numeric(quantile(xa$temp_min, c(.05, .35, .65, .95))) else NULL   # fixed knots for models A-D
    for (mv in VARS) { CTX <- paste(tag, v, "model", mv$id)
      x <- if (mv$pop == "duur") xd else xa; sfx <- paste0(v, "_model", sub("\\+", "_", mv$id), "_", tag)
      if (sum(x[[v]] == 1) < MIN_EV) { out <- c(out, sprintf("-- %s: minder dan %d events --", mv$lab, MIN_EV), ""); next }
      SB <- safe(spline_block(v, x, mv$yr, mv$dur, kn = knA, mins = mv$id %in% c("A", "C")), "spline_block"); if (!is.null(SB)) SBV[[mv$id]] <- SB
      if (!is.null(SB)) {
        for (nm in c("A", "B", "E", "F", "D")) wo(cbind(Uitkomst = OUTS[[v]], Reeks = nm, SB[[nm]]), paste0("1", nm, "_", sfx)); wo(SB$MN, paste0("1M_laagste_risico_", sfx)); wo(cbind(Uitkomst = OUTS[[v]], SB$RK), paste0("1A_risicoverschil_", sfx)); wo(cbind(Uitkomst = OUTS[[v]], SB$RK24), paste0("1E_risicoverschil_", sfx))
        out <- c(out, sprintf("-- %s (%s) --", toupper(mv$lab), SB$n), "1. Spline: globale toetsen (HTZ = hoofdtoets; LR = gevoeligheid; asymptotische Wald alleen ter vergelijking)", pr(SB$p), "",
                 "1A. ELKE GRAAD VERSUS 18 C: ODDS RATIO", pr(side(SB$A)), "",
                 "1A. ELKE GRAAD VERSUS 18 C: GESTANDAARDISEERD RISICO EN ABSOLUUT RISICOVERSCHIL", pr(rk_side(SB$RK)), "",
                 "1B. ELKE GRAAD VERSUS DE VORIGE GRAAD", pr(side(SB$B)), "",
                 "1C. AFGELEIDE VAN DE CURVE: OR PER 1 C WARMER BIJ ELKE TEMPERATUUR (richting op basis van puntsgewijs 95% BI)", pr(side(SB$D)), "",
                 "1E. VERSUS 24 C (contrasten zoals Seese et al.): ODDS RATIO", pr(side(SB$E)), "",
                 "1F. VERSUS 22 C: ODDS RATIO", pr(side(SB$F)), "",
                 "1M. TEMPERATUUR MET LAAGSTE GESTANDAARDISEERD RISICO (HOOFD; 95% interval uit simulatie)", pr(SB$MN), "",
                 "1E. VERSUS 24 C: GESTANDAARDISEERD RISICO EN ABSOLUUT RISICOVERSCHIL", pr(rk_side(SB$RK24)), "") }
      CB <- safe(cat_block(v, x, mv$yr, mv$dur), "cat_block")
      if (mv$id == "C") { SBp <- SB; CBp <- CB }
      if (!is.null(CB) && nrow(CB$R)) { wo(cbind(Uitkomst = OUTS[[v]], CB$R), paste0("3_drie_groepen_", sfx))
        out <- c(out, "3. DRIE GROEPEN (diep <=20 C = referentie; laag-matig >20-24 C; hoog-matig >24-28 C)", pr(CB$cnt), pr(side(CB$R)), "") }
      BB <- safe(band_block(v, x, mv$yr, mv$dur), "band_block")
      if (!is.null(BB) && nrow(BB$R)) { wo(cbind(Uitkomst = OUTS[[v]], BB$R), paste0("3_groepen_vs18_", sfx))
        out <- c(out, "3b. TEMPERATUURGROEPEN VERSUS <=18 C", pr(BB$cnt), pr(side(BB$R)), "") }
    }
    if (!pp$strict) {
      for (dur in c(FALSE, TRUE)) { x <- if (dur) xd else xa; if (sum(x[[v]] == 1) < MIN_EV) next
        RB <- safe(range_block(v, x, dur), "range_block"); if (is.null(RB)) next; if (dur) RBp <- RB
        sfx <- paste0(v, if (dur) "_metduur_" else "_zonderduur_", tag); wo(RB$obs, paste0("2_aantallen_per_graad_", sfx)); wo(RB$RS, paste0("2_selectie_", sfx))
        out <- c(out, sprintf("2. INVLOED VAN TEMPERATUREN ONDER 18 C (%s duur, zonder jaar)", if (dur) "met" else "zonder"), "Waargenomen aantallen per afgeronde graad", pr(RB$obs), "",
                 "Spline herhaald per temperatuurselectie (knopen opnieuw geschat)", pr(RB$RS), "")
        if (!is.null(RB$lt)) out <- c(out, "Temperaturen <18 C als aparte groep (referentie 18-20 C)", pr(RB$lt$cnt), pr(side(RB$lt$R)), "") }
      if (sum(xd[[v]] == 1) >= MIN_EV) {
        for (yr in c(FALSE, TRUE)) { DB <- safe(dur_block(v, xd, yr), "dur_block"); if (is.null(DB)) next; if (!yr) { DBp <- DB; DURC[[OUTS[[v]]]] <- list(RC = DB$RC, bp = DB$PB$`Best passend omslagpunt (min)`, bpci = DB$PB$`95% profiel-BI (min)`, obs = xd$cadur[xd$cadur <= 90]) }
          sfx <- paste0(v, if (yr) "_metjaar_" else "_zonderjaar_", tag); wo(cbind(Uitkomst = OUTS[[v]], DB$R), paste0("4_duur_or_", sfx)); wo(cbind(Uitkomst = OUTS[[v]], DB$RK), paste0("4_duur_risico_", sfx))
          out <- c(out, sprintf("4. DUUR STILSTAND ALS SPLINE (referentie 20 min; + nadirtemperatuur als spline; %s; %s)", if (yr) "met jaar" else "zonder jaar", DB$n), pr(DB$p), pr(side(DB$R)), pr(rk_side(DB$RK)), "",
                   "4b. Aantallen per duurinterval", pr(DB$cnt), "", "4c. Gesegmenteerd model, omslagpunt 25 min (extern gemotiveerd; geen veilige tijdsgrens)", pr(DB$SG), "",
                   "4d. Profiel-likelihood over mogelijke omslagpunten (centrum vast): onzekerheid rond een omslagpunt", pr(DB$PB), "")
          if (!is.null(DB$RC)) { wo(cbind(Uitkomst = OUTS[[v]], DB$RC), paste0("4_duur_curve_per_minuut_", sfx)); out <- c(out, "4e. Duurcurve per minuut (HOOFD; referentie 20 min)", pr(DB$RC), "") }
          wo(cbind(Uitkomst = OUTS[[v]], DB$SG), paste0("4_duur_segment25_", sfx)); wo(cbind(Uitkomst = OUTS[[v]], DB$PB), paste0("4_duur_omslagpunt_", sfx)) }
        GB <- safe(grid_block(v, xd), "grid_block")
        if (!is.null(GB) && nrow(GB)) { wo(cbind(Uitkomst = OUTS[[v]], GB), paste0("5_raster_temp_duur_", v, "_", tag))
          out <- c(out, sprintf("5. GESTANDAARDISEERD RISICO PER TEMPERATUUR EN DUUR (lineaire interactie, zonder jaar); alleen waar >= %d patienten binnen +-2 C en +-10 min", MIN_CELL),
                   pr(dcast(GB, Model + `p interactie` + `Duur (min)` ~ paste0(`Temperatuur (C)`, " C"), value.var = "Risico % (95% BI)")), "") }
        if (HAS_GAM && v %in% GAM_OUT) { GM <- safe(gam_block(v, xd), "gam_block")
          if (!is.null(GM)) { GMp <- GM; HEAT[[OUTS[[v]]]] <- GM$H; wo(cbind(Uitkomst = OUTS[[v]], GM$H[, !"risk"]), paste0("5b_gam_", v, "_", tag))
            out <- c(out, sprintf("5b. GAM (exploratief): s(temperatuur) + s(duur) + ti(temperatuur, duur) + covariaten + centrum; REML (%s). Onzekerheid modelgebaseerd (geen correctie voor clustering)", GM$n), pr(GM$st), "",
                     sprintf("Gestandaardiseerd risico %% (95%% BI); alleen waar >= %d patienten binnen +-2 C en +-10 min", MIN_CELL),
                     pr(dcast(GM$H, `Temperatuur (C)` ~ paste0(`Duur (min)`, " min"), value.var = "Risico % (95% BI)")), "") } }
        C1 <- safe(cat_block(v, xd, FALSE, FALSE), "cat_block"); C2 <- safe(cat_block(v, xd, FALSE, TRUE), "cat_block")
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
          I1 <- safe(inter_block(v, xdm, yr, NULL), "inter_block"); I2 <- safe(inter_block(v, xall2, yr, "arrest"), "inter_block"); if (!yr) I1p <- I1
          if (!is.null(I1)) { wo(cbind(Uitkomst = OUTS[[v]], I1), paste0("6_interactie_stilstand_", v, if (yr) "_metjaar_" else "_zonderjaar_", tag))
            out <- c(out, sprintf("6a. Stilstand, diep versus matig, %s", if (yr) "met jaar" else "zonder jaar"), pr(I1), "") }
          if (!is.null(I2)) { wo(cbind(Uitkomst = OUTS[[v]], I2), paste0("6_interactie_allept_", v, if (yr) "_metjaar_" else "_zonderjaar_", tag))
            out <- c(out, sprintf("6b. Alle patienten, diep versus niet-diep (+ stilstand ja/nee; %s), %s", nev(xall2, v), if (yr) "met jaar" else "zonder jaar"), pr(I2), "") } } } }
    kern <- c(kern, kern_lines(OUTS[[v]], SBp, CBp, RBp, DBp, GMp, I1p, SBV))
  }
  if (length(DURC)) try(plot_dur(DURC, file.path(out_dir(SUB), paste0("figuur_duur_spline_", tag, ".png"))), silent = TRUE)
  if (length(HEAT)) plot_heat(HEAT, file.path(out_dir(SUB), paste0("figuur_gam_heatmap_temperatuur_duur_", tag, ".png")))
}
out <- c(out, sprintf("Tabellen (CSV) en heatmaps (PNG) in: %s", normalizePath(out_dir(SUB))), sprintf("Eenjaarssterfte t/m operatiejaar %d. Complete case. Alle analyses exploratief.", D1Y_LAST))
f_out <- file.path(out_dir(SUB), "overzicht_artikel3a_ref18.txt")
DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek_modellen")
DS <- if (nrow(DG)) DG[Type != "vrijheidsgraden", .N, by = Type][order(-N)] else data.table(Type = "geen meldingen", N = 0L)
DF <- if (nrow(DG)) DG[Type == "vrijheidsgraden", .N, by = .(Methode = fcase(grepl("Satterthwaite mislukt", Melding), "Satterthwaite mislukt (niet betrouwbaar schatbaar)",
                                                                             !grepl(" 0 ongeldig", Melding, fixed = TRUE), "Satterthwaite, deels ongeldige df (niet betrouwbaar schatbaar)", default = "Satterthwaite, alle df geldig"))] else NULL
kern <- c(kern, "DIAGNOSTIEK (volledig: diagnostiek_modellen.csv): aantal meldingen per type", pr(DS), "Gebruikte vrijheidsgraden voor contrastreeksen", pr(DF), "")
out <- c(out, "DIAGNOSTIEK", pr(DS), pr(DF))
f_kern <- file.path(out_dir(SUB), "kern_artikel3a_ref18.txt")
writeLines(out, f_out); writeLines(kern, f_kern); cat(kern, sep = "\n")
cat("\nDEEL 1 KLAAR.\n  Kerntabellen (hierboven):", normalizePath(f_kern), "\n  Volledige uitvoer:", normalizePath(f_out), "\n")

# =============================================================================
# DEEL 2: NADIRTEMPERATUUR 18-34 C, ALLE PATIENTEN (met en zonder stilstand). Own helpers and settings inside local().
# =============================================================================
tryCatch(local({
  SUB <- if (HERCODEER) "paper3a_ref18_breed_hercod" else "paper3a_ref18_breed"; log_msg("DEEL 2: 18-34 C, alle patienten")
  GRID <- 18:34; REF24 <- setdiff(GRID, 24)
  BR <- c(-Inf, 18, 20, 22, 24, 26, 28, 30, 32, Inf); LB <- c("<=18", "18.1-20", "20.1-22", "22.1-24", "24.1-26", "26.1-28", "28.1-30", "30.1-32", ">32")
  FOUR <- list(list(lab = "Naief", fe = FALSE, cr2 = FALSE), list(lab = "Zonder centrum, CR2", fe = FALSE, cr2 = TRUE),
               list(lab = "Centrum vast", fe = TRUE, cr2 = FALSE), list(lab = "Centrum vast + CR2 (HOOFD)", fe = TRUE, cr2 = TRUE))
  ROB <- Filter(function(k) k$cr2, FOUR); SHOW <- sapply(ROB, `[[`, "lab"); H <- "Centrum vast + CR2 (HOOFD)"
  VARS <- list(list(id = "I", extra = "arrest", yr = FALSE, sel = "alle", lab = "Model I (PRIMAIR 18-34): alle patienten, + stilstand ja/nee"),
               list(id = "II", extra = NULL, yr = FALSE, sel = "alle", lab = "Model II: alle patienten, zonder correctie voor stilstand"),
               list(id = "III", extra = "arrest", yr = TRUE, sel = "alle", lab = "Model III: model I + operatiejaar"),
               list(id = "IV", extra = "arrest", yr = FALSE, sel = "18-34", lab = "Model IV: model I, alleen nadir 18-34 C (knopen opnieuw)"),
               list(id = "V", extra = "arrest", yr = FALSE, sel = "overlap", lab = "Model V: model I, alleen centra met >=5 pt <=24 C en >=5 pt >28 C"))

  # ---- helpers (identical to deel 1) -------------------------------------------------------
  cc <- function(x) sub(" \\(", "(", gsub(" tot ", " to ", x))   # compact "est (lo-hi)": keeps the 95% CI
  fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
  fci <- function(e, lo, hi) ifelse(is.na(e) | !is.finite(lo) | !is.finite(hi) | abs(e) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf("%.2f (%.2f-%.2f)", exp(e), exp(lo), exp(hi)))
  fpp <- function(e, lo, hi) sprintf("%.1f (%.1f tot %.1f)", 100 * e, 100 * lo, 100 * hi)
  pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
  # diagnostics: every warning, non-convergence, aliased coefficient, failed analysis and the df method actually used
  DIAG <- list(); CTX <- ""
  diag_add <- function(type, msg) DIAG[[length(DIAG) + 1]] <<- data.table(Context = CTX, Type = type, Melding = substr(paste(msg, collapse = " "), 1, 400))
  safe <- function(expr, what) tryCatch(expr, error = function(e) { diag_add(paste("analyse mislukt:", what), conditionMessage(e)); NULL })
  fitg <- function(y, terms, x, fe) { f <- paste(y, "~", paste(c(terms, if (fe) "centrum"), collapse = " + "))
    m <- withCallingHandlers(glm(as.formula(f), binomial, x), warning = function(w) { diag_add("waarschuwing glm", paste(conditionMessage(w), "|", f)); invokeRestart("muffleWarning") })
    if (!isTRUE(m$converged)) diag_add("niet geconvergeerd", f)
    na <- names(coef(m))[is.na(coef(m))]; if (length(na)) diag_add("ontbrekende coefficient(en)", paste(paste(na, collapse = ", "), "|", f))
    m }
  vc <- function(m, x, cr2) { b <- coef(m); ok <- names(b)[!is.na(b)]
    V <- if (cr2) tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) { diag_add("CR2-variantie mislukt", conditionMessage(e)); NULL }) else vcov(m)
    if (is.null(V)) NULL else V[ok, ok, drop = FALSE] }
  # global tests of a set of coefficients: HTZ (CR2, main), likelihood ratio (sensitivity), asymptotic Wald (comparison only)
  globt <- function(m, x, V, idx, cr2, y, terms, fe) {
    b <- coef(m); idx <- idx[idx %in% names(b)[!is.na(b)]]; if (!length(idx)) return(list(htz = "-", lr = "-", wald = "-"))
    htz <- "-"
    if (cr2) { w <- tryCatch(clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(idx), vcov = "CR2", cluster = x$centrum, test = "HTZ"),
                             error = function(e) { diag_add("HTZ mislukt", conditionMessage(e)); NULL })
      if (!is.null(w)) htz <- sprintf("%s (df %.1f)", fp(as.numeric(w$p_val[1])), as.numeric(w$df_denom[1])) }
    red <- safe(fitg(y, setdiff(terms, idx), x, fe), "LR gereduceerd model")
    lr <- if (is.null(red)) "-" else fp(pchisq(deviance(red) - deviance(m), df.residual(red) - df.residual(m), lower.tail = FALSE))
    list(htz = htz, lr = lr, wald = fp(waldp(m, V, idx))) }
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
      if (is.null(lc)) lc <- tryCatch(clubSandwich::linear_contrast(m, vcov = "CR2", cluster = x$centrum, contrasts = C, test = "Satterthwaite"), error = function(e) { diag_add("linear_contrast mislukt", conditionMessage(e)); NULL })
      if (!is.null(lc) && "df" %in% names(lc)) { df <- as.numeric(lc$df); how <- "Satterthwaite" } else {
        df <- rep(NA_real_, nrow(C)); how <- "Satterthwaite mislukt"; diag_add("Satterthwaite mislukt: niet betrouwbaar schatbaar (alleen gevoeligheid met centra - 1)", paste(rownames(C), collapse = ", ")) }
      bad <- !is.finite(df) | df < 1
      if (any(bad) && how == "Satterthwaite") diag_add("ongeldige Satterthwaite-df: niet betrouwbaar schatbaar", paste(sprintf("%s (df %s)", rownames(C)[bad], format(df[bad], digits = 3)), collapse = ", "))
      diag_add("vrijheidsgraden", sprintf("%s: %s; %d geldig, %d ongeldig%s", paste(unique(rownames(C)[c(1, nrow(C))]), collapse = " .. "), how, sum(!bad), sum(bad),
                                          if (any(!bad)) sprintf("; df %.1f-%.1f", min(df[!bad]), max(df[!bad])) else ""))
    } else bad <- rep(FALSE, nrow(C))
    # invalid or missing Satterthwaite df: no CI or p in the primary inference ("niet betrouwbaar schatbaar"); simultaneous CI over the valid contrasts only
    q <- ifelse(bad, NA_real_, qt(.975, pmax(df, 1))); s <- if (any(!bad)) simq(S[!bad, !bad, drop = FALSE], df[!bad]) else list(q = NA_real_, how = "-")
    out <- data.table(Contrast = rownames(C), est = e, se = se, df = ifelse(bad, NA_real_, df),
                      `OR (95% BI)` = ifelse(bad, "niet betrouwbaar schatbaar", fci(e, e - q * se, e + q * se)),
                      `Simultaan 95% BI` = ifelse(bad, "-", fci(e, e - s$q * se, e + s$q * se)), p = ifelse(bad, "-", fp(2 * pt(-abs(e / se), pmax(df, 1)))),
                      dfmethode = ifelse(bad, if (how == "Satterthwaite") "ongeldige Satterthwaite-df" else how, how), simmethode = if (any(bad) && any(!bad)) paste(s$how, "(alleen geldige contrasten)") else s$how)
    dfa <- uniqueN(x$centrum) - 1; qa <- qt(.975, dfa)   # sensitivity only, never primary (CR2 models only)
    out[, `:=`(`OR (95% BI), centra - 1 (alleen gevoeligheid)` = if (cr2) fci(e, e - qa * se, e + qa * se) else "-", `p, centra - 1 (alleen gevoeligheid)` = if (cr2) fp(2 * pt(-abs(e / se), dfa)) else "-")]
    out }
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
      z <- data.table(Contrast = y$Contrast, a = y$`OR (95% BI)`, s = y$`Simultaan 95% BI`, d = ifelse(is.finite(y$df), sprintf("%.1f", y$df), "-"), p = y$p)
      nm <- c(l, "simultaan", "df", "p"); if ("Richting" %in% names(y)) { z[, r := y$Richting]; nm <- c(nm, "richting") }
      setnames(z, c("a", "s", "d", "p", if ("r" %in% names(z)) "r"), nm); out <- merge(out, z, by = "Contrast", all.x = TRUE, sort = FALSE) }
    out }
  setT <- function(kn, sp) function(z, g) { S2 <- rcs_basis(rep(g, nrow(z)), kn); for (j in seq_along(sp)) set(z, j = sp[j], value = S2[, j]); z }
  dfof <- function(x, k) if (k$cr2) uniqueN(x$centrum) - 1 else Inf

  NSIM <- 1000
  # temperature with the lowest standardised risk (GRID) and its 95% interval: NSIM draws from N(b, V) (V = CR2 of the HOOFD model)
  minsim <- function(m, V, xx, setter) {
    b <- coef(m); ok <- names(b)[!is.na(b)]; tt <- delete.response(terms(m)); e <- eigen((V + t(V)) / 2, symmetric = TRUE)
    Bs <- sweep(matrix(rnorm(NSIM * length(ok)), NSIM) %*% t(e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(ok))), 2, b[ok], "+")
    Xg <- lapply(GRID, function(g) model.matrix(tt, model.frame(tt, setter(copy(xx), g), xlev = m$xlevels))[, ok, drop = FALSE])
    est <- vapply(Xg, function(X) mean(plogis(X %*% b[ok])), numeric(1)); sims <- vapply(Xg, function(X) colMeans(plogis(X %*% t(Bs))), numeric(NSIM))
    am <- GRID[apply(sims, 1, which.min)]
    data.table(`Laagste risico bij (C)` = GRID[which.min(est)], `95% interval (C)` = sprintf("%g-%g", quantile(am, .025, type = 1), quantile(am, .975, type = 1)),
               `% simulaties met minimum aan de rand van het bereik` = round(100 * mean(am %in% range(GRID)), 1)) }
  # ---- 18-34 C blocks -----------------------------------------------------------------------------------
  spline_breed <- function(v, x, extra, yr, kn = NULL) {
    if (is.null(kn)) kn <- as.numeric(quantile(x$temp_min, c(.05, .35, .65, .95))); if (uniqueN(kn) < 4) return(NULL)
    S <- rcs_basis(x$temp_min, kn); sp <- colnames(S); xx <- cbind(copy(x), S); terms <- c(sp, extra, COVS, if (yr) "year")
    Bm <- sapply(GRID, function(g) rcs_basis(g, kn)[1, ]); colnames(Bm) <- GRID; col <- function(g) Bm[, as.character(g)]
    WA <- t(sapply(GRID[-1], function(g) col(g) - col(18))); rownames(WA) <- paste0(GRID[-1], " vs 18")
    WB <- t(sapply(GRID[-1], function(g) col(g) - col(g - 1))); rownames(WB) <- paste0(GRID[-1], " vs ", GRID[-1] - 1)
    WE <- t(sapply(REF24, function(g) col(g) - col(24))); rownames(WE) <- paste0(REF24, " vs 24")
    WF <- t(sapply(setdiff(GRID, 22), function(g) col(g) - col(22))); rownames(WF) <- paste0(setdiff(GRID, 22), " vs 22")
    WD <- rcs_deriv(GRID, kn); rownames(WD) <- paste0("helling bij ", GRID, " C")
    colnames(WA) <- colnames(WB) <- colnames(WE) <- colnames(WF) <- colnames(WD) <- sp
    RA <- RB <- RE <- RF <- RD <- RK <- P <- list(); MN <- NULL
    for (k in FOUR) { m <- fitg(v, terms, xx, k$fe); V <- vc(m, xx, k$cr2); if (is.null(V)) next
      g1 <- globt(m, xx, V, sp, k$cr2, v, terms, k$fe); g2 <- globt(m, xx, V, sp[-1], k$cr2, v, terms, k$fe)
      P[[k$lab]] <- data.table(Model = k$lab, `p verband HTZ` = g1$htz, `p niet-lineair HTZ` = g2$htz, `p verband LR` = g1$lr, `p niet-lineair LR` = g2$lr,
                               `p verband Wald (vergelijking)` = g1$wald, `p niet-lineair Wald (vergelijking)` = g2$wald)
      for (nm in c("A", "B", "E", "F", "D")) { r <- contrasts(m, xx, V, get(paste0("W", nm)), k$cr2); if (!is.null(r)) assign(paste0("R", nm), c(get(paste0("R", nm)), list(cbind(Model = k$lab, r)))) }
      if (k$fe && k$cr2) MN <- safe(minsim(m, V, xx, setT(kn, sp)), "minsim")
      if (k$cr2) { r <- safe(riskset(m, V, xx, setT(kn, sp), GRID, 18, dfof(xx, k), "Temperatuur (C)"), "riskset"); if (!is.null(r)) RK[[k$lab]] <- cbind(Model = k$lab, r) } }
    RD <- rbindlist(RD); if (nrow(RD)) { q <- qt(.975, RD$df); RD[, Richting := fifelse(is.na(q), "niet betrouwbaar schatbaar", fifelse(est + q * se < 0, "warmer: lager risico", fifelse(est - q * se > 0, "warmer: hoger risico", "geen aantoonbare helling")))] }
    sup <- vapply(GRID, function(g) sum(abs(x$temp_min - g) <= 1), integer(1))
    list(p = rbindlist(P), A = rbindlist(RA), B = rbindlist(RB), E = rbindlist(RE), F = rbindlist(RF), D = RD, MN = MN, RK = rbindlist(RK), sup = sup,
         n = sprintf("%s; knopen %s C", nev(xx, v), paste(sprintf("%.1f", kn), collapse = "/"))) }
  band_breed <- function(v, x, extra) {
    x <- copy(x); x[, band := factor(cut(temp_min, BR, LB, right = TRUE), LB)]; x[, band := droplevels(band)]
    if (levels(x$band)[1] != LB[1]) return(NULL)
    cnt <- x[, .(n = .N, `Met stilstand` = sum(arrest == 1), Events = sum(get(v) == 1), `%` = round(100 * mean(get(v) == 1), 1), Centra = uniqueN(centrum)), by = .(Temperatuurgroep = band)][order(Temperatuurgroep)]
    terms <- c("band", extra, COVS); lv <- levels(x$band)[-1]
    R <- rbindlist(lapply(FOUR, function(k) { m <- fitg(v, terms, x, k$fe); V <- vc(m, x, k$cr2); if (is.null(V)) return(NULL)
      W <- diag(length(lv)); dimnames(W) <- list(paste0(lv, " vs ", LB[1]), paste0("band", lv)); r <- contrasts(m, x, V, W, k$cr2)
      if (is.null(r)) NULL else cbind(Model = k$lab, r) }))
    list(cnt = cnt, R = R) }
  miss_breed <- function(xall, xg) {
    vv <- c(age10 = "Leeftijd", female = "Geslacht", logit_es2 = "EuroSCORE II", redo = "Eerdere hartchirurgie", centrum = "Centrum", year = "Operatiejaar",
            temp_min = "Nadirtemperatuur", arrest = "Stilstand ja/nee")
    M <- data.table(Variabele = vv, Ontbrekend = vapply(names(vv), function(z) sum(is.na(xall[[z]])), integer(1)))[, `%` := round(100 * Ontbrekend / nrow(xall), 1)]
    list(M = M, n = sprintf("%d van %d patienten geincludeerd (%.1f%%)", nrow(xg), nrow(xall), 100 * nrow(xg) / nrow(xall))) }
  wo <- function(x, name) if (!is.null(x) && nrow(x)) write_out(x, SUB, name)
  rk_side <- function(RK) { if (is.null(RK) || !nrow(RK)) return(NULL); RK[, -c("p"), with = FALSE][, p := RK$p][] }
  sel_data <- function(x, sel) { y <- switch(sel, alle = x, `18-34` = x[temp_min >= 18 & temp_min <= 34],
    overlap = { ov <- x[, .(koud = sum(temp_min <= 24), warm = sum(temp_min > 28)), by = centrum][koud >= 5 & warm >= 5, centrum]; x[centrum %in% ov] })
    y <- copy(y); y[, centrum := droplevels(centrum)]; y }
  pick <- function(a, gs) { z <- a[Contrast %in% paste0(gs, " vs 18")]; paste(sprintf("%s %s p %s", sub(" vs 18", "", z$Contrast), cc(z$`OR (95% BI)`), z$p), collapse = " | ") }

  # ---- run -------------------------------------------------------------------------------------------
  P0S <- c(min(CONFIG$study_years), 2018L); P1 <- max(CONFIG$study_years)
  if (isTRUE(getOption("breed.quick"))) { P0S <- P0S[1]; OUTS <- OUTS[intersect(c("dzh", "comp_mmm"), names(OUTS))] }   # test option only
  hdr <- c(sprintf("ARTIKEL 3a (EXPLORATIEF): NADIRTEMPERATUUR 18-34 C MET 18 C ALS REFERENTIE - ALLE PATIENTEN (MET EN ZONDER STILSTAND) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
    if (HERCODEER) sprintf("HERCODERING: %d non-acute patienten met stilstand 'nee' maar duur > %d min als stilstand 'ja' meegeteld (%d centra).", N_HERC$n, HERC_MIN, N_HERC$centra) else "ZONDER hercodering van stilstand.",
    "Alle boogoperaties (met en zonder gelijktijdige chirurgie), non-acuut (D1). Correctie: leeftijd, geslacht, EuroSCORE II (logit), eerdere hartchirurgie; model I ook stilstand ja/nee.",
    "Spline 4 knopen (5/35/65/95e percentiel). OR: CR2 met Satterthwaite-df per contrast; ongeldige df = 'niet betrouwbaar schatbaar'. Risico: gestandaardiseerd (eigen stilstandstatus), deltamethode.",
    "HOOFD = centrum vast + CR2. 'n +-1 C' = patienten met nadir binnen 1 C van die temperatuur (ondersteuning). Complete case.", "")
  out <- hdr; kern <- hdr
  for (P0 in P0S) {
    lab <- sprintf("ALLE BOOGOPERATIES, ALLE PATIENTEN | %d-%d", P0, P1); tag <- paste0("alleboog_", P0); log_msg(lab)
    xall <- d0[year >= P0 & year <= P1]
    xg <- xall[complete.cases(xall[, c(COVS, "centrum", "temp_min", "arrest", "year"), with = FALSE])]
    MB <- miss_breed(xall, xg); wo(MB$M, paste0("0_ontbrekend_", tag))
    obs <- xg[, .(n = .N, `Met stilstand` = sum(arrest == 1)), by = .(T = fifelse(temp_min < 17.5, "<18", fifelse(temp_min >= 34.5, ">34", as.character(round(temp_min)))))]
    obs <- obs[order(fifelse(T == "<18", -1, fifelse(T == ">34", 99, suppressWarnings(as.numeric(T)))))]
    wo(obs, paste0("0_aantallen_per_graad_", tag))
    sep <- strrep("=", 110)
    kern <- c(kern, sep, lab, sep, sprintf("Ontbrekende gegevens: %s; %s", MB$n, paste(sprintf("%s %d (%.1f%%)", MB$M$Variabele, MB$M$Ontbrekend, MB$M$`%`)[MB$M$Ontbrekend > 0], collapse = "; ")),
              paste0("Aantal per afgeronde graad (met stilstand): ", paste(sprintf("%s %d (%d)", obs$T, obs$n, obs$`Met stilstand`), collapse = " | ")), "")
    out <- c(out, sprintf("######## %s ########", lab), sprintf("0. ONTBREKENDE GEGEVENS (%s)", MB$n), pr(MB$M), "", "Aantal patienten per afgeronde graad", pr(obs), "")
    for (v in names(OUTS)) {
      xv <- odat(xg, v); CTX <- paste(tag, v); knI <- as.numeric(quantile(xv$temp_min, c(.05, .35, .65, .95)))
      out <- c(out, sprintf("==== %s ====", OUTS[[v]]), ""); kern <- c(kern, sprintf("%s (%s)", toupper(OUTS[[v]]), nev(xv, v)))
      if (sum(xv[[v]] == 1) < MIN_EV) { kern <- c(kern, sprintf("  minder dan %d events", MIN_EV), ""); next }
      for (mv in VARS) { CTX <- paste(tag, v, "model", mv$id); x <- sel_data(xv, mv$sel); sfx <- paste0(v, "_model", mv$id, "_", tag)
        if (sum(x[[v]] == 1) < MIN_EV || uniqueN(x$centrum) < 3) { kern <- c(kern, sprintf("  %s: te weinig events of centra", mv$id)); next }
        SB <- safe(spline_breed(v, x, mv$extra, mv$yr, kn = if (mv$sel == "18-34") NULL else knI), "spline_breed"); if (is.null(SB)) { kern <- c(kern, sprintf("  %s: analyse mislukt (zie diagnostiek)", mv$id)); next }
        for (nm in c("A", "B", "E", "F", "D")) wo(cbind(Uitkomst = OUTS[[v]], Reeks = nm, SB[[nm]]), paste0("1", nm, "_", sfx)); wo(SB$MN, paste0("1M_laagste_risico_", sfx)); wo(cbind(Uitkomst = OUTS[[v]], SB$RK), paste0("1A_risicoverschil_", sfx))
        out <- c(out, sprintf("-- %s (%s) --", toupper(mv$lab), SB$n), "Globale toetsen", pr(SB$p), "", "ELKE GRAAD VERSUS 18 C: ODDS RATIO", pr(side(SB$A)), "",
                 "ELKE GRAAD VERSUS 18 C: GESTANDAARDISEERD RISICO EN RISICOVERSCHIL", pr(rk_side(SB$RK)), "", "ELKE GRAAD VERSUS DE VORIGE GRAAD", pr(side(SB$B)), "",
                 "HELLING (OR PER 1 C WARMER)", pr(side(SB$D)), "", "VERSUS 24 C", pr(side(SB$E)), "", "VERSUS 22 C", pr(side(SB$F)), "", "LAAGSTE RISICO (95% interval uit simulatie)", pr(SB$MN), "")
        p <- SB$p[Model == H]; A <- SB$A[Model == H]; R <- SB$RK[Model == H]
        if (!nrow(p) || !nrow(A)) { kern <- c(kern, sprintf("  %s: HOOFD-model niet schatbaar", mv$id)); next }
        mn <- if (!is.null(SB$MN)) sprintf("%s C (95%% int. %s C; %s%% aan rand)", SB$MN[[1]], SB$MN[[2]], SB$MN[[3]]) else "-"
        if (mv$id == "I") {
          B <- SB$B[Model == H]; D <- SB$D[Model == H]; E <- SB$E[Model == H]
          T <- data.table(`T (C)` = GRID, `n +-1 C` = SB$sup, `OR vs 18 (95% BI)` = c("referentie", A$`OR (95% BI)`), p = c("-", A$p),
                          `Risico %` = cc(R$`Risico % (95% BI)`), `Verschil vs 18, %-punt (95% BI)` = R$`Risicoverschil, %-punt (95% BI)`, `p verschil` = R$p,
                          `OR vs vorige` = c("-", cc(B$`OR (95% BI)`)), `p vorige` = c("-", B$p), Helling = D$Richting)
          kern <- c(kern, sprintf("  MODEL I (PRIMAIR): %s | p verband HTZ %s, niet-lineair HTZ %s (LR %s / %s; Wald %s) | laagste risico bij %s",
                                  SB$n, p$`p verband HTZ`, p$`p niet-lineair HTZ`, p$`p verband LR`, p$`p niet-lineair LR`, p$`p verband Wald (vergelijking)`, mn),
                    paste0("  ", pr(T)), paste0("  Vs 24 C: ", paste(sprintf("%s %s p %s", sub(" vs 24", "", E$Contrast[E$Contrast %in% paste0(c(18, 20, 28, 30, 32, 34), " vs 24")]),
                                                                         cc(E$`OR (95% BI)`[E$Contrast %in% paste0(c(18, 20, 28, 30, 32, 34), " vs 24")]), E$p[E$Contrast %in% paste0(c(18, 20, 28, 30, 32, 34), " vs 24")]), collapse = " | ")),
                    paste0("  Vs 22 C: ", paste(sprintf("%s %s p %s", sub(" vs 22", "", SB$F[Model == H & Contrast %in% paste0(c(18, 20, 26, 28, 30, 34), " vs 22")]$Contrast),
                                                         cc(SB$F[Model == H & Contrast %in% paste0(c(18, 20, 26, 28, 30, 34), " vs 22")]$`OR (95% BI)`), SB$F[Model == H & Contrast %in% paste0(c(18, 20, 26, 28, 30, 34), " vs 22")]$p), collapse = " | ")))
        } else kern <- c(kern, sprintf("  MODEL %s: %s | HTZ %s, nl %s | laagste %s", mv$id, sub(";.*", "", SB$n), p$`p verband HTZ`, p$`p niet-lineair HTZ`, mn),
                         paste0("     OR vs 18: ", pick(A, c(20, 22, 24, 26, 28))), paste0("               ", pick(A, c(30, 32, 34))))
      }
      BB <- safe(band_breed(v, xv, "arrest"), "band_breed")
      if (!is.null(BB) && nrow(BB$R)) { wo(cbind(Uitkomst = OUTS[[v]], BB$R), paste0("2_groepen_vs18_", v, "_", tag)); Bh <- BB$R[Model == H]
        out <- c(out, "TEMPERATUURGROEPEN VERSUS <=18 C (model I)", pr(BB$cnt), pr(side(BB$R)), "")
        kern <- c(kern, paste0("  Groepen (n/events): ", paste(sprintf("%s %d/%d", BB$cnt$Temperatuurgroep, BB$cnt$n, BB$cnt$Events), collapse = " | ")),
                  paste0("  Groepen vs <=18 (model I): ", paste(sprintf("%s %s p %s", sub(" vs .*", "", Bh$Contrast), cc(Bh$`OR (95% BI)`), Bh$p), collapse = " | "))) }
      kern <- c(kern, "")
    }
  }
  f_out <- file.path(out_dir(SUB), "overzicht_artikel3a_ref18_breed.txt")
  DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek_modellen")
  DS <- if (nrow(DG)) DG[Type != "vrijheidsgraden", .N, by = Type][order(-N)] else data.table(Type = "geen meldingen", N = 0L)
  kern <- c(kern, "DIAGNOSTIEK (volledig: diagnostiek_modellen.csv)", pr(DS), "")
  f_kern <- file.path(out_dir(SUB), "kern_artikel3a_ref18_breed.txt")
  writeLines(c(out, "DIAGNOSTIEK", pr(DS)), f_out); writeLines(kern, f_kern); cat(kern, sep = "\n")
  cat("\nDEEL 2 KLAAR.\n  Kerntabellen (hierboven):", normalizePath(f_kern), "\n  Volledige uitvoer:", normalizePath(f_out), "\n")
}), error = function(e) cat("\nDEEL 2 GESTOPT met fout:", conditionMessage(e), "\n"))

# =============================================================================
# DEEL 3: TEMPERATUURCURVEN PER VASTE STILSTANDSDUUR (18-34 C). Own helpers and settings inside local().
# =============================================================================
tryCatch(local({
  SUB <- if (HERCODEER) "paper3a_temp_per_duur_hercod" else "paper3a_temp_per_duur"; HAS_GAM <- requireNamespace("mgcv", quietly = TRUE); log_msg("DEEL 3: temperatuur per stilstandsduur")
  TG <- 18:34; DUR <- c(10, 15, 20, 25, 30, 40, 50, 60); NSIM <- 1000; TSHOW <- seq(18, 34, 2)
  FOUR <- list(list(lab = "Naief", fe = FALSE, cr2 = FALSE), list(lab = "Zonder centrum, CR2", fe = FALSE, cr2 = TRUE),
               list(lab = "Centrum vast", fe = TRUE, cr2 = FALSE), list(lab = "Centrum vast + CR2 (HOOFD)", fe = TRUE, cr2 = TRUE))
  ROB <- Filter(function(k) k$cr2, FOUR); SHOW <- sapply(ROB, `[[`, "lab"); H <- "Centrum vast + CR2 (HOOFD)"; HK <- FOUR[[4]]

  # ---- helpers (identical to deel 1) -------------------------------------------------------
  cc <- function(x) sub(" \\(", "(", gsub(" tot ", " to ", x))   # compact "est (lo-hi)": keeps the 95% CI
  fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
  fci <- function(e, lo, hi) ifelse(is.na(e) | !is.finite(lo) | !is.finite(hi) | abs(e) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf("%.2f (%.2f-%.2f)", exp(e), exp(lo), exp(hi)))
  fpp <- function(e, lo, hi) sprintf("%.1f (%.1f tot %.1f)", 100 * e, 100 * lo, 100 * hi)
  pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
  # diagnostics: every warning, non-convergence, aliased coefficient, failed analysis and the df method actually used
  DIAG <- list(); CTX <- ""
  diag_add <- function(type, msg) DIAG[[length(DIAG) + 1]] <<- data.table(Context = CTX, Type = type, Melding = substr(paste(msg, collapse = " "), 1, 400))
  safe <- function(expr, what) tryCatch(expr, error = function(e) { diag_add(paste("analyse mislukt:", what), conditionMessage(e)); NULL })
  fitg <- function(y, terms, x, fe) { f <- paste(y, "~", paste(c(terms, if (fe) "centrum"), collapse = " + "))
    m <- withCallingHandlers(glm(as.formula(f), binomial, x), warning = function(w) { diag_add("waarschuwing glm", paste(conditionMessage(w), "|", f)); invokeRestart("muffleWarning") })
    if (!isTRUE(m$converged)) diag_add("niet geconvergeerd", f)
    na <- names(coef(m))[is.na(coef(m))]; if (length(na)) diag_add("ontbrekende coefficient(en)", paste(paste(na, collapse = ", "), "|", f))
    m }
  vc <- function(m, x, cr2) { b <- coef(m); ok <- names(b)[!is.na(b)]
    V <- if (cr2) tryCatch(as.matrix(clubSandwich::vcovCR(m, cluster = x$centrum, type = "CR2")), error = function(e) { diag_add("CR2-variantie mislukt", conditionMessage(e)); NULL }) else vcov(m)
    if (is.null(V)) NULL else V[ok, ok, drop = FALSE] }
  # global tests of a set of coefficients: HTZ (CR2, main), likelihood ratio (sensitivity), asymptotic Wald (comparison only)
  globt <- function(m, x, V, idx, cr2, y, terms, fe) {
    b <- coef(m); idx <- idx[idx %in% names(b)[!is.na(b)]]; if (!length(idx)) return(list(htz = "-", lr = "-", wald = "-"))
    htz <- "-"
    if (cr2) { w <- tryCatch(clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(idx), vcov = "CR2", cluster = x$centrum, test = "HTZ"),
                             error = function(e) { diag_add("HTZ mislukt", conditionMessage(e)); NULL })
      if (!is.null(w)) htz <- sprintf("%s (df %.1f)", fp(as.numeric(w$p_val[1])), as.numeric(w$df_denom[1])) }
    red <- safe(fitg(y, setdiff(terms, idx), x, fe), "LR gereduceerd model")
    lr <- if (is.null(red)) "-" else fp(pchisq(deviance(red) - deviance(m), df.residual(red) - df.residual(m), lower.tail = FALSE))
    list(htz = htz, lr = lr, wald = fp(waldp(m, V, idx))) }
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
      if (is.null(lc)) lc <- tryCatch(clubSandwich::linear_contrast(m, vcov = "CR2", cluster = x$centrum, contrasts = C, test = "Satterthwaite"), error = function(e) { diag_add("linear_contrast mislukt", conditionMessage(e)); NULL })
      if (!is.null(lc) && "df" %in% names(lc)) { df <- as.numeric(lc$df); how <- "Satterthwaite" } else {
        df <- rep(NA_real_, nrow(C)); how <- "Satterthwaite mislukt"; diag_add("Satterthwaite mislukt: niet betrouwbaar schatbaar (alleen gevoeligheid met centra - 1)", paste(rownames(C), collapse = ", ")) }
      bad <- !is.finite(df) | df < 1
      if (any(bad) && how == "Satterthwaite") diag_add("ongeldige Satterthwaite-df: niet betrouwbaar schatbaar", paste(sprintf("%s (df %s)", rownames(C)[bad], format(df[bad], digits = 3)), collapse = ", "))
      diag_add("vrijheidsgraden", sprintf("%s: %s; %d geldig, %d ongeldig%s", paste(unique(rownames(C)[c(1, nrow(C))]), collapse = " .. "), how, sum(!bad), sum(bad),
                                          if (any(!bad)) sprintf("; df %.1f-%.1f", min(df[!bad]), max(df[!bad])) else ""))
    } else bad <- rep(FALSE, nrow(C))
    # invalid or missing Satterthwaite df: no CI or p in the primary inference ("niet betrouwbaar schatbaar"); simultaneous CI over the valid contrasts only
    q <- ifelse(bad, NA_real_, qt(.975, pmax(df, 1))); s <- if (any(!bad)) simq(S[!bad, !bad, drop = FALSE], df[!bad]) else list(q = NA_real_, how = "-")
    out <- data.table(Contrast = rownames(C), est = e, se = se, df = ifelse(bad, NA_real_, df),
                      `OR (95% BI)` = ifelse(bad, "niet betrouwbaar schatbaar", fci(e, e - q * se, e + q * se)),
                      `Simultaan 95% BI` = ifelse(bad, "-", fci(e, e - s$q * se, e + s$q * se)), p = ifelse(bad, "-", fp(2 * pt(-abs(e / se), pmax(df, 1)))),
                      dfmethode = ifelse(bad, if (how == "Satterthwaite") "ongeldige Satterthwaite-df" else how, how), simmethode = if (any(bad) && any(!bad)) paste(s$how, "(alleen geldige contrasten)") else s$how)
    dfa <- uniqueN(x$centrum) - 1; qa <- qt(.975, dfa)   # sensitivity only, never primary (CR2 models only)
    out[, `:=`(`OR (95% BI), centra - 1 (alleen gevoeligheid)` = if (cr2) fci(e, e - qa * se, e + qa * se) else "-", `p, centra - 1 (alleen gevoeligheid)` = if (cr2) fp(2 * pt(-abs(e / se), dfa)) else "-")]
    out }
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
      z <- data.table(Contrast = y$Contrast, a = y$`OR (95% BI)`, s = y$`Simultaan 95% BI`, d = ifelse(is.finite(y$df), sprintf("%.1f", y$df), "-"), p = y$p)
      nm <- c(l, "simultaan", "df", "p"); if ("Richting" %in% names(y)) { z[, r := y$Richting]; nm <- c(nm, "richting") }
      setnames(z, c("a", "s", "d", "p", if ("r" %in% names(z)) "r"), nm); out <- merge(out, z, by = "Contrast", all.x = TRUE, sort = FALSE) }
    out }
  setT <- function(kn, sp) function(z, g) { S2 <- rcs_basis(rep(g, nrow(z)), kn); for (j in seq_along(sp)) set(z, j = sp[j], value = S2[, j]); z }
  dfof <- function(x, k) if (k$cr2) uniqueN(x$centrum) - 1 else Inf

  # ---- temperature x duration -------------------------------------------------------------------------
  # design: temperature spline (sp1-3), duration spline (ds1-2), interaction columns rebuilt for any (T, D) setting
  build <- function(z, knT, knD, type) {
    ST <- rcs_basis(z$temp_min, knT, "sp"); SD <- rcs_basis(z$cadur, knD, "ds"); z <- cbind(z, ST, SD); z[, d10 := cadur / 10]; z[, d25 := as.integer(cadur > 25)]
    for (j in 1:3) { set(z, j = paste0("ix", j), value = ST[, j] * z$d10); set(z, j = paste0("iq", j), value = ST[, j] * z$d25)
      for (h in 1:2) set(z, j = sprintf("it%d%d", j, h), value = ST[, j] * SD[, h]) }
    z }
  IXN <- list(lin = paste0("ix", 1:3), ten = sprintf("it%d%d", rep(1:3, each = 2), rep(1:2, 3)), s25 = paste0("iq", 1:3))
  mterms <- function(type) c(paste0("sp", 1:3), if (type == "s25") "d25" else paste0("ds", 1:2), if (type == "s25") paste0("ds", 1:2), IXN[[type]], COVS)
  setTD <- function(knT, knD, t, d) function(z, g) { z <- copy(z); z[, `:=`(temp_min = if (is.na(t)) g else t, cadur = d)]
    z[, (c(paste0("sp", 1:3), paste0("ds", 1:2), "d10", "d25", unlist(IXN))) := NULL]; build(z, knT, knD) }
  # contrast row (temperature g versus 18 C) at duration d, for the interaction model of the given type
  crow <- function(g, d, knT, knD, type, cols) { a <- rcs_basis(g, knT)[1, ] - rcs_basis(18, knT)[1, ]; sd <- rcs_basis(d, knD, "ds")[1, ]
    w <- setNames(numeric(length(cols)), cols); w[paste0("sp", 1:3)] <- a
    if (type == "lin") w[paste0("ix", 1:3)] <- a * d / 10
    if (type == "ten") for (j in 1:3) for (h in 1:2) w[sprintf("it%d%d", j, h)] <- a[j] * sd[h]
    if (type == "s25") w[paste0("iq", 1:3)] <- a * as.numeric(d > 25)
    w }
  sqrtm <- function(V) { e <- eigen((V + t(V)) / 2, symmetric = TRUE); e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(e$values)) }
  support <- function(x, t, d) nrow(x[abs(temp_min - t) <= 2 & abs(cadur - d) <= 10])

  td_block <- function(v, x, type) {
    knT <- as.numeric(quantile(x$temp_min, c(.05, .35, .65, .95))); knD <- as.numeric(quantile(x$cadur, c(.10, .50, .90)))
    if (uniqueN(knT) < 4 || uniqueN(knD) < 3) return(NULL)
    xx <- build(copy(x), knT, knD, type); terms <- mterms(type); P <- list(); out <- list()
    for (k in FOUR) { m <- fitg(v, terms, xx, k$fe); V <- vc(m, xx, k$cr2); if (is.null(V)) next
      g <- globt(m, xx, V, IXN[[type]], k$cr2, v, terms, k$fe)
      P[[k$lab]] <- data.table(Model = k$lab, `p interactie HTZ` = g$htz, `p interactie LR` = g$lr, `p interactie Wald (vergelijking)` = g$wald)
      if (k$lab == H) { mH <- m; VH <- V } }
    if (!exists("mH")) return(list(p = rbindlist(P), n = nev(xx, v)))
    b <- coef(mH); ok <- names(b)[!is.na(b)]; tt <- delete.response(terms(mH)); df <- uniqueN(xx$centrum) - 1
    Xof <- function(t, d) model.matrix(tt, model.frame(tt, setTD(knT, knD, t, d)(xx, NA), xlev = mH$xlevels))[, ok, drop = FALSE]
    Bs <- sweep(matrix(rnorm(NSIM * length(ok)), NSIM) %*% t(sqrtm(VH)), 2, b[ok], "+")   # NSIM x p
    R <- rbindlist(lapply(DUR, function(d) {
      sup <- vapply(TG, function(t) support(x, t, d), integer(1)); okT <- TG[sup >= MIN_CELL]
      rows <- rbindlist(lapply(TG, function(t) { X <- Xof(t, d); p <- as.numeric(plogis(X %*% b[ok])); r <- mean(p); gr <- colMeans(p * (1 - p) * X)
        se <- sqrt(max(as.numeric(t(gr) %*% VH %*% gr), 0)) / (r * (1 - r)); q <- qt(.975, df)
        data.table(`Duur (min)` = d, `Temperatuur (C)` = t, `n +-2 C, +-10 min` = sup[TG == t], risk = 100 * r,
                   `Risico % (95% BI)` = if (sup[TG == t] < MIN_CELL) "onvoldoende ondersteuning" else fpp(r, plogis(qlogis(r) - q * se), plogis(qlogis(r) + q * se))) }))
      W <- t(vapply(setdiff(TG, 18), function(g) crow(g, d, knT, knD, type, names(b)), numeric(length(b)))); rownames(W) <- paste0(setdiff(TG, 18), " vs 18")
      cr <- contrasts(mH, xx, VH, W, TRUE)
      rows[, `OR vs 18 bij deze duur (95% BI)` := c("referentie", cr$`OR (95% BI)`)][, `p vs 18` := c("-", cr$p)]
      rows[`n +-2 C, +-10 min` < MIN_CELL, `:=`(`OR vs 18 bij deze duur (95% BI)` = "onvoldoende ondersteuning", `p vs 18` = "-")]
      mn <- mnci <- "-"
      if (length(okT) >= 2) { sims <- vapply(okT, function(t) colMeans(plogis(Xof(t, d) %*% t(Bs))), numeric(NSIM)); am <- okT[apply(sims, 1, which.min)]
        mn <- as.character(okT[which.min(rows[`Temperatuur (C)` %in% okT, risk])]); mnci <- sprintf("%g-%g", quantile(am, .025, type = 1), quantile(am, .975, type = 1)) }
      rows[, `:=`(`Laagste risico bij (C)` = mn, `95% interval laagste (C)` = mnci, `Ondersteund bereik (C)` = if (length(okT)) sprintf("%d-%d", min(okT), max(okT)) else "-")] }))
    list(p = rbindlist(P), R = R, n = sprintf("%s; knopen temp %s C, duur %s min", nev(xx, v), paste(sprintf("%.1f", knT), collapse = "/"), paste(sprintf("%.0f", knD), collapse = "/"))) }

  # GAM variants with the error / warning text of each fit
  gam_diag <- function(v, x) {
    base <- paste(COVS, collapse = " + ")
    spec <- list(`ref18 (k=4, centrum vast)` = paste(v, "~ s(temp_min, k = 4) + s(cadur, k = 4) + ti(temp_min, cadur, k = c(4, 4)) +", base, "+ centrum"),
                 `k = 3, centrum vast` = paste(v, "~ s(temp_min, k = 3) + s(cadur, k = 3) + ti(temp_min, cadur, k = c(3, 3)) +", base, "+ centrum"),
                 `k = 4, centrum als random effect` = paste(v, "~ s(temp_min, k = 4) + s(cadur, k = 4) + ti(temp_min, cadur, k = c(4, 4)) +", base, "+ s(centrum, bs = 're')"),
                 `te(), centrum vast` = paste(v, "~ te(temp_min, cadur, k = c(4, 4)) +", base, "+ centrum"))
    rbindlist(lapply(names(spec), function(nm) { w <- character(0)
      g <- tryCatch(withCallingHandlers(mgcv::gam(as.formula(spec[[nm]]), family = binomial(), method = "REML", data = x), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }),
                    error = function(e) structure(conditionMessage(e), class = "err"))
      if (inherits(g, "err")) return(data.table(Specificatie = nm, Status = "MISLUKT", `p interactie` = "-", edf = "-", Melding = substr(as.character(g), 1, 160)))
      st <- summary(g)$s.table; i <- grep("^ti\\(|^te\\(", rownames(st))
      data.table(Specificatie = nm, Status = if (isTRUE(g$converged)) "geconvergeerd" else "NIET geconvergeerd", `p interactie` = if (length(i)) fp(st[i[1], "p-value"]) else "-",
                 edf = if (length(i)) sprintf("%.2f", st[i[1], "edf"]) else "-", Melding = if (length(w)) substr(paste(unique(w), collapse = " | "), 1, 160) else "-") })) }

  wo <- function(x, name) if (!is.null(x) && nrow(x)) write_out(x, SUB, name)

  # ---- run -------------------------------------------------------------------------------------------
  P0S <- c(min(CONFIG$study_years), 2018L); P1 <- max(CONFIG$study_years)
  if (isTRUE(getOption("tpd.quick"))) { P0S <- P0S[1]; OUTS <- OUTS[intersect(c("dzh", "comp_mmm"), names(OUTS))] }   # test option only
  hdr <- c(sprintf("ARTIKEL 3a (EXPLORATIEF): OPTIMALE NADIRTEMPERATUUR PER STILSTANDSDUUR (18-34 C) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
    if (HERCODEER) sprintf("HERCODERING: %d non-acute patienten met stilstand 'nee' maar duur > %d min als stilstand 'ja' meegeteld (%d centra).", N_HERC$n, HERC_MIN, N_HERC$centra) else "ZONDER hercodering van stilstand.",
    "Alle boogoperaties, stilstand met geregistreerde duur. Model: spline temperatuur + spline duur + temperatuurspline x duur (per 10 min) + leeftijd, geslacht, EuroSCORE II, eerdere hartchirurgie + centrum vast; CR2 (HOOFD).",
    sprintf("Risico gestandaardiseerd (deltamethode); 'laagste' = temperatuur met laagste risico binnen het ondersteunde bereik (>= %d stilstand-pt binnen +-2 C en +-10 min); 95%% interval via %d simulaties uit de CR2-covariantie.", MIN_CELL, NSIM),
    "Interactietoets: HTZ (hoofd), LR (gevoeligheid), Wald (alleen ter vergelijking). Complete case.", "")
  out <- hdr; kern <- hdr
  for (P0 in P0S) {
    lab <- sprintf("ALLE BOOGOPERATIES, STILSTAND MET BEKENDE DUUR | %d-%d", P0, P1); tag <- paste0("alleboog_", P0); log_msg(lab)
    xg <- d0[year >= P0 & year <= P1 & arrest %in% 1 & !is.na(cadur)]
    xg <- xg[complete.cases(xg[, c(COVS, "centrum", "temp_min", "cadur", "year"), with = FALSE])]
    cnt <- xg[, .(n = .N), by = .(Duur = cut(cadur, c(-Inf, 15, 25, 35, 45, 55, Inf), c("<=15", "16-25", "26-35", "36-45", "46-55", ">55")),
                                 Temp = cut(temp_min, c(-Inf, 18, 22, 26, 30, Inf), c("<=18", "18.1-22", "22.1-26", "26.1-30", ">30")))]
    ct <- dcast(cnt, Duur ~ Temp, value.var = "n", fill = 0); wo(ct, paste0("0_aantallen_duur_x_temp_", tag))
    sep <- strrep("=", 110); kern <- c(kern, sep, lab, sep, sprintf("%d patienten, %d centra. Aantallen duur (rijen, min) x nadir (kolommen, C):", nrow(xg), uniqueN(xg$centrum)), pr(ct), "")
    out <- c(out, sprintf("######## %s ########", lab), pr(ct), "")
    OPT <- list(); RISK <- list()
    for (v in names(OUTS)) {
      xv <- odat(xg, v); CTX <- paste(tag, v)
      kern <- c(kern, sprintf("%s (%s)", toupper(OUTS[[v]]), nev(xv, v)))
      if (sum(xv[[v]] == 1) < MIN_EV) { kern <- c(kern, sprintf("  minder dan %d events", MIN_EV), ""); next }
      TB <- list(); for (type in c("lin", "ten", "s25")) { CTX <- paste(tag, v, type); TB[[type]] <- safe(td_block(v, xv, type), paste("td_block", type)) }
      pl <- function(tp) { z <- TB[[tp]]; if (is.null(z) || !nrow(z$p)) return("-"); z <- z$p[Model == H]; if (!nrow(z)) "-" else sprintf("HTZ %s, LR %s", z$`p interactie HTZ`, z$`p interactie LR`) }
      kern <- c(kern, sprintf("  Interactie temperatuur x duur: lineair %s | tensor %s | <=25 vs >25 min %s", pl("lin"), pl("ten"), pl("s25")))
      for (type in names(TB)) if (!is.null(TB[[type]])) { wo(cbind(Uitkomst = OUTS[[v]], TB[[type]]$p), paste0("1_interactietoets_", type, "_", v, "_", tag))
        if (!is.null(TB[[type]]$R)) wo(cbind(Uitkomst = OUTS[[v]], TB[[type]]$R[, !"risk"]), paste0("1_risico_per_duur_", type, "_", v, "_", tag))
        out <- c(out, sprintf("==== %s | model %s (%s) ====", OUTS[[v]], type, TB[[type]]$n), pr(TB[[type]]$p), "", if (!is.null(TB[[type]]$R)) pr(TB[[type]]$R[, !"risk"]), "") }
      R <- TB$lin$R
      if (!is.null(R)) {
        S <- R[, .(`Laagste (C)` = `Laagste risico bij (C)`[1], `95% int.` = `95% interval laagste (C)`[1], Bereik = `Ondersteund bereik (C)`[1],
                   `OR vs 18 bij 22/26/30` = paste(sprintf("%s p %s", cc(`OR vs 18 bij deze duur (95% BI)`[`Temperatuur (C)` %in% c(22, 26, 30)]), `p vs 18`[`Temperatuur (C)` %in% c(22, 26, 30)]), collapse = " | ")), by = .(`Duur (min)`)]
        RT <- dcast(R[`Temperatuur (C)` %in% TSHOW], `Temperatuur (C)` ~ paste0(`Duur (min)`, " min"), value.var = "Risico % (95% BI)")
        RT[, (names(RT)[-1]) := lapply(.SD, function(z) ifelse(z == "onvoldoende ondersteuning", "-", cc(z))), .SDcols = names(RT)[-1]]
        setcolorder(RT, c("Temperatuur (C)", paste0(DUR, " min")[paste0(DUR, " min") %in% names(RT)]))
        kern <- c(kern, paste0("  ", pr(S)), "  Gestandaardiseerd risico % (95% CI) per temperatuur (rijen) en stilstandsduur (kolommen); '-' = onvoldoende ondersteuning", paste0("  ", pr(RT))); OPT[[v]] <- R[, .(opt = `Laagste risico bij (C)`[1], int = `95% interval laagste (C)`[1]), by = `Duur (min)`]; RISK[[v]] <- R[, .(`Duur (min)`, `Temperatuur (C)`, risk, ci = `Risico % (95% BI)`, `n +-2 C, +-10 min`)] }
      Q <- TB$s25
      if (!is.null(Q) && !is.null(Q$R)) { z <- Q$R[`Duur (min)` %in% c(20, 40) & `Temperatuur (C)` %in% c(22, 26, 30)]
        kern <- c(kern, paste0("  Strata <=25 / >25 min (model s25), OR vs 18: ", paste(sprintf("%s min %s C %s p %s", z$`Duur (min)`, z$`Temperatuur (C)`, cc(z$`OR vs 18 bij deze duur (95% BI)`), z$`p vs 18`), collapse = " | "))) }
      if (HAS_GAM && v %in% c("dzh", "d30", "d1y", "stroke_def", "renal", "comp_mort_organ", "comp_mmm")) { GD <- safe(gam_diag(v, xv), "gam_diag")
        if (!is.null(GD)) { wo(cbind(Uitkomst = OUTS[[v]], GD), paste0("5_gam_diagnose_", v, "_", tag)); out <- c(out, "GAM-varianten", pr(GD), "")
          kern <- c(kern, paste0("  GAM: ", paste(sprintf("%s: %s, p ti %s%s", GD$Specificatie, GD$Status, GD$`p interactie`, ifelse(GD$Melding == "-", "", paste0(" [", substr(GD$Melding, 1, 70), "]"))), collapse = " | "))) } }
      kern <- c(kern, "")
    }
    if (length(OPT)) {   # research question: temperature with the lowest risk per outcome and per duration
      OT <- Reduce(function(a, b) merge(a, b, by = "Duur (min)", all = TRUE), lapply(names(OPT), function(o) { z <- OPT[[o]][, .(`Duur (min)`, x = ifelse(opt == "-", "-", sprintf("%s (%s)", opt, int)))]; setnames(z, "x", OUTS[[o]]); z }))
      wo(OT, paste0("4_optimum_per_uitkomst_per_duur_", tag))
      kern <- c(kern, "TEMPERATUUR (C) MET LAAGSTE RISICO PER UITKOMST EN PER STILSTANDSDUUR (95% interval; model lineaire interactie; alleen ondersteund bereik)", pr(OT), "") }
    if (!is.null(OPT$dzh) && length(RISK) > 1) {   # risk of every outcome at the temperature with the lowest in-hospital mortality
      O <- OPT$dzh[opt != "-"]
      if (nrow(O)) { T2 <- O[, c(list(`Optimum zh-sterfte (C)` = opt), lapply(setNames(names(RISK), OUTS[names(RISK)]), function(o) {
          z <- RISK[[o]][`Duur (min)` == .BY[[1]] & `Temperatuur (C)` == as.numeric(opt)]; if (!nrow(z) || z$`n +-2 C, +-10 min` < MIN_CELL) "-" else cc(z$ci) })), by = `Duur (min)`]
        wo(T2, paste0("4_risico_bij_sterfteoptimum_", tag))
        kern <- c(kern, "RISICO % (95% CI) PER UITKOMST BIJ DE TEMPERATUUR MET LAAGSTE ZIEKENHUISSTERFTE (per duur; model lineaire interactie)", pr(T2), "") } }
  }
  DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek_modellen")
  DS <- if (nrow(DG)) DG[Type != "vrijheidsgraden", .N, by = Type][order(-N)] else data.table(Type = "geen meldingen", N = 0L)
  kern <- c(kern, "DIAGNOSTIEK (volledig: diagnostiek_modellen.csv)", pr(DS), "")
  f_out <- file.path(out_dir(SUB), "overzicht_artikel3a_temp_per_duur.txt"); f_kern <- file.path(out_dir(SUB), "kern_artikel3a_temp_per_duur.txt")
  writeLines(c(out, "DIAGNOSTIEK", pr(DS)), f_out); writeLines(kern, f_kern); cat(kern, sep = "\n")
  cat("\nDEEL 3 KLAAR.\n  Kerntabellen (hierboven):", normalizePath(f_kern), "\n  Volledige uitvoer:", normalizePath(f_out), "\n")
}), error = function(e) cat("\nDEEL 3 GESTOPT met fout:", conditionMessage(e), "\n"))
cat("\nALLES KLAAR (deel 1, 2 en 3). Resultaten in results/complete_case/: paper3a_ref18_hercod, paper3a_ref18_breed_hercod, paper3a_temp_per_duur_hercod\n")
