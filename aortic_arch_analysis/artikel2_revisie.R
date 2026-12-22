# =============================================================================
# artikel2_revisie.R  (standalone, ONE file; run after run_v36.R / run_all.R)   Paper 2 (volume and outcome), revision.
# Answers the co-author feedback of December 2026. All analyses 2018-2024, non-acute and acute separately (D1 via `acute`).
#  A  Volume definitions (exposure, operations per centre-year in the same group):
#       V1 PRIMARY   all arch operations, including those with concomitant CABG or mitral/tricuspid/pulmonary valve surgery;
#                    outcomes in the isolated cohort (without concomitant surgery), as before
#       V2           as V1, outcomes in ALL arch operations, with adjustment for concomitant surgery
#       V3           isolated arch operations only (the former primary definition)
#       V4           mean annual volume of the centre 2018-2024 (all arch operations)
#       V5           volume in the preceding calendar year (all arch operations)
#     Number of centres and centre-years; centre-years that move across 5/10/15/20 per year between V1 and V3.
#  B  Outcomes: EARLY MORTALITY (death in hospital or within 30 days; primary), 30-day, in-hospital and one-year mortality,
#     failure to rescue (early mortality after stroke, renal failure or GI complication; + number of complications),
#     long-term survival.
#  C  Per group x volume definition x outcome (all with 95% CI):
#       1 linear: OR per 10 operations per year (CR2, Satterthwaite df)
#       2 restricted cubic spline (3 knots, 10/50/90th percentile): test of any and of non-linear association (HTZ);
#         case-mix-standardised risk at 5-40 operations per year (delta method), and 10 versus 20 and 30 per year
#       3 segmented model (one change-point): change-point by profile likelihood, profile 95% CI and centre-bootstrap
#         95% CI (change-point estimated again in every replicate); OR per operation below and above (CR2);
#         test against the linear model (likelihood ratio, parametric bootstrap; V1 only)
#       3b elbow of the case-mix-standardised risk curve (point of maximum distance to the chord), centre-bootstrap 95% CI
#       4 fixed limits 5/10/15/20/25 per year: OR below versus at or above the limit (CR2)
#     Long-term survival: Cox model, linear HR per 10 (robust by centre, t with centres - 1 df), spline (test of any and
#     non-linear association; HR versus 10 per year at 5-40), segmented Cox model with profile and centre-bootstrap CI, and
#     the elbow of the HR curve with centre-bootstrap CI. Segmented change-point and elbow are always reported side by side.
#  D  Method of Kawczynski et al. (Eur J Cardiothorac Surg 2025;67:ezaf022): per centre the HR (survival) or OR (early
#     mortality) versus all other centres together, (a) unadjusted, (b) adjusted for age, sex and EuroSCORE II, (c) fully
#     adjusted (+ previous cardiac surgery, year), with 95% CI, against the centre's mean annual
#     volume; restricted cubic spline (3 knots) in a random-effects meta-regression (REML) with tau2, I2 and Q;
#     'elbow of the curve' = point of maximum distance between the fitted curve and the straight line connecting its
#     extremes, with a 95% interval from a bootstrap of centres (2000); also the elbow implied by the knots alone (with 3
#     knots the elbow does not depend on the outcome data, see kaw_block), and the last volume with a significantly
#     negative slope. For V1 (primary) and V3.
#  E  Overview of all change-points / thresholds (estimate with 95% CI) by definition, outcome and method.
# Complete case; no imputation. Bootstraps: BOOT_PRIM (V1) and BOOT_SENS (other definitions; early mortality and survival).
#   SNEL <- TRUE before sourcing: fewer bootstrap replicates (test run).
# Output: results/complete_case/volume_revisie/  (CSV, kern_artikel2_revisie.txt, figures PNG)
# Run in RGui: source(file.choose()) and choose this file.
# =============================================================================
# ---- find the project folder: the folder with R/00_config.R AND data/derived/cohort.rds (where run_v36.R has run) ----
.zoek <- function(d) {
  if (is.null(d) || is.na(d) || !nzchar(d) || !dir.exists(d)) return(NULL)
  d <- normalizePath(d, winslash = "/", mustWork = FALSE); up <- d
  for (.k in 1:3) up <- c(up, dirname(up[length(up)]))
  ok <- function(z) file.exists(file.path(z, "R", "00_config.R")) & file.exists(file.path(z, "data", "derived", "cohort.rds"))
  for (u in unique(up)) if (ok(u)) return(u)
  hit <- character(0)
  for (u in unique(up)[1:min(3, length(unique(up)))]) {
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
suppressMessages({ library(data.table); library(survival) })
for (p in c("clubSandwich")) if (!requireNamespace(p, quietly = TRUE)) stop("Pakket ", p, " ontbreekt.")
SNEL <- exists("SNEL", envir = globalenv()) && isTRUE(get("SNEL", envir = globalenv()))
SUB <- "volume_revisie"; options(width = 200); set.seed(CONFIG$seed)
BOOT_PRIM <- if (SNEL) 50 else 300; BOOT_SENS <- if (SNEL) 20 else 100; B_PB <- if (SNEL) 20 else 199; NDRAW <- 2000
P0 <- 2018L; P1 <- max(CONFIG$study_years); D1Y_LAST <- CONFIG$d1y_last_year
VG <- c(5, 10, 15, 20, 25, 30, 35, 40); LIMS <- c(5, 10, 15, 20, 25)
log_msg("Start artikel2_revisie")

# ---- data ---------------------------------------------------------------------------------------
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); co <- copy(load_derived("cohort.rds"))
need <- c("acute", "centrum", "year", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "dzh", "d30", "d1y", "time_d", "status",
          "stroke_def", "stroke_nodef", "renal", "gi", COVARS_M1, "year_c")
miss <- setdiff(need, names(d0)); if (length(miss)) stop("Variabele(n) niet in de data: ", paste(miss, collapse = ", "), ". Niets geschreven.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
any1 <- function(...) { m <- cbind(...); a <- rowSums(m == 1, na.rm = TRUE) > 0; fifelse(a, 1L, fifelse(rowSums(is.na(m)) > 0, NA_integer_, 0L)) }
prep <- function(d) { d[, `:=`(grp = fcase(acute %in% 1L, "Acute", acute %in% 0L, "Non-acute", default = NA_character_), centrum = as.character(centrum),
                               conc = as.integer(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]; d[!is.na(grp)] }
d0 <- prep(d0); co <- prep(co)
d0[, early := any1(dzh, d30)]
d0[, major := any1(stroke_def, stroke_nodef, renal, gi)]
d0[, n_compl := rowSums(cbind(any1(stroke_def, stroke_nodef), renal, gi) == 1, na.rm = TRUE)]
d0[, ftr := fifelse(major %in% 1, early, NA_integer_)]
# volume per centre-year and group; centre-years without operations in a group (but with operations in the other) count as 0
cy <- unique(co[, .(centrum, year)])
VC <- CJ(i = seq_len(nrow(cy)), grp = c("Acute", "Non-acute"))[, `:=`(centrum = cy$centrum[i], year = cy$year[i])][, i := NULL]
VC <- merge(VC, co[, .(n_all = .N, n_iso = sum(conc == 0L)), by = .(centrum, year, grp)], by = c("centrum", "year", "grp"), all.x = TRUE)
VC[is.na(n_all), `:=`(n_all = 0L, n_iso = 0L)]
VP <- VC[, .(centrum, year = year + 1L, grp, n_prev = n_all)]
VM <- VC[year >= P0 & year <= P1, .(n_mean = mean(n_all), n_mean_iso = mean(n_iso), jaren = .N), by = .(centrum, grp)]
d0 <- merge(d0, VC, by = c("centrum", "year", "grp"), all.x = TRUE)
d0 <- merge(d0, VP, by = c("centrum", "year", "grp"), all.x = TRUE)
d0 <- merge(d0, VM, by = c("centrum", "grp"), all.x = TRUE)
d0 <- d0[year >= P0 & year <= P1]
DEFS <- list(V1 = list(x = "n_all", iso = TRUE, conc = FALSE, lab = "V1 alle bogen (PRIMAIR); uitkomst geisoleerd", boot = BOOT_PRIM),
             V2 = list(x = "n_all", iso = FALSE, conc = TRUE, lab = "V2 alle bogen; uitkomst alle bogen + correctie concomitant", boot = BOOT_SENS),
             V3 = list(x = "n_iso", iso = TRUE, conc = FALSE, lab = "V3 alleen geisoleerd (oude primaire definitie)", boot = BOOT_SENS),
             V4 = list(x = "n_mean", iso = TRUE, conc = FALSE, lab = "V4 gemiddeld jaarvolume centrum (alle bogen)", boot = BOOT_SENS),
             V5 = list(x = "n_prev", iso = TRUE, conc = FALSE, lab = "V5 volume vorig jaar (alle bogen)", boot = BOOT_SENS))
OUTS <- c(early = "Vroege sterfte (ziekenhuis of 30 dagen)", d30 = "30-dagensterfte", dzh = "Ziekenhuissterfte", d1y = "Eenjaarssterfte",
          ftr = "Failure to rescue (vroege sterfte na complicatie)")
GROUPS <- c("Non-acute", "Acute")
RHS0 <- c("year_c", covar_terms(COVARS_M1, specs))

# ---- helpers ------------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sub("^0\\.", ".", sprintf("%.3f", p))))
fe <- function(e, lo, hi, d = 2) ifelse(is.na(e) | !is.finite(lo) | !is.finite(hi) | abs(e) > 8 | (hi - lo) > 12, "niet schatbaar", sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"), exp(e), exp(lo), exp(hi)))
fr <- function(e, lo, hi) ifelse(is.na(e), "-", sprintf("%.1f (%.1f-%.1f)", 100 * e, 100 * lo, 100 * hi))
frd <- function(e, lo, hi) ifelse(is.na(e), "-", sprintf("%.1f (%.1f to %.1f)", 100 * e, 100 * lo, 100 * hi))
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen resultaten)" else capture.output(print(x, nrows = 5000, row.names = FALSE, justify = "left"))
DIAG <- list(); CTX <- ""
diag_add <- function(type, msg) DIAG[[length(DIAG) + 1]] <<- data.table(Context = CTX, Type = type, Melding = substr(paste(msg, collapse = " "), 1, 300))
safe <- function(expr, what) tryCatch(expr, error = function(e) { diag_add(paste("mislukt:", what), conditionMessage(e)); NULL })
wo <- function(x, name) if (!is.null(x) && nrow(x)) write_out(x, SUB, name)
rcs3 <- function(x, kn) { nl <- (pmax(x - kn[1], 0)^3 - pmax(x - kn[2], 0)^3 * (kn[3] - kn[1]) / (kn[3] - kn[2]) + pmax(x - kn[3], 0)^3 * (kn[2] - kn[1]) / (kn[3] - kn[2])) / (kn[3] - kn[1])^2
  cbind(vs1 = x, vs2 = nl) }
fitg <- function(f, d) withCallingHandlers(glm(as.formula(f), binomial, d), warning = function(w) { diag_add("waarschuwing glm", conditionMessage(w)); invokeRestart("muffleWarning") })
V2 <- function(m, d) as.matrix(clubSandwich::vcovCR(m, cluster = d$centrum, type = "CR2"))
# linear contrasts with Satterthwaite df (CR2); returns est, se, df, lo, hi, p (log scale)
lcon <- function(m, d, W) { b <- coef(m); C <- matrix(0, nrow(W), length(b), dimnames = list(rownames(W), names(b))); C[, colnames(W)] <- W
  r <- tryCatch(clubSandwich::linear_contrast(m, vcov = "CR2", cluster = d$centrum, contrasts = C, test = "Satterthwaite"), error = function(e) NULL)
  if (is.null(r)) { diag_add("Satterthwaite mislukt", paste(rownames(W), collapse = ", ")); return(data.table(term = rownames(W), est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, df = NA_real_)) }
  e <- as.numeric(C %*% b); se <- r$SE; df <- r$df; ok <- is.finite(df) & df >= 1; q <- ifelse(ok, qt(.975, pmax(df, 1)), NA)
  data.table(term = rownames(W), est = e, lo = e - q * se, hi = e + q * se, p = ifelse(ok, 2 * pt(-abs(e / se), pmax(df, 1)), NA), df = df) }
htz <- function(m, d, idx) { w <- tryCatch(clubSandwich::Wald_test(m, constraints = clubSandwich::constrain_zero(idx), vcov = "CR2", cluster = d$centrum, test = "HTZ"), error = function(e) NULL)
  if (is.null(w)) return(c(p = NA, df = NA)); c(p = as.numeric(w$p_val[1]), df = as.numeric(w$df_denom[1])) }
# standardised risk at volume g (all patients set to g), delta method with CR2 covariance and t(centres - 1)
stdrisk <- function(m, V, d, setter, vals) { b <- coef(m); ok <- names(b)[!is.na(b)]; tt <- delete.response(terms(m)); q <- qt(.975, uniqueN(d$centrum) - 1)
  L <- lapply(vals, function(g) { X <- model.matrix(tt, model.frame(tt, setter(copy(d), g), xlev = m$xlevels))[, ok, drop = FALSE]; p <- as.numeric(plogis(X %*% b[ok])); list(r = mean(p), g = colMeans(p * (1 - p) * X)) })
  r <- vapply(L, `[[`, 0, "r"); G <- t(vapply(L, `[[`, numeric(length(ok)), "g")); Vk <- V[ok, ok]
  se <- sqrt(pmax(rowSums((G %*% Vk) * G), 0)) / (r * (1 - r))
  list(r = r, lo = plogis(qlogis(r) - q * se), hi = plogis(qlogis(r) + q * se), G = G, V = Vk, q = q) }
rdiff <- function(S, i, j) { D <- S$r[i] - S$r[j]; g <- S$G[i, ] - S$G[j, ]; se <- sqrt(max(as.numeric(t(g) %*% S$V %*% g), 0)); c(D, D - S$q * se, D + S$q * se, se) }

# ---- logistic analyses for one data set ---------------------------------------------------------------
logit_block <- function(v, d, xv, rhs, boot, pb) {
  d <- copy(d); d[, x := get(xv)]; G <- uniqueN(d$centrum); out <- list()
  # 1 linear
  d[, x10 := x / 10]; m1 <- fitg(paste(v, "~ x10 +", paste(rhs, collapse = " + ")), d); l1 <- lcon(m1, d, matrix(1, 1, 1, dimnames = list("per 10", "x10")))
  out$lin <- l1
  # 2 spline
  kn <- as.numeric(quantile(d$x, c(.10, .50, .90))); if (uniqueN(kn) < 3) kn <- sort(unique(c(kn, max(d$x) + 1)))[1:3]
  S <- rcs3(d$x, kn); d[, c("vs1", "vs2") := as.data.table(S)]
  m2 <- fitg(paste(v, "~ vs1 + vs2 +", paste(rhs, collapse = " + ")), d); V <- V2(m2, d)
  h1 <- htz(m2, d, c("vs1", "vs2")); h2 <- htz(m2, d, "vs2")
  vals <- VG[VG >= floor(min(d$x)) & VG <= ceiling(max(d$x))]; if (!10 %in% vals) vals <- sort(unique(c(vals, 10)))
  setter <- function(z, g) { B <- rcs3(rep(g, nrow(z)), kn); z[, `:=`(vs1 = B[, 1], vs2 = B[, 2])]; z }
  SR <- stdrisk(m2, V, d, setter, vals)
  out$spl <- data.table(`p verband HTZ` = fp(h1["p"]), `df verband` = sprintf("%.1f", h1["df"]), `p niet-lineair HTZ` = fp(h2["p"]), `df niet-lin` = sprintf("%.1f", h2["df"]),
                        knopen = paste(round(kn, 1), collapse = "/"))
  out$risk <- data.table(`Volume per jaar` = vals, `Risico % (95% CI)` = fr(SR$r, SR$lo, SR$hi))
  rd <- rbindlist(lapply(intersect(c(20, 30), vals), function(g) { z <- rdiff(SR, which(vals == g), which(vals == 10))
    data.table(Vergelijking = sprintf("%d vs 10", g), `Risicoverschil %-punt (95% CI)` = frd(z[1], z[2], z[3]), p = fp(2 * pt(-abs(z[1] / z[4]), G - 1))) }))
  out$rd <- rd
  # 3 segmented: profile likelihood over integer change-points between the 5th and 95th percentile of volume
  bps <- seq(max(2, ceiling(quantile(d$x, .05))), floor(quantile(d$x, .95)), 1)
  mm <- model.matrix(as.formula(paste("~", paste(rhs, collapse = " + "))), d); y <- d[[v]]
  prof <- function(X, Xx, y) vapply(bps, function(bp) suppressWarnings(glm.fit(cbind(X, Xx, pmax(Xx - bp, 0)), y, family = binomial())$deviance), 0)
  if (length(bps) >= 3) {
    dv <- prof(mm, d$x, y); bh <- bps[which.min(dv)]; pci <- range(bps[dv <= min(dv) + qchisq(.95, 1)])
    dlin <- suppressWarnings(glm.fit(cbind(mm, d$x), y, family = binomial())$deviance); LR <- dlin - min(dv)
    d[, `:=`(s1 = x, s2 = pmax(x - bh, 0))]; m3 <- fitg(paste(v, "~ s1 + s2 +", paste(rhs, collapse = " + ")), d)
    sl <- lcon(m3, d, rbind(`onder (per operatie)` = c(s1 = 1, s2 = 0), `boven (per operatie)` = c(1, 1)))
    bb <- rep(NA_real_, 0)
    if (boot > 0) { ids <- unique(d$centrum); idx <- split(seq_len(nrow(d)), d$centrum)
      bb <- vapply(seq_len(boot), function(b) { s <- sample(ids, length(ids), TRUE); r <- unlist(idx[s], use.names = FALSE)
        dvb <- tryCatch(prof(mm[r, , drop = FALSE], d$x[r], y[r]), error = function(e) rep(NA, length(bps))); if (all(is.na(dvb))) NA else bps[which.min(dvb)] }, 0) }
    ppb <- NA
    if (pb > 0) { p0 <- suppressWarnings(glm.fit(cbind(mm, d$x), y, family = binomial())$fitted.values)
      lrb <- vapply(seq_len(pb), function(b) { ys <- rbinom(length(p0), 1, p0); dl <- suppressWarnings(glm.fit(cbind(mm, d$x), ys, family = binomial())$deviance); dl - min(prof(mm, d$x, ys)) }, 0)
      ppb <- (1 + sum(lrb >= LR)) / (1 + pb) }
    out$seg <- data.table(`Change-point` = bh, `Profiel-95% CI` = sprintf("%d-%d", pci[1], pci[2]),
                          `Centrum-bootstrap 95% CI` = if (length(bb) && sum(!is.na(bb)) > 10) sprintf("%g-%g", quantile(bb, .025, na.rm = TRUE, type = 1), quantile(bb, .975, na.rm = TRUE, type = 1)) else "-",
                          `% bootstrap aan rand` = if (length(bb) && sum(!is.na(bb)) > 10) sprintf("%.0f", 100 * mean(bb %in% range(bps), na.rm = TRUE)) else "-",
                          `OR onder (95% CI)` = fe(sl$est[1], sl$lo[1], sl$hi[1]), `p onder` = fp(sl$p[1]), `OR boven (95% CI)` = fe(sl$est[2], sl$lo[2], sl$hi[2]), `p boven` = fp(sl$p[2]),
                          `LR vs lineair` = sprintf("%.2f", LR), `p (parametrische bootstrap)` = if (is.na(ppb)) "-" else fp(ppb), Bereik = sprintf("%d-%d", min(bps), max(bps)))
    out$bp <- bh; out$bpci <- pci; out$bb <- bb }
  # 3b elbow of the case-mix-standardised risk curve (spline), 5th-95th percentile of volume; 95% CI: centre bootstrap
  #    (knots and curve estimated again in every replicate)
  eg <- seq(quantile(d$x, .05), quantile(d$x, .95), length.out = 60)
  mmb <- model.matrix(as.formula(paste("~", paste(rhs, collapse = " + "))), d)
  ecurve <- function(r, knb) { f <- suppressWarnings(glm.fit(cbind(mmb[r, , drop = FALSE], rcs3(d$x[r], knb)), y[r], family = binomial())); b <- f$coefficients; if (anyNA(b)) return(NULL)
    vapply(eg, function(g) mean(plogis(cbind(mmb[r, , drop = FALSE], rcs3(rep(g, length(r)), knb)) %*% b)), 0) }
  ec <- ecurve(seq_len(nrow(d)), kn); out$elbow <- if (is.null(ec)) NA else elbow_of(eg, ec); out$elbow_knots <- elbow_of(eg, rcs3(eg, kn)[, 2])
  eb <- numeric(0)
  if (boot > 0) { ids <- unique(d$centrum); idx <- split(seq_len(nrow(d)), d$centrum)
    eb <- vapply(seq_len(boot), function(b) { r <- unlist(idx[sample(ids, length(ids), TRUE)], use.names = FALSE); kb <- as.numeric(quantile(d$x[r], c(.10, .50, .90)))
      if (uniqueN(kb) < 3) return(NA_real_); z <- tryCatch(ecurve(r, kb), error = function(e) NULL); if (is.null(z)) NA_real_ else elbow_of(eg, z) }, 0) }
  out$elbow_ci <- if (sum(!is.na(eb)) > 10) sprintf("%.1f-%.1f", quantile(eb, .025, na.rm = TRUE), quantile(eb, .975, na.rm = TRUE)) else "-"
  # 4 fixed limits
  out$lim <- rbindlist(lapply(LIMS, function(k) { d[, lo_k := as.integer(x < k)]; if (uniqueN(d$lo_k) < 2 || sum(d[lo_k == 1][[v]]) < 1) return(NULL)
    m <- fitg(paste(v, "~ lo_k +", paste(rhs, collapse = " + ")), d); l <- lcon(m, d, matrix(1, 1, 1, dimnames = list("lo", "lo_k")))
    data.table(Grens = k, `<grens n/events (%)` = d[lo_k == 1, sprintf("%d/%d (%.1f%%)", sum(get(v)), .N, 100 * mean(get(v)))],
               `>=grens n/events (%)` = d[lo_k == 0, sprintf("%d/%d (%.1f%%)", sum(get(v)), .N, 100 * mean(get(v)))],
               `OR <grens vs >=grens (95% CI)` = fe(l$est, l$lo, l$hi), p = fp(l$p)) }))
  out$m2 <- m2; out$V <- V; out$kn <- kn; out$d <- d; out$SR <- SR; out$vals <- vals
  out$n <- sprintf("%d pt, %d events, %d centra", nrow(d), sum(d[[v]]), G)
  out }

# ---- Cox analyses ---------------------------------------------------------------------------------
cox_block <- function(d, xv, rhs, boot) {
  d <- copy(d); d[, x := get(xv)]; G <- uniqueN(d$centrum); q <- qt(.975, G - 1); out <- list()
  rc <- function(f) coxph(as.formula(f), d, cluster = centrum, robust = TRUE)
  d[, x10 := x / 10]; m1 <- rc(paste("Surv(time_d, status) ~ x10 +", paste(rhs, collapse = " + ")))
  b <- coef(m1)["x10"]; se <- sqrt(vcov(m1)["x10", "x10"]); out$lin <- data.table(est = b, lo = b - q * se, hi = b + q * se, p = 2 * pt(-abs(b / se), G - 1))
  kn <- as.numeric(quantile(d$x, c(.10, .50, .90))); S <- rcs3(d$x, kn); d[, c("vs1", "vs2") := as.data.table(S)]
  m2 <- rc(paste("Surv(time_d, status) ~ vs1 + vs2 +", paste(rhs, collapse = " + "))); bb <- coef(m2)[c("vs1", "vs2")]; Vv <- vcov(m2)[c("vs1", "vs2"), c("vs1", "vs2")]
  F1 <- as.numeric(t(bb) %*% solve(Vv) %*% bb) / 2; F2 <- as.numeric(bb[2]^2 / Vv[2, 2])
  vals <- VG[VG >= floor(min(d$x)) & VG <= ceiling(max(d$x))]; if (!10 %in% vals) vals <- sort(unique(c(vals, 10)))
  H <- rbindlist(lapply(vals, function(g) { w <- rcs3(g, kn)[1, ] - rcs3(10, kn)[1, ]; e <- sum(w * bb); s <- sqrt(max(as.numeric(t(w) %*% Vv %*% w), 0))
    data.table(`Volume per jaar` = g, `HR vs 10 (95% CI)` = if (g == 10) "referentie" else fe(e, e - q * s, e + q * s), p = if (g == 10) "-" else fp(2 * pt(-abs(e / max(s, 1e-12)), G - 1))) }))
  out$spl <- data.table(`p verband (robuust, F)` = fp(pf(F1, 2, G - 1, lower.tail = FALSE)), `p niet-lineair` = fp(pf(F2, 1, G - 1, lower.tail = FALSE)), knopen = paste(round(kn, 1), collapse = "/"))
  out$hr <- H
  bps <- seq(max(2, ceiling(quantile(d$x, .05))), floor(quantile(d$x, .95)), 1)
  mm <- model.matrix(as.formula(paste("~", paste(rhs, collapse = " + "))), d)[, -1, drop = FALSE]
  # elbow of the log-HR spline curve (5th-95th percentile of volume); 95% CI: centre bootstrap (knots and curve estimated again)
  eg <- seq(quantile(d$x, .05), quantile(d$x, .95), length.out = 60)
  hcurve <- function(r, knb) { f <- tryCatch(coxph(Surv(d$time_d[r], d$status[r]) ~ cbind(mm[r, , drop = FALSE], rcs3(d$x[r], knb))), error = function(e) NULL); if (is.null(f)) return(NULL)
    b <- tail(coef(f), 2); if (anyNA(b)) NULL else drop(rcs3(eg, knb) %*% b) }
  hc <- hcurve(seq_len(nrow(d)), kn); out$elbow <- if (is.null(hc)) NA else elbow_of(eg, hc); out$elbow_knots <- elbow_of(eg, rcs3(eg, kn)[, 2]); eb <- numeric(0)
  if (boot > 0) { ids <- unique(d$centrum); idx <- split(seq_len(nrow(d)), d$centrum)
    eb <- vapply(seq_len(boot), function(b) { r <- unlist(idx[sample(ids, length(ids), TRUE)], use.names = FALSE); kb <- as.numeric(quantile(d$x[r], c(.10, .50, .90)))
      if (uniqueN(kb) < 3) return(NA_real_); z <- hcurve(r, kb); if (is.null(z)) NA_real_ else elbow_of(eg, z) }, 0) }
  out$elbow_ci <- if (sum(!is.na(eb)) > 10) sprintf("%.1f-%.1f", quantile(eb, .025, na.rm = TRUE), quantile(eb, .975, na.rm = TRUE)) else "-"
  prof <- function(r) vapply(bps, function(bp) { X <- cbind(mm[r, , drop = FALSE], d$x[r], pmax(d$x[r] - bp, 0))
    f <- tryCatch(coxph(Surv(d$time_d[r], d$status[r]) ~ X), error = function(e) NULL); if (is.null(f)) NA else f$loglik[2] }, 0)
  if (length(bps) >= 3) {
    ll <- prof(seq_len(nrow(d))); bh <- bps[which.max(ll)]; pci <- range(bps[ll >= max(ll, na.rm = TRUE) - qchisq(.95, 1) / 2], na.rm = TRUE)
    d[, `:=`(s1 = x, s2 = pmax(x - bh, 0))]; m3 <- rc(paste("Surv(time_d, status) ~ s1 + s2 +", paste(rhs, collapse = " + ")))
    W <- rbind(onder = c(1, 0), boven = c(1, 1)); e <- as.numeric(W %*% coef(m3)[c("s1", "s2")]); s <- sqrt(pmax(diag(W %*% vcov(m3)[c("s1", "s2"), c("s1", "s2")] %*% t(W)), 0))
    bb2 <- numeric(0)
    if (boot > 0) { ids <- unique(d$centrum); idx <- split(seq_len(nrow(d)), d$centrum)
      bb2 <- vapply(seq_len(boot), function(b) { r <- unlist(idx[sample(ids, length(ids), TRUE)], use.names = FALSE); l <- prof(r); if (all(is.na(l))) NA else bps[which.max(l)] }, 0) }
    out$seg <- data.table(`Change-point` = bh, `Profiel-95% CI` = sprintf("%d-%d", pci[1], pci[2]),
                          `Centrum-bootstrap 95% CI` = if (sum(!is.na(bb2)) > 10) sprintf("%g-%g", quantile(bb2, .025, na.rm = TRUE, type = 1), quantile(bb2, .975, na.rm = TRUE, type = 1)) else "-",
                          `HR onder per operatie (95% CI)` = fe(e[1], e[1] - q * s[1], e[1] + q * s[1], 3), `p onder` = fp(2 * pt(-abs(e[1] / s[1]), G - 1)),
                          `HR boven per operatie (95% CI)` = fe(e[2], e[2] - q * s[2], e[2] + q * s[2], 3), `p boven` = fp(2 * pt(-abs(e[2] / s[2]), G - 1)),
                          `LR vs lineair` = sprintf("%.2f", 2 * (max(ll, na.rm = TRUE) - coxph(Surv(d$time_d, d$status) ~ cbind(mm, d$x))$loglik[2])), Bereik = sprintf("%d-%d", min(bps), max(bps)))
    out$bp <- bh; out$bpci <- pci; out$bb <- bb2 }
  out$n <- sprintf("%d pt, %d overleden, %d centra; mediane follow-up %.1f jaar", nrow(d), sum(d$status), G, median(d$time_d) / 365.25)
  out }

# ---- Kawczynski: per-centre HR/OR versus all other centres, RCS random-effects meta-regression, elbow ----------------
remr <- function(y, v, X) {   # REML random-effects meta-regression
  nll <- function(t2) { w <- 1 / (v + t2); XtWX <- crossprod(X * w, X); b <- solve(XtWX, crossprod(X * w, y)); r <- y - X %*% b
    0.5 * (sum(log(v + t2)) + as.numeric(determinant(XtWX)$modulus) + sum(w * r^2)) }
  t2 <- optimize(nll, c(0, 10 * var(y) + 1))$minimum; if (nll(0) <= nll(t2)) t2 <- 0
  w <- 1 / (v + t2); XtWX <- crossprod(X * w, X); Vb <- solve(XtWX); b <- as.numeric(Vb %*% crossprod(X * w, y))
  w0 <- 1 / v; b0 <- solve(crossprod(X * w0, X), crossprod(X * w0, y)); Q <- sum(w0 * (y - X %*% b0)^2); dfq <- length(y) - ncol(X)
  list(b = b, V = Vb, tau2 = t2, Q = Q, pQ = pchisq(Q, dfq, lower.tail = FALSE), I2 = max(0, (Q - dfq) / Q) * 100) }
elbow_of <- function(grid, fit) { xs <- (grid - min(grid)) / diff(range(grid)); ys <- (fit - min(fit)) / max(diff(range(fit)), 1e-12)
  ch <- ys[1] + (ys[length(ys)] - ys[1]) * xs; grid[which.max(abs(ch - ys))] }
kaw_block <- function(type, d, xm, rhs, adj) {
  d <- copy(d); cs <- d[, .(n = .N, ev = if (type == "surv") sum(status) else sum(early)), by = centrum]
  est <- rbindlist(lapply(cs$centrum, function(cn) { d[, this := as.integer(centrum == cn)]
    f <- paste(if (type == "surv") "Surv(time_d, status) ~ this" else "early ~ this", if (length(adj)) paste("+", paste(adj, collapse = " + ")))
    m <- tryCatch(if (type == "surv") coxph(as.formula(f), d) else glm(as.formula(f), binomial, d), error = function(e) NULL)
    if (is.null(m) || is.na(coef(m)["this"])) return(NULL); s <- sqrt(vcov(m)["this", "this"])
    data.table(centrum = cn, logr = coef(m)[["this"]], se = s) }))
  est <- merge(merge(est, cs, by = "centrum"), unique(d[, .(centrum, vol = get(xm))]), by = "centrum"); est <- est[is.finite(se) & se < 5]
  if (nrow(est) < 6) return(NULL)
  kn <- as.numeric(quantile(est$vol, c(.10, .50, .90))); X <- cbind(1, rcs3(est$vol, kn)); M <- remr(est$logr, est$se^2, X)
  zt <- function(i) { z <- M$b[i] / sqrt(M$V[i, i]); 2 * pnorm(-abs(z)) }
  pall <- pchisq(as.numeric(t(M$b[2:3]) %*% solve(M$V[2:3, 2:3]) %*% M$b[2:3]), 2, lower.tail = FALSE)
  grid <- seq(min(est$vol), max(est$vol), length.out = 200); Xg <- cbind(1, rcs3(grid, kn)); fit <- drop(Xg %*% M$b); se <- sqrt(rowSums((Xg %*% M$V) * Xg))
  h <- 1e-3 * diff(range(grid)); Dg <- cbind(0, (rcs3(grid + h, kn) - rcs3(grid - h, kn)) / (2 * h)); sl <- drop(Dg %*% M$b); sls <- sqrt(rowSums((Dg %*% M$V) * Dg))
  sig <- sl + 1.96 * sls < 0; elast <- if (any(sig)) { i <- max(which(sig)); if (i < length(grid)) grid[i + 1] else NA } else NA
  # NB with a 3-knot spline the elbow does not depend on the fitted coefficients: fit minus chord = b2 x (f - chord of f), so
  # its location is fixed by the knots and the volume range. Its uncertainty therefore comes only from which centres are
  # included: 95% interval from a bootstrap of centres (knots and range estimated again in every replicate).
  el <- elbow_of(grid, fit); el_knots <- elbow_of(grid, rcs3(grid, kn)[, 2])
  eld <- vapply(seq_len(NDRAW), function(b) { i <- sample(nrow(est), nrow(est), TRUE); vb <- est$vol[i]; if (uniqueN(vb) < 4) return(NA_real_)
    kb <- as.numeric(quantile(vb, c(.10, .50, .90))); if (uniqueN(kb) < 3) return(NA_real_); gb <- seq(min(vb), max(vb), length.out = 200)
    Mb <- tryCatch(remr(est$logr[i], est$se[i]^2, cbind(1, rcs3(vb, kb))), error = function(e) NULL); if (is.null(Mb)) NA_real_ else elbow_of(gb, drop(cbind(1, rcs3(gb, kb)) %*% Mb$b)) }, 0)
  list(est = est[order(vol), .(n, events = ev, `volume per jaar` = round(vol, 1), `HR/OR vs overige centra (95% CI)` = fe(logr, logr - 1.96 * se, logr + 1.96 * se))],   # no centre names; sorted by volume
       sum = data.table(Centra = nrow(est), knopen = paste(round(kn, 1), collapse = "/"), tau2 = sprintf("%.3f", M$tau2), `I2 %` = sprintf("%.0f", M$I2), `p Q` = fp(M$pQ),
                        `p verband` = fp(pall), `p niet-lineair` = fp(zt(3)), `Elbow (95% interval)` = sprintf("%.1f (%.1f-%.1f)", el, quantile(eld, .025, na.rm = TRUE), quantile(eld, .975, na.rm = TRUE)), `Elbow alleen uit knopen` = sprintf("%.1f", el_knots),
                        `Laatste volume met sign. dalende helling` = ifelse(is.na(elast), "-", sprintf("%.1f", elast))),
       curve = data.table(vol = grid, fit = fit, lo = fit - 1.96 * se, hi = fit + 1.96 * se), pts = est, el = el, eli = quantile(eld, c(.025, .975), na.rm = TRUE)) }

# ---- figures (pine green / light green) -----------------------------------------------------------
GR <- "#0A5C43"; LG <- "#CDEBDD"; MG <- "#3FA37C"
fig_curve <- function(L, file, title) { if (is.null(L$SR)) return(invisible(NULL))
  png(file, width = 1100, height = 800, res = 140); on.exit(dev.off()); par(mar = c(4.5, 4.8, 3, 1))
  g <- seq(min(L$d$x), max(L$d$x), length.out = 150); B <- function(z, gg) { Bm <- rcs3(rep(gg, nrow(z)), L$kn); z[, `:=`(vs1 = Bm[, 1], vs2 = Bm[, 2])]; z }
  S <- stdrisk(L$m2, L$V, L$d, B, g)
  plot(g, 100 * S$r, type = "n", ylim = c(0, max(100 * S$hi) * 1.1), xlab = "Operaties per centrumjaar (zelfde groep)", ylab = "Gestandaardiseerd risico (%)", main = title, las = 1, bty = "l")
  polygon(c(g, rev(g)), 100 * c(S$lo, rev(S$hi)), col = LG, border = NA); lines(g, 100 * S$r, lwd = 2.5, col = GR)
  if (!is.null(L$bp)) { abline(v = L$bp, lty = 2, col = MG); if (length(L$bb) && sum(!is.na(L$bb)) > 10) rect(quantile(L$bb, .025, na.rm = TRUE), par("usr")[3], quantile(L$bb, .975, na.rm = TRUE), par("usr")[3] + .03 * diff(par("usr")[3:4]), col = MG, border = NA)
    mtext(sprintf("change-point %d (bootstrap 95%% CI %s)", L$bp, L$seg$`Centrum-bootstrap 95% CI`), 3, .2, cex = .8, col = MG) }
  if (!is.na(L$elbow)) { abline(v = L$elbow, lty = 3, col = GR); mtext(sprintf("elbow %.1f (bootstrap 95%% CI %s)", L$elbow, L$elbow_ci), 3, -1, cex = .8, col = GR) }
  rug(jitter(L$d$x), col = MG) }
fig_kaw <- function(K, file, title, ylab) { if (is.null(K)) return(invisible(NULL))
  png(file, width = 1100, height = 800, res = 140); on.exit(dev.off()); par(mar = c(4.5, 4.8, 3, 1))
  p <- K$pts; lo <- exp(p$logr - 1.96 * p$se); hi <- exp(p$logr + 1.96 * p$se)
  plot(p$vol, exp(p$logr), log = "y", ylim = range(c(lo, hi, exp(K$curve$lo), exp(K$curve$hi))), pch = 16, col = GR, cex = 1.1, xlab = "Gemiddeld jaarvolume van het centrum", ylab = ylab, main = title, las = 1, bty = "l")
  polygon(c(K$curve$vol, rev(K$curve$vol)), exp(c(K$curve$lo, rev(K$curve$hi))), col = adjustcolor(LG, .8), border = NA)
  segments(p$vol, lo, p$vol, hi, col = MG); points(p$vol, exp(p$logr), pch = 16, col = GR); lines(K$curve$vol, exp(K$curve$fit), lwd = 2.5, col = GR); abline(h = 1, col = "grey50")
  abline(v = K$el, lty = 2, col = MG); mtext(sprintf("elbow %.1f (95%% interval %.1f-%.1f)", K$el, K$eli[1], K$eli[2]), 3, .2, cex = .8, col = MG) }

# ---- run ------------------------------------------------------------------------------------------
kern <- c(sprintf("ARTIKEL 2 - REVISIE (VOLUME EN UITKOMST) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  sprintf("%d-%d; non-acuut en acuut apart (D1). Correctie: leeftijd (spline), geslacht, EuroSCORE II (logit), eerdere hartchirurgie, jaar; FTR + aantal complicaties.", P0, P1),
  "OR/HR met 95% CI: CR2 (Satterthwaite) resp. robuust per centrum met t(centra - 1). Change-point: profile likelihood; centrum-bootstrap 95% CI (change-point steeds opnieuw geschat).",
  sprintf("Bootstraps: V1 %d, overige definities %d (alleen vroege sterfte en overleving); parametrische bootstrap-test %d. Complete case.", BOOT_PRIM, BOOT_SENS, B_PB), "")
OV <- list()
# A. centre-years and definitions
A1 <- VC[year >= P0 & year <= P1, .(Centra = uniqueN(centrum[n_all > 0]), Centrumjaren = sum(n_all > 0), `Operaties alle bogen` = sum(n_all), `waarvan geisoleerd` = sum(n_iso),
                                     `Mediaan per centrumjaar alle (IQR)` = sprintf("%.0f (%.0f-%.0f)", median(n_all[n_all > 0]), quantile(n_all[n_all > 0], .25), quantile(n_all[n_all > 0], .75)),
                                     `Mediaan geisoleerd (IQR)` = sprintf("%.0f (%.0f-%.0f)", median(n_iso[n_all > 0]), quantile(n_iso[n_all > 0], .25), quantile(n_iso[n_all > 0], .75))), by = .(Groep = grp)]
A2 <- rbindlist(lapply(c(5, 10, 15, 20), function(k) VC[year >= P0 & year <= P1 & n_all > 0, .(Grens = k, `Centrumjaren <grens (V1 alle bogen)` = sum(n_all < k), `<grens (V3 geisoleerd)` = sum(n_iso < k),
                                     `Wisselen van kant` = sum((n_all < k) != (n_iso < k)), `Pt in centrumjaren <grens V1` = sum(n_all[n_all < k]), `Pt <grens V3` = sum(n_iso[n_iso < k])), by = .(Groep = grp)]))
wo(A1, "A1_centrumjaren"); wo(A2, "A2_definities_grenzen")
kern <- c(kern, "A. CENTRUMJAREN EN VOLUMEDEFINITIES (centrumjaar = een centrum in een kalenderjaar; volume telt per centrumjaar)", pr(A1), "",
          "Centrumjaren onder vaste grenzen: alle bogen (V1) versus alleen geisoleerd (V3)", pr(A2), "")
for (g in GROUPS) {
  kern <- c(kern, strrep("=", 120), sprintf("GROEP: %s", toupper(g)), strrep("=", 120))
  for (dn in names(DEFS)) { df_ <- DEFS[[dn]]; CTX <- paste(g, dn)
    base <- d0[grp == g & (conc == 0L | !df_$iso)]; base <- base[!is.na(get(df_$x))]
    rhs <- c(RHS0, if (df_$conc) "conc")
    kern <- c(kern, sprintf("---- %s ----", df_$lab))
    for (v in names(OUTS)) { CTX <- paste(g, dn, v)
      if (dn != "V1" && !v %in% c("early", "d1y")) next
      d <- base[!is.na(get(v)) & (v != "d1y" | year <= D1Y_LAST)]
      d <- d[complete.cases(d[, c(COVARS_M1, "year_c", "centrum", if (v == "ftr") "n_compl"), with = FALSE])]
      if (sum(d[[v]]) < 10 || uniqueN(d$centrum) < 5) { kern <- c(kern, sprintf("%s: te weinig events", OUTS[[v]])); next }
      rr <- c(rhs, if (v == "ftr") "n_compl")
      L <- safe(logit_block(v, d, df_$x, rr, boot = if (v %in% c("early", "d1y")) df_$boot else if (dn == "V1") BOOT_SENS else 0, pb = if (dn == "V1" && v == "early") B_PB else 0), "logit_block")
      if (is.null(L)) { kern <- c(kern, sprintf("%s: analyse mislukt (zie diagnostiek)", OUTS[[v]])); next }
      sfx <- paste(gsub("-", "", g), dn, v, sep = "_")
      wo(cbind(L$spl, L$lin[, .(OR_per10 = fe(est, lo, hi), p_lin = fp(p))]), paste0("C_spline_lineair_", sfx)); wo(L$risk, paste0("C_risico_", sfx)); wo(L$rd, paste0("C_risicoverschil_", sfx))
      wo(L$seg, paste0("C_segmented_", sfx)); wo(L$lim, paste0("C_grenzen_", sfx))
      kern <- c(kern, sprintf("%s (%s)", OUTS[[v]], L$n),
        sprintf("  Lineair: OR per 10 %s p %s | spline: p verband %s (df %s), p niet-lineair %s (df %s)", fe(L$lin$est, L$lin$lo, L$lin$hi), fp(L$lin$p), L$spl$`p verband HTZ`, L$spl$`df verband`, L$spl$`p niet-lineair HTZ`, L$spl$`df niet-lin`),
        paste0("  Risico % (95% CI): ", paste(sprintf("%g: %s", L$risk$`Volume per jaar`, L$risk$`Risico % (95% CI)`), collapse = " | ")),
        if (nrow(L$rd)) paste0("  Risicoverschil: ", paste(sprintf("%s %s p %s", L$rd$Vergelijking, L$rd$`Risicoverschil %-punt (95% CI)`, L$rd$p), collapse = " | ")),
        if (!is.null(L$seg)) sprintf("  Change-point %d (profiel %s; bootstrap %s; %s%% aan rand) | OR onder %s p %s | boven %s p %s | LR %s p %s",
                                     L$seg$`Change-point`, L$seg$`Profiel-95% CI`, L$seg$`Centrum-bootstrap 95% CI`, L$seg$`% bootstrap aan rand`, L$seg$`OR onder (95% CI)`, L$seg$`p onder`,
                                     L$seg$`OR boven (95% CI)`, L$seg$`p boven`, L$seg$`LR vs lineair`, L$seg$`p (parametrische bootstrap)`),
        sprintf("  Elbow van de gestandaardiseerde risicocurve: %s (centrum-bootstrap 95%% CI %s; uit knopen alleen %.1f)", ifelse(is.na(L$elbow), "-", sprintf("%.1f", L$elbow)), L$elbow_ci, L$elbow_knots),
        if (!is.null(L$lim) && nrow(L$lim)) paste0("  Grenzen (OR <grens vs >=grens): ", paste(sprintf("%d %s p %s", L$lim$Grens, L$lim$`OR <grens vs >=grens (95% CI)`, L$lim$p), collapse = " | ")))
      if (!is.null(L$seg)) OV[[length(OV) + 1]] <- data.table(Groep = g, Definitie = dn, Uitkomst = OUTS[[v]], Methode = "gesegmenteerd (profile likelihood)",
                                                           Schatting = as.character(L$seg$`Change-point`), `95% CI` = sprintf("profiel %s; bootstrap %s", L$seg$`Profiel-95% CI`, L$seg$`Centrum-bootstrap 95% CI`))
      OV[[length(OV) + 1]] <- data.table(Groep = g, Definitie = dn, Uitkomst = OUTS[[v]], Methode = "elbow van risicocurve (spline)",
                                         Schatting = ifelse(is.na(L$elbow), "-", sprintf("%.1f", L$elbow)), `95% CI` = sprintf("bootstrap %s; uit knopen %.1f", L$elbow_ci, L$elbow_knots))
      if (dn == "V1" && v == "early") safe(fig_curve(L, file.path(out_dir(SUB), paste0("figuur_vroege_sterfte_", gsub("-", "", g), ".png")), paste(g, "- vroege sterfte, volume alle bogen")), "figuur")
    }
    # long-term survival
    CTX <- paste(g, dn, "overleving")
    ds <- base[!is.na(time_d) & !is.na(status) & time_d >= 0]; ds <- ds[complete.cases(ds[, c(COVARS_M1, "year_c", "centrum"), with = FALSE])]
    C <- safe(cox_block(ds, df_$x, rhs, boot = df_$boot), "cox_block")
    if (!is.null(C)) { sfx <- paste(gsub("-", "", g), dn, "overleving", sep = "_"); wo(C$spl, paste0("C_cox_spline_", sfx)); wo(C$hr, paste0("C_cox_hr_", sfx)); wo(C$seg, paste0("C_cox_segmented_", sfx))
      kern <- c(kern, sprintf("Langetermijnoverleving (%s)", C$n),
        sprintf("  Lineair: HR per 10 %s p %s | spline: p verband %s, p niet-lineair %s", fe(C$lin$est, C$lin$lo, C$lin$hi), fp(C$lin$p), C$spl$`p verband (robuust, F)`, C$spl$`p niet-lineair`),
        paste0("  HR vs 10 per jaar: ", paste(sprintf("%g: %s", C$hr$`Volume per jaar`, C$hr$`HR vs 10 (95% CI)`), collapse = " | ")),
        if (!is.null(C$seg)) sprintf("  Change-point %d (profiel %s; bootstrap %s) | HR onder per operatie %s p %s | boven %s p %s",
                                     C$seg$`Change-point`, C$seg$`Profiel-95% CI`, C$seg$`Centrum-bootstrap 95% CI`, C$seg$`HR onder per operatie (95% CI)`, C$seg$`p onder`, C$seg$`HR boven per operatie (95% CI)`, C$seg$`p boven`),
        sprintf("  Elbow van de HR-curve: %s (centrum-bootstrap 95%% CI %s; uit knopen alleen %.1f)", ifelse(is.na(C$elbow), "-", sprintf("%.1f", C$elbow)), C$elbow_ci, C$elbow_knots))
      OV[[length(OV) + 1]] <- data.table(Groep = g, Definitie = dn, Uitkomst = "Langetermijnoverleving", Methode = "elbow van HR-curve (spline Cox)",
                                         Schatting = ifelse(is.na(C$elbow), "-", sprintf("%.1f", C$elbow)), `95% CI` = sprintf("bootstrap %s; uit knopen %.1f", C$elbow_ci, C$elbow_knots))
      if (!is.null(C$seg)) OV[[length(OV) + 1]] <- data.table(Groep = g, Definitie = dn, Uitkomst = "Langetermijnoverleving", Methode = "gesegmenteerd Cox (profile likelihood)",
                                                           Schatting = as.character(C$seg$`Change-point`), `95% CI` = sprintf("profiel %s; bootstrap %s", C$seg$`Profiel-95% CI`, C$seg$`Centrum-bootstrap 95% CI`)) }
    # Kawczynski method (V1 and V3)
    if (dn %in% c("V1", "V3")) { xm <- if (dn == "V1") "n_mean" else "n_mean_iso"
      ADJK <- list(unadj = list(t = NULL, lab = "ongecorrigeerd"), es = list(t = c(covar_terms(c("age", "female", "logit_es2"), specs), if (df_$conc) "conc"), lab = "gecorrigeerd voor leeftijd, geslacht, EuroSCORE II"),
                   adj = list(t = rhs, lab = "volledig gecorrigeerd (+ eerdere hartchirurgie, jaar)"))
      for (tp in c("surv", "early")) for (ak in names(ADJK)) { adj <- ADJK[[ak]]$t; CTX <- paste(g, dn, "Kawczynski", tp, ak)
        dk <- if (tp == "surv") ds else { z <- base[!is.na(early)]; z[complete.cases(z[, c(COVARS_M1, "year_c", "centrum"), with = FALSE])] }
        K <- safe(kaw_block(tp, dk, xm, rhs, adj), "kaw_block"); if (is.null(K)) next
        lab <- sprintf("%s, %s", if (tp == "surv") "overleving (HR)" else "vroege sterfte (OR)", ADJK[[ak]]$lab)
        sfx <- paste(gsub("-", "", g), dn, tp, ak, sep = "_"); wo(K$est, paste0("D_kawczynski_centra_", sfx)); wo(K$sum, paste0("D_kawczynski_", sfx))
        kern <- c(kern, sprintf("Kawczynski-methode, %s: %d centra; tau2 %s, I2 %s%%, p Q %s | p verband %s, p niet-lineair %s | elbow %s (alleen uit knopen: %s) | laatste sign. dalende helling %s",
                                lab, K$sum$Centra, K$sum$tau2, K$sum$`I2 %`, K$sum$`p Q`, K$sum$`p verband`, K$sum$`p niet-lineair`, K$sum$`Elbow (95% interval)`, K$sum$`Elbow alleen uit knopen`, K$sum$`Laatste volume met sign. dalende helling`))
        OV[[length(OV) + 1]] <- data.table(Groep = g, Definitie = dn, Uitkomst = lab, Methode = "elbow (Kawczynski, meta-regressie RCS)", Schatting = sub(" .*", "", K$sum$`Elbow (95% interval)`),
                                           `95% CI` = sub("^[^ ]* ", "", K$sum$`Elbow (95% interval)`))
        if (ak != "unadj") safe(fig_kaw(K, file.path(out_dir(SUB), paste0("figuur_kawczynski_", sfx, ".png")), paste(g, "-", lab, "-", dn), if (tp == "surv") "HR vs overige centra" else "OR vs overige centra"), "figuur") } }
    kern <- c(kern, "")
  }
}
OVT <- rbindlist(OV); wo(OVT, "E_overzicht_changepoints")
kern <- c(kern, strrep("=", 120), "E. OVERZICHT CHANGE-POINTS / DREMPELS (operaties per jaar; schatting met 95% CI)", strrep("=", 120), pr(OVT), "")
DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek")
kern <- c(kern, "DIAGNOSTIEK (volledig: diagnostiek.csv)", pr(if (nrow(DG)) DG[, .N, by = Type] else data.table(Type = "geen meldingen", N = 0L)))
f_kern <- file.path(out_dir(SUB), "kern_artikel2_revisie.txt"); writeLines(kern, f_kern); cat(kern, sep = "\n")
cat("\nKLAAR. Kerntabellen (hierboven):", normalizePath(f_kern), "\n  Figuren en CSV-bestanden in:", normalizePath(out_dir(SUB)), "\n")
