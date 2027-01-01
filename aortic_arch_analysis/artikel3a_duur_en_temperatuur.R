# =============================================================================
# artikel3a_duur_en_temperatuur.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, non-acute, 01-01-2027
# DEEL 1. From which duration of circulatory arrest do complications increase - overall and per nadir temperature?
# Population: non-acute arch surgery WITH circulatory arrest (arrest 'no' with duration > 5 min counted as 'yes') and known duration;
# 2018-2024 and 2013-2024; complete case. Every model: age, sex, EuroSCORE II (logit), redo + random intercept per hospital (model 3),
# and nadir temperature (continuous) where temperature is not stratified. No other adjustment factors.
# A. Duration as restricted cubic spline (3 knots, 10/50/90th percentile): OR versus 20 min per 5 min (95% CI, delta method), shown only
#    where supported (>= 20 patients, >= 3 events and >= 3 non-events within +-5 min). 'Vanaf' = first duration > 20 min at which the
#    lower 95% limit of the OR exceeds 1 (descriptive; not a change-point estimate). p overall / non-linear by likelihood ratio.
# B. Duration groups <=20 / 21-30 / 31-40 / 41-50 / 51-60 / >60 min: events/n and OR versus <=20 min.
# C. Per nadir temperature category (<=20 / 20.1-25 / 25.1-30 C; >30 C too small): A repeated within each category, plus groups
#    <=30 / 31-45 / 46-60 / >60 min versus <=30. Interaction duration (spline) x temperature category: likelihood ratio.
# D. Temperature continuous: OR per 10 min longer at 18/20/22/24/26/28 C (model with duration x temperature, both linear).
# Output deel 1: results/complete_case/paper3a_duur_drempel/.
# ---- DEEL 2 (analysis plan of the author) ----
# Question: does the risk of a longer circulatory arrest increase to the same extent at different nadir temperatures?
# Population: non-acute arch surgery WITH circulatory arrest (arrest 'no' with duration > 5 min counted as 'yes') and known duration;
# 2018-2024 and 2013-2024; complete case. Adjustment (as specified by the author): age, sex, EuroSCORE II (logit). Temperature always
# continuous as restricted cubic spline (3 knots, 10/50/90th percentile). Primary: random intercept per hospital (RI); sensitivity:
# hospital as fixed effect (FE).
# Model A: outcome ~ duration (per 10 min, linear) + temperature spline + covariates.
# Model B: duration as restricted cubic spline (3 knots, 10/50/90th percentile): p overall and p non-linear (likelihood ratio);
#          local OR per 10 min longer around 20/30/40/50/60/75/90 min, shown only within the 5th-95th percentile of duration and where
#          supported (>= 20 patients, >= 3 events and >= 3 non-events within +-5 min), so that no apparent threshold rests on a few
#          patients with very long arrest. No single 'optimal' duration is estimated.
# Model C (main question): duration (per 10 min) x temperature (spline): interaction p (likelihood ratio, 2 df) and OR per 10 min
#          longer at 18/20/22/24/26/28 C. Supplementary: pre-defined categories <=20 / 20.1-25 / >25 C: OR per 10 min within each
#          category (from one model with duration x category) and interaction p (2 df).
# Checks: temperature and duration variation within hospitals (random codes, no names, no ranking); sensitivity analysis of model C
#          in hospitals with >= 10 patients in at least 2 temperature categories.
# Output deel 2: results/complete_case/paper3a_duur_x_temperatuur/. Run: source(file.choose()); press Enter between parts.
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
suppressMessages(library(data.table)); options(width = 150)
if (!requireNamespace("lme4", quietly = TRUE)) stop("Het package lme4 ontbreekt. Er is niets geschreven.")
SUB <- "paper3a_duur_drempel"; set.seed(CONFIG$seed); NDRAW <- 1000; MIN_SUP <- 20; MIN_EV <- 3; HERC_MIN <- 5; BREEDTE <- 140
log_msg("Start artikel3a_duur_drempel")
d0 <- copy(analysis_datasets()[[1]])
if (is.function(getOption("a3p.hook"))) d0 <- getOption("a3p.hook")(d0)   # test option only
need <- c("year", "centrum", "acute", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "renal")
miss <- setdiff(need, names(d0)); if (length(miss)) stop("variabele(n) niet in de data: ", paste(miss, collapse = ", "), ". Er is niets geschreven.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0 <- d0[acute %in% 0L]
d0[, `:=`(conc = as.integer(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)), arrest = as.integer(circ_arrest_b),
          age10 = age / 10, female = as.integer(female), redo = as.integer(prior_cs), centrum = factor(as.character(centrum)))]
d0[, herc := as.integer(arrest %in% 0L & !is.na(ca_min) & ca_min > HERC_MIN)]; N_HERC <- sum(d0$herc); d0[herc == 1L, arrest := 1L]
d0[, cadur := fifelse(arrest %in% 1L & !is.na(ca_min) & ca_min > 0, as.numeric(ca_min), NA_real_)]
rc <- grep("^reinterv_30d$", names(d0), ignore.case = TRUE, value = TRUE)
if (length(rc)) { v <- suppressWarnings(as.numeric(as.character(d0[[rc]]))); v[v %in% -1] <- NA; d0[, rethor := fifelse(is.na(v), NA_integer_, as.integer(v == 10))] }
STK <- if ("stroke_comp" %in% names(d0)) "stroke_comp" else "stroke_def"
if (!"stroke_any" %in% names(d0)) d0[, stroke_any := get(STK)]
compo <- function(cols) { m <- as.matrix(d0[, cols, with = FALSE]); apply(m, 1, function(r) if (any(r == 1, na.rm = TRUE)) 1L else if (anyNA(r)) NA_integer_ else 0L) }
d0[, operm := compo(c("dzh", "d30"))]
CMAJ <- intersect(c("stroke_any", "renal", "gi"), names(d0)); d0[, comp_major := compo(CMAJ)]   # major complication: renal failure OR any stroke OR GI complication
d0[, tcat := factor(fcase(temp_min <= 20, "diep", temp_min <= 28, "matig", temp_min <= 34, "mild", default = NA_character_), c("matig", "diep", "mild"))]
d0[, `:=`(Tc = temp_min - 24, D10 = (cadur - 30) / 10)]          # temperature centred at 24 C; duration per 10 min, centred at 30 min
OUTP <- c(operm = "Operatieve sterfte (ziekenhuis of 30 dagen)", comp_major = "Major complicatie (nierfalen, beroerte of GI-complicatie)")
# all outcomes analysed separately in sections 1 and 2 (whole population); spline 3 knots
OUTA <- c(OUTP, dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte (operaties t/m laatste jaar met follow-up)",
          renal = "Nierfalen", stroke_any = "Beroerte (elk)", stroke_def = "Beroerte met restverschijnselen", vent24 = "Beademing >24 uur",
          rethor = "Interventie bloeding/tamponade binnen 30 dagen", gi = "GI-complicatie")
OUTA <- OUTA[names(OUTA) %in% names(d0)]; D1Y_LAST <- CONFIG$d1y_last_year
odat <- function(x, v) { z <- x[!is.na(get(v))]; if (v == "d1y") z <- z[year <= D1Y_LAST]; z[, centrum := droplevels(centrum)]; z }
COMPL <- c(operm = "Operatieve sterfte", comp_major = "Major complicatie", renal = "Nierfalen", stroke_any = "Beroerte (elk)", stroke_def = "Beroerte met restverschijnselen",
           vent24 = "Beademing >24 uur", rethor = "Interventie bloeding/tamponade", gi = "GI-complicatie")
COMPL <- COMPL[names(COMPL) %in% names(d0)]
COV2 <- c("age10", "female", "logit_es2", "redo"); COV3 <- COV2   # model 3 = model 2 covariates + random intercept (no concomitant surgery)
P1 <- max(CONFIG$study_years); PERIODS <- list(list(p0 = 2018L, lab = "HOOFDANALYSE 2018-2024"), list(p0 = min(CONFIG$study_years), lab = "GEVOELIGHEIDSANALYSE 2013-2024"))
FG <- seq(18, 34, by = 0.2); DUR <- c(15, 30, 45, 60)

# ---- helpers ------------------------------------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
fo <- function(e, se, s = 1) if (!is.finite(se) || abs(s * e) > 8 || abs(s) * se > 4) "niet schatbaar" else sprintf("%.2f (%.2f-%.2f)", exp(s * e), exp(s * e - 1.96 * abs(s) * se), exp(s * e + 1.96 * abs(s) * se))
DIAG <- list(); CTX <- ""
diag_add <- function(type, msg) DIAG[[length(DIAG) + 1]] <<- data.table(Context = CTX, Type = type, Melding = substr(paste(msg, collapse = " "), 1, 300))
safe <- function(expr, what) tryCatch(expr, error = function(e) { diag_add(paste("mislukt:", what), conditionMessage(e)); NULL })
rcs_basis <- function(x, knots, pre = "s") { k <- length(knots); nrm <- (knots[k] - knots[1])^2
  b <- sapply(seq_len(k - 2), function(j) (pmax(x - knots[j], 0)^3 - pmax(x - knots[k - 1], 0)^3 * (knots[k] - knots[j]) / (knots[k] - knots[k - 1]) +
         pmax(x - knots[k], 0)^3 * (knots[k - 1] - knots[j]) / (knots[k] - knots[k - 1])) / nrm)
  m <- cbind(x, matrix(b, ncol = k - 2)); colnames(m) <- paste0(pre, seq_len(ncol(m))); m }
fitm <- function(f, x, ri) withCallingHandlers({
    if (!ri) glm(as.formula(f), binomial, x) else
      suppressMessages(lme4::glmer(as.formula(paste(f, "+ (1 | centrum)")), data = x, family = binomial,
                                   control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))) },
  warning = function(w) { diag_add("waarschuwing", paste(conditionMessage(w), "|", f)); invokeRestart("muffleWarning") })
cf <- function(m) if (inherits(m, "glm")) coef(m) else lme4::fixef(m)
# glmer: covariance from RX (use.hessian = FALSE); the finite-difference Hessian proved unreliable (far too small SEs) in testing
vc <- function(m) { V <- withCallingHandlers(as.matrix(if (inherits(m, "glm")) vcov(m) else vcov(m, use.hessian = FALSE)), warning = function(w) { if (!grepl("differ by", conditionMessage(w))) diag_add("vcov", conditionMessage(w)); invokeRestart("muffleWarning") }); dimnames(V) <- list(names(cf(m)), names(cf(m))); V }
Xf <- function(m) if (inherits(m, "glm")) model.matrix(m) else lme4::getME(m, "X")
lrp <- function(m0, m1) { s <- as.numeric(2 * (logLik(m1) - logLik(m0))); df <- attr(logLik(m1), "df") - attr(logLik(m0), "df"); pchisq(max(s, 0), df, lower.tail = FALSE) }
wz <- function(m, term, s = 1) { b <- cf(m)[term]; se <- sqrt(vc(m)[term, term]); t <- fo(b, se, s); list(txt = t, p = if (t == "niet schatbaar") NA else 2 * pnorm(-abs(b / se))) }
rhs <- function(...) { z <- c(...); if (length(z)) paste(z, collapse = " + ") else "1" }
support <- function(t, y, grid) vapply(grid, function(g) { w <- abs(t - g) <= 1; n <- sum(w); e <- sum(y[w] == 1); n >= MIN_SUP && e >= MIN_EV && (n - e) >= MIN_EV }, logical(1))
NBIN <- 250
stdmean <- function(l0, cs) { n <- length(l0); if (n > NBIN) { o <- sort(l0); g <- ceiling(seq_len(n) * NBIN / n); cnt <- tabulate(g, NBIN); l0 <- as.numeric(rowsum(o, g)) / cnt; w <- cnt / n } else w <- rep(1 / n, n)
  as.numeric(crossprod(w, plogis(outer(l0, cs, "+")))) }
cholish <- function(V) tryCatch(chol(V), error = function(e) { ev <- eigen(V, symmetric = TRUE); t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nrow(V))) })
P <- function(...) { for (l in c(...)) { ind <- nchar(l) - nchar(sub("^ +", "", l)); w <- strwrap(l, width = BREEDTE, indent = ind, exdent = ind + 4); if (!length(w)) w <- ""; OUT <<- c(OUT, w) } }
nev <- function(x, v) sprintf("%d pt, %d events, %d centra", nrow(x), sum(x[[v]] == 1), uniqueN(x$centrum))

# ---- 1. temperature: linear OR and restricted cubic spline, for one model -------------------------------------
# Risks are standardised over the sample (random effect 0 = average hospital for model 3); minimum per 0.2 C within the supported
# range; 95% interval of the minimum from 1000 draws of the fixed effects; OR curve versus 24 C.
tempmod <- function(v, x, cov, ri, nk) {
  kn <- as.numeric(quantile(x$temp_min, if (nk == 3) c(.10, .50, .90) else c(.05, .35, .65, .95))); B <- rcs_basis(x$temp_min - 24, kn - 24); sn <- colnames(B)   # centred at 24 C (numerical stability)
  x <- cbind(x, B)
  m0 <- fitm(paste(v, "~", rhs(cov)), x, ri); ml <- fitm(paste(v, "~", rhs("s1", cov)), x, ri); ms <- fitm(paste(v, "~", rhs(sn, cov)), x, ri)
  o1 <- wz(ml, "s1", 1); o5 <- wz(ml, "s1", 5)
  b <- cf(ms); V <- vc(ms); X <- Xf(ms); ns <- setdiff(names(b), sn); BF <- rcs_basis(FG - 24, kn - 24)
  sup <- support(x$temp_min, x[[v]], FG); l0 <- as.numeric(X[, ns, drop = FALSE] %*% b[ns])
  r <- stdmean(l0, as.numeric(BF %*% b[sn])); low <- if (any(sup)) FG[sup][which.min(r[sup])] else NA
  Bd <- sweep(matrix(rnorm(length(b) * NDRAW), NDRAW) %*% cholish(V), 2, b, "+"); colnames(Bd) <- names(b)
  L0 <- X[, ns, drop = FALSE] %*% t(Bd[, ns, drop = FALSE]); CS <- BF[sup, , drop = FALSE] %*% t(Bd[, sn, drop = FALSE])
  mn <- if (any(sup)) vapply(seq_len(NDRAW), function(d) FG[sup][which.min(stdmean(L0[, d], CS[, d]))], numeric(1)) else NA
  D <- sweep(BF, 2, rcs_basis(0, kn - 24)[1, ], "-"); e <- as.numeric(D %*% b[sn]); se <- sqrt(pmax(rowSums((D %*% V[sn, sn]) * D), 0))
  at <- match(c(18, 20, 22, 24, 26, 28, 30), round(FG, 1))
  list(n = nev(x, v), or1 = o1$txt, p1 = o1$p, or5 = o5$txt, p_all = lrp(m0, ms), p_nl = lrp(ml, ms), knots = paste(sprintf("%.1f", kn), collapse = "/"),
       low = low, lowci = if (any(sup)) quantile(mn, c(.025, .975)) else c(NA, NA), rand = if (any(sup)) mean(mn %in% range(FG[sup])) else NA,
       risk = sprintf("%d C %.1f%%%s", c(18, 20, 22, 24, 26, 28, 30), 100 * r[at], ifelse(sup[at], "", "*")),
       curve = data.table(t = FG, or = exp(e), lo = exp(e - 1.96 * se), hi = exp(e + 1.96 * se), sup = sup)) }
# within- and between-hospital association (model 3 covariates, random intercept)
wb <- function(v, x) { x <- copy(x); x[, Tm := mean(temp_min), by = centrum]; x[, `:=`(Tw = temp_min - Tm, Tb = Tm - 24)]
  m <- fitm(paste(v, "~", rhs("Tw", "Tb", COV3)), x, TRUE); a <- wz(m, "Tw", 5); b <- wz(m, "Tb", 5)
  sprintf("binnen ziekenhuis OR per 5 C warmer %s p %s | tussen ziekenhuizen (gemiddelde temperatuur van het ziekenhuis) OR per 5 C warmer %s p %s", a$txt, fp(a$p), b$txt, fp(b$p)) }

# ---- secondary analyses (all multilevel, model 3 covariates) --------------------------------------------------------
klas <- function(v, x, cov) { x <- x[!is.na(tcat)]; x[, tcat := droplevels(tcat)]; m <- fitm(paste(v, "~", rhs("tcat", cov)), x, TRUE)
  ct <- x[, .(n = .N, ev = sum(get(v) == 1)), by = tcat]
  rr <- sapply(c("diep", "mild"), function(k) { t <- paste0("tcat", k); if (!t %in% names(cf(m))) return(sprintf("%s vs matig: -", k)); z <- wz(m, t); sprintf("%s vs matig %s p %s", k, z$txt, fp(z$p)) })
  paste0(paste(sprintf("%s %d/%d (%.1f%%)", ct$tcat, ct$ev, ct$n, 100 * ct$ev / ct$n), collapse = " | "), " || OR ", paste(rr, collapse = " | ")) }
tdint <- function(v, x) { x <- x[!is.na(D10)]; m <- fitm(paste(v, "~", rhs("Tc * D10", COV3)), x, TRUE); b <- cf(m); V <- vc(m)
  it <- wz(m, "Tc:D10"); dmain <- wz(m, "D10")
  per <- sapply(DUR, function(d) { w <- c(Tc = 5, `Tc:D10` = 5 * (d - 30) / 10); e <- sum(w * b[names(w)]); se <- sqrt(as.numeric(t(w) %*% V[names(w), names(w)] %*% w))
    sprintf("%d min %s", d, fo(e, se)) })
  X <- Xf(m); xd <- x$D10; ns <- setdiff(names(b), c("Tc", "D10", "Tc:D10"))
  l0 <- as.numeric(X[, ns, drop = FALSE] %*% b[ns]); TG <- seq(18, 30, by = 0.5)
  cur <- rbindlist(lapply(DUR, function(d) { dd <- (d - 30) / 10; data.table(t = TG, d = d, r = stdmean(l0, b["Tc"] * (TG - 24) + b["D10"] * dd + b["Tc:D10"] * (TG - 24) * dd)) }))
  rk <- sapply(DUR, function(dd) { z <- cur[d == dd & t %in% c(20, 24, 28)]; sprintf("%d min %s", dd, paste(sprintf("%.1f", 100 * z$r), collapse = "/")) })
  list(n = nev(x, v), it = sprintf("interactie temperatuur x duur: OR per 1 C warmer x 10 min langer %s p %s", it$txt, fp(it$p)),
       dm = sprintf("duur bij 24 C: OR per 10 min langer %s p %s", dmain$txt, fp(dmain$p)),
       per = paste("OR per 5 C warmer bij", paste(per, collapse = " | ")), rk = paste("risico % bij 20/24/28 C:", paste(rk, collapse = " | ")), cur = cur) }
concint <- function(v, x) { m <- fitm(paste(v, "~", rhs("Tc * conc", COV2)), x, TRUE); it <- wz(m, "Tc:conc", 5)
  st <- sapply(0:1, function(k) { xs <- x[conc == k]; xs[, centrum := droplevels(centrum)]
    r <- tryCatch({ ms <- fitm(paste(v, "~", rhs("Tc", COV2)), xs, TRUE); z <- wz(ms, "Tc", 5); sprintf("OR per 5 C warmer %s p %s; %s", z$txt, fp(z$p), klas(v, xs, COV2)) }, error = function(e) "niet schatbaar")
    sprintf("%s (%s): %s", c("geisoleerd", "met CABG/klep")[k + 1], nev(xs, v), r) })
  c(sprintf("interactie temperatuur x gelijktijdige CABG/klep: ratio van OR per 5 C %s p %s", it$txt, fp(it$p)), st) }
durcompl <- function(v, x) { x <- x[!is.na(D10) & !is.na(get(v))]; if (sum(x[[v]] == 1) < 10) return(sprintf("%s: < 10 events", COMPL[[v]]))
  m <- fitm(paste(v, "~", rhs("D10", "Tc", COV3)), x, TRUE); z <- wz(m, "D10")
  dk <- as.numeric(quantile(x$cadur, c(.1, .5, .9))); x <- cbind(x, rcs_basis(x$cadur - 30, dk - 30, "dd"))
  ms <- fitm(paste(v, "~", rhs("dd1", "dd2", "Tc", COV3)), x, TRUE); ml <- fitm(paste(v, "~", rhs("dd1", "Tc", COV3)), x, TRUE)
  sprintf("%s (%s): OR per 10 min langer %s p %s; niet-lineair p %s", COMPL[[v]], nev(x, v), z$txt, fp(z$p), fp(lrp(ml, ms))) }

# ---- figures ----------------------------------------------------------------------------------------------
fig_or <- function(L, lab, tag) { nc <- if (length(L) <= 2) 2 else 3; nr <- ceiling(length(L) / nc)
  png(file.path(out_dir(SUB), paste0("figuur_OR_temperatuur_", tag, ".png")), width = 550 * nc, height = 430 * nr + 40, res = 110)
  op <- par(mfrow = c(nr, nc), mar = c(4.2, 4.6, 2.6, 1), las = 1, oma = c(0, 0, 1.6, 0))
  for (i in seq_along(L)) { v <- names(L)[i]; U <- L[[v]]; cv <- U$curve[sup == TRUE]; if (!nrow(cv)) { plot.new(); next }
    yl <- c(0, min(5, max(2, max(cv$hi) * 1.05)))
    plot(cv$t, cv$or, type = "n", ylim = yl, xlab = "Nadirtemperatuur (C)", ylab = "OR (95% BI) vs 24 C", main = paste0(LETTERS[i], ". ", OUTA[[v]]), cex.main = 0.9, font.main = 1)
    polygon(c(cv$t, rev(cv$t)), c(pmin(cv$lo, yl[2]), rev(pmin(cv$hi, yl[2]))), col = "#A8D5BA", border = NA)
    lines(cv$t, cv$or, col = "#01796F", lwd = 2.2); abline(h = 1, lty = 2, col = "grey30")
    if (is.finite(U$low)) { abline(v = U$low, lty = 3, col = "#01796F", lwd = 1.6); mtext(sprintf("%.1f", U$low), side = 1, at = U$low, line = 0.3, cex = 0.7, col = "#01796F") }
    legend("topleft", bty = "n", cex = 0.8, text.font = 3, legend = c(sprintf("Verband p = %s", fp(U$p_all)), sprintf("Niet-lineair p = %s", fp(U$p_nl)))) }
  mtext(sprintf("%s | model 3: leeftijd, geslacht, EuroSCORE II, redo + random intercept ziekenhuis | stippellijn = laagste risico", lab), outer = TRUE, cex = 0.75)
  par(op); dev.off() }
fig_td <- function(L, lab, tag) { png(file.path(out_dir(SUB), paste0("figuur_temperatuur_x_duur_", tag, ".png")), width = 1100, height = 470, res = 110)
  op <- par(mfrow = c(1, 2), mar = c(4.2, 4.6, 2.6, 1), las = 1, oma = c(0, 0, 1.6, 0)); col <- c("#0B3D2E", "#01796F", "#3FA37C", "#7CC4A0"); lt <- c(1, 2, 4, 3)
  for (i in seq_along(L)) { v <- names(L)[i]; cu <- L[[v]]$cur; if (is.null(cu)) { plot.new(); next }
    plot(cu$t, 100 * cu$r, type = "n", ylim = c(0, max(100 * cu$r) * 1.15), xlab = "Nadirtemperatuur (C)", ylab = "Gestandaardiseerd risico (%)", main = paste0(LETTERS[i], ". ", OUTP[[v]]), cex.main = 0.95, font.main = 1)
    for (k in seq_along(DUR)) { z <- cu[d == DUR[k]]; lines(z$t, 100 * z$r, col = col[k], lty = lt[k], lwd = 2.2) }
    legend("topleft", bty = "n", cex = 0.8, legend = paste(DUR, "min stilstand"), col = col, lty = lt, lwd = 2.2) }
  mtext(sprintf("%s | temperatuur x duur (lineair), model 3", lab), outer = TRUE, cex = 0.75); par(op); dev.off() }



if ("delirium" %in% names(d0)) d0[, delier := fifelse(year >= 2022L, suppressWarnings(as.integer(as.character(delirium))), NA_integer_)]
OUTD <- c(operm = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", comp_major = "Major complicatie",
          renal = "Nierfalen", stroke_any = "Beroerte (elk)", stroke_def = "Beroerte met restverschijnselen", vent24 = "Beademing >24 uur",
          rethor = "Bloeding/tamponade", gi = "GI-complicatie", delier = "Delier (vanaf 2022)")
OUTD <- OUTD[names(OUTD) %in% names(d0)]; OUTA <- OUTD
DGR <- seq(5, 120, by = 5); REF <- 20; MIN_EVD <- 10
TCAT <- c("<=20", "20.1-25", "25.1-30")
pauze <- function() if (interactive()) invisible(readline("Druk op Enter voor het volgende deel: "))
f2 <- function(z, ok) paste(ifelse(ok, sprintf("%6.2f", z), "     -"), collapse = "")
supd <- function(d, y) vapply(DGR, function(g) { w <- abs(d - g) <= 5; n <- sum(w); e <- sum(y[w] == 1); n >= MIN_SUP && e >= MIN_EV && (n - e) >= MIN_EV }, logical(1))
# A: duration spline, OR versus REF min
durcurve <- function(v, x, cov) {
  kn <- as.numeric(quantile(x$cadur, c(.10, .50, .90))); B <- rcs_basis(x$cadur - 30, kn - 30, "dd"); sn <- colnames(B); x <- cbind(x, B)
  m0 <- fitm(paste(v, "~", rhs(cov)), x, TRUE); ml <- fitm(paste(v, "~", rhs("dd1", cov)), x, TRUE); ms <- fitm(paste(v, "~", rhs(sn, cov)), x, TRUE)
  lin <- wz(ml, "dd1", 10); b <- cf(ms); V <- vc(ms)
  D <- rcs_basis(DGR - 30, kn - 30, "dd") - matrix(rcs_basis(REF - 30, kn - 30, "dd"), length(DGR), 2, byrow = TRUE)
  e <- as.numeric(D %*% b[sn]); se <- sqrt(pmax(rowSums((D %*% V[sn, sn]) * D), 0)); sup <- supd(x$cadur, x[[v]])
  lo <- exp(e - 1.96 * se); k <- which(DGR > REF & sup & lo > 1)
  list(n = nev(x, v), lin = lin, p_all = lrp(m0, ms), p_nl = lrp(ml, ms), knots = paste(round(kn), collapse = "/"), vanaf = if (length(k)) DGR[k[1]] else NA,
       cur = data.table(t = DGR, or = exp(e), lo = lo, hi = exp(e + 1.96 * se), sup = sup)) }
groups <- function(v, x, cov, br, lab) { x <- copy(x); x[, dg := cut(cadur, br, lab)]
  ct <- x[, .(n = .N, ev = sum(get(v) == 1)), keyby = dg]
  m <- fitm(paste(v, "~", rhs("dg", cov)), x, TRUE)
  sapply(seq_along(lab), function(i) { q <- ct[dg == lab[i]]; cnt <- if (nrow(q)) sprintf("%d/%d (%.1f%%)", q$ev, q$n, 100 * q$ev / q$n) else "0/0"
    if (i == 1) return(sprintf("%s: %s ref", lab[i], cnt)); t <- paste0("dg", lab[i])
    if (!t %in% names(cf(m))) return(sprintf("%s: %s -", lab[i], cnt)); z <- wz(m, t); sprintf("%s: %s OR %s p %s", lab[i], cnt, z$txt, fp(z$p)) }) }
gtxt <- function(g, ind) if (is.null(g)) "mislukt" else { h <- ceiling(length(g) / 2); paste0(paste(g[1:h], collapse = " | "), "\n", ind, paste(g[(h + 1):length(g)], collapse = " | ")) }
CUR <- list(); CAT <- list()
cat(sprintf("ARTIKEL 3a - DUUR CIRCULATIESTILSTAND EN COMPLICATIES, ALGEMEEN EN PER TEMPERATUUR - %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
cat("Alleen patienten MET circulatiestilstand en bekende duur; complete case. Correctie: leeftijd, geslacht, EuroSCORE II, redo + random intercept ziekenhuis (+ nadirtemperatuur als niet gestratificeerd).\n")
cat(sprintf("OR versus %d min; '-' = niet ondersteund (< %d pt of < %d events/non-events binnen +-5 min). 'Vanaf' = eerste duur > %d min waarbij de ondergrens van het 95%%-BI > 1.\n", REF, MIN_SUP, MIN_EV, REF))
for (PP in PERIODS) { per <- sprintf("%d-%d", PP$p0, P1); log_msg(per)
  xa <- d0[year >= PP$p0 & year <= P1 & arrest %in% 1L]
  x <- xa[complete.cases(xa[, c(COV3, "centrum", "temp_min"), with = FALSE]) & !is.na(cadur)]; x[, centrum := droplevels(centrum)]
  x[, tc := factor(fcase(temp_min <= 20, "<=20", temp_min <= 25, "20.1-25", temp_min <= 30, "25.1-30", default = NA_character_), TCAT)]
  cat(sprintf("\n==== DEEL A + B. ALLE TEMPERATUREN, %s (%d patienten; duur mediaan %.0f min, IQR %.0f-%.0f, P10-P90 %.0f-%.0f) ====\n", per, nrow(x),
              median(x$cadur), quantile(x$cadur, .25), quantile(x$cadur, .75), quantile(x$cadur, .10), quantile(x$cadur, .90)))
  cat(sprintf("%-10s %s\n", "Duur (min):", paste(sprintf("%6.0f", DGR), collapse = "")))
  for (v in names(OUTD)) { xv <- odat(x, v); CTX <- paste(per, "A", v)
    if (sum(xv[[v]] == 1) < MIN_EVD) { cat(sprintf("%s: < %d events\n", OUTD[[v]], MIN_EVD)); next }
    r <- safe(durcurve(v, xv, c("Tc", COV3)), "duur spline"); if (is.null(r)) { cat(sprintf("%s: mislukt\n", OUTD[[v]])); next }
    CUR[[length(CUR) + 1]] <- cbind(periode = per, uitkomst = OUTD[[v]], temp = "Alle", r$cur)
    cat(sprintf("%s (%s) | OR per 10 min %s p %s | knopen %s | spline p %s, niet-lin. p %s | vanaf %s\n", OUTD[[v]], r$n, r$lin$txt, fp(r$lin$p),
                r$knots, fp(r$p_all), fp(r$p_nl), if (is.na(r$vanaf)) "geen" else paste(r$vanaf, "min")))
    k <- r$cur; cat(sprintf("%-10s %s\n%-10s %s\n%-10s %s\n", "  OR", f2(k$or, k$sup), "  onder", f2(k$lo, k$sup), "  boven", f2(k$hi, k$sup)))
    g <- safe(groups(v, xv, c("Tc", COV3), c(0, 20, 30, 40, 50, 60, Inf), c("<=20", "21-30", "31-40", "41-50", "51-60", ">60")), "groepen")
    cat(sprintf("  groepen: %s\n", gtxt(g, "           "))) }
  pauze()
  cat(sprintf("\n==== DEEL C + D. PER TEMPERATUUR, %s ====\n", per))
  cat(sprintf("Patienten per categorie: %s\n", paste(sprintf("%s C: %d (duur mediaan %.0f min)", TCAT, x[, .N, keyby = tc][match(TCAT, tc)]$N,
              sapply(TCAT, function(k) median(x[tc == k]$cadur))), collapse = " | ")))
  for (v in names(OUTD)) { xv <- odat(x, v); if (sum(xv[[v]] == 1) < MIN_EVD) next; CTX <- paste(per, "C", v)
    xi <- xv[!is.na(tc)]; kn <- as.numeric(quantile(xi$cadur, c(.10, .50, .90))); xi <- cbind(xi, rcs_basis(xi$cadur - 30, kn - 30, "dd"))
    pint <- safe({ m1 <- fitm(paste(v, "~", rhs("dd1", "dd2", "tc", COV3)), xi, TRUE); m2 <- fitm(paste(v, "~", rhs("(dd1 + dd2) * tc", COV3)), xi, TRUE); lrp(m1, m2) }, "interactie")
    dl <- safe({ m <- fitm(paste(v, "~", rhs("Tc * D10", COV3)), xv, TRUE); b <- cf(m); V <- vc(m)
      paste(sapply(c(18, 20, 22, 24, 26, 28), function(tt) { w <- c(D10 = 1, `Tc:D10` = tt - 24); e <- sum(w * b[names(w)]); se <- sqrt(as.numeric(t(w) %*% V[names(w), names(w)] %*% w))
        sprintf("%d C %s", tt, fo(e, se)) }), collapse = " | ") }, "D")
    cat(sprintf("%s | interactie duur x temperatuurcategorie p %s\n  D. OR per 10 min langer bij: %s\n", OUTD[[v]], if (is.null(pint)) "-" else fp(pint), if (is.null(dl)) "mislukt" else dl))
    for (k in TCAT) { xk <- xv[tc == k]; xk[, centrum := droplevels(centrum)]; CTX <- paste(per, "C", v, k)
      if (sum(xk[[v]] == 1) < MIN_EVD) { cat(sprintf("  %s C (%d pt, %d events): < %d events, niet geanalyseerd\n", k, nrow(xk), sum(xk[[v]] == 1), MIN_EVD)); next }
      r <- safe(durcurve(v, xk, COV3), "spline per categorie"); g <- safe(groups(v, xk, COV3, c(0, 30, 45, 60, Inf), c("<=30", "31-45", "46-60", ">60")), "groepen per categorie")
      if (!is.null(r)) CUR[[length(CUR) + 1]] <- cbind(periode = per, uitkomst = OUTD[[v]], temp = k, r$cur)
      cat(sprintf("  %s C (%s): %s\n     groepen: %s\n", k, if (is.null(r)) paste(nrow(xk), "pt") else r$n,
          if (is.null(r)) "spline mislukt" else sprintf("lineair OR per 10 min %s p %s | spline p %s, niet-lineair p %s | vanaf %s", r$lin$txt, fp(r$lin$p), fp(r$p_all), fp(r$p_nl),
                                                       if (is.na(r$vanaf)) "geen" else paste(r$vanaf, "min")), gtxt(g, "              ")))
      if (!is.null(r)) { q <- r$cur[t %in% c(30, 45, 60, 75, 90)]; cat(sprintf("     OR vs %d min bij 30/45/60/75/90 min: %s\n", REF,
        paste(ifelse(q$sup, sprintf("%.2f (%.2f-%.2f)", q$or, q$lo, q$hi), "-"), collapse = " | "))) } } }
  pauze() }
C <- rbindlist(CUR); write_out(C, SUB, "duur_curven")
PINE <- "#01796F"; MID <- "#3FA37C"; LIGHT <- "#8FD19E"; BAND <- "#CFEBD6"
if (requireNamespace("ggplot2", quietly = TRUE)) safe({ library(ggplot2); th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "top")
  for (per in unique(C$periode)) { a <- C[periode == per & temp == "Alle" & sup == TRUE]; a[, uitkomst := factor(uitkomst, OUTD)]
    g <- ggplot(a, aes(t, or)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = BAND) + geom_line(colour = PINE, linewidth = 1) + geom_hline(yintercept = 1, linetype = 2) +
      facet_wrap(~ uitkomst, ncol = 3) + scale_y_log10() + labs(x = "Duur circulatiestilstand (min)", y = sprintf("OR versus %d min (95%%-BI), log-schaal", REF),
      title = sprintf("Duur circulatiestilstand en uitkomst, %s (alle temperaturen)", per), caption = "Spline (3 knopen) + nadirtemperatuur, leeftijd, geslacht, EuroSCORE II, redo + random intercept ziekenhuis. Alleen patienten met circulatiestilstand.") + th
    ggsave(file.path(out_dir(SUB), sprintf("figuur_duur_alle_%s.png", per)), g, width = 11, height = 12, dpi = 300, bg = "white")
    b <- C[periode == per & temp != "Alle" & sup == TRUE]; b[, `:=`(uitkomst = factor(uitkomst, OUTD), temp = factor(temp, TCAT))]
    g <- ggplot(b, aes(t, or, colour = temp)) + geom_line(linewidth = 1) + geom_hline(yintercept = 1, linetype = 2) + facet_wrap(~ uitkomst, ncol = 3) + scale_y_log10() +
      scale_colour_manual(values = c("<=20" = PINE, "20.1-25" = MID, "25.1-30" = LIGHT), name = "Nadir (C)") +
      labs(x = "Duur circulatiestilstand (min)", y = sprintf("OR versus %d min, log-schaal", REF), title = sprintf("Duur circulatiestilstand en uitkomst per nadirtemperatuur, %s", per),
           caption = "Spline per temperatuurcategorie (3 knopen) + leeftijd, geslacht, EuroSCORE II, redo + random intercept ziekenhuis. Curve alleen waar ondersteund.") + th
    ggsave(file.path(out_dir(SUB), sprintf("figuur_duur_per_temperatuur_%s.png", per)), g, width = 11, height = 12, dpi = 300, bg = "white") } }, "figuren")
DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek")
cat(sprintf("\nDEEL 1 (duur en complicaties) klaar. Figuren en CSV in: %s\n", normalizePath(out_dir(SUB))))

# =============================================================================
# DEEL 2: DUUR x TEMPERATUUR VOLGENS ANALYSEPLAN (models A, B, C)
# =============================================================================
pauze()
SUB <- "paper3a_duur_x_temperatuur"; DIAG <- list(); log_msg("Deel 2")
if ("delirium" %in% names(d0)) d0[, delier := fifelse(year >= 2022L, suppressWarnings(as.integer(as.character(delirium))), NA_integer_)]
OUTD <- c(operm = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", comp_major = "Major complicatie",
          renal = "Nierfalen", stroke_any = "Beroerte (elk)", stroke_def = "Beroerte met restverschijnselen", vent24 = "Beademing >24 uur",
          rethor = "Bloeding/tamponade", gi = "GI-complicatie", delier = "Delier (vanaf 2022)")
OUTD <- OUTD[names(OUTD) %in% names(d0)]; OUTA <- OUTD
COVD <- c("age10", "female", "logit_es2"); TSN <- c("ts1", "ts2"); MIN_EVD <- 10; MINCAT <- 10
KCAT <- c("<=20", "20.1-25", ">25"); TLOC <- c(18, 20, 22, 24, 26, 28); DLOC <- c(20, 30, 40, 50, 60, 75, 90); DGR <- seq(10, 120, by = 5); REF <- 20
set.seed(CONFIG$seed); LV <- sort(unique(as.character(d0$centrum[!is.na(d0$centrum)]))); CODE <- setNames(sample(LETTERS[seq_along(LV)]), LV)
pauze <- function() if (interactive()) invisible(readline("Druk op Enter voor het volgende deel: "))
fe <- function(cov) c(cov, "centrum")                           # hospital as fixed effect
fit2 <- function(f, x, ri) fitm(f, x, ri)
lin <- function(m, w) { b <- cf(m); V <- vc(m); w <- w[names(w) %in% names(b)]; e <- sum(w * b[names(w)]); se <- sqrt(as.numeric(t(w) %*% V[names(w), names(w)] %*% w)); list(e = e, se = se, txt = fo(e, se), p = 2 * pnorm(-abs(e / se))) }
supd <- function(d, y, g) { w <- abs(d - g) <= 5; n <- sum(w); e <- sum(y[w] == 1); n >= MIN_SUP && e >= MIN_EV && (n - e) >= MIN_EV }
RES <- list(); CURB <- list(); CURC <- list(); VARI <- list()
cat(sprintf("ARTIKEL 3a - DUUR CIRCULATIESTILSTAND x NADIRTEMPERATUUR - %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
cat("Alleen patienten MET circulatiestilstand en bekende duur; complete case. Correctie: leeftijd, geslacht, EuroSCORE II + temperatuur (spline, 3 knopen).\n")
cat("RI = random intercept ziekenhuis (primair); FE = ziekenhuis als vast effect (gevoeligheid). OR per 10 min langere stilstand.\n")
for (PP in PERIODS) { per <- sprintf("%d-%d", PP$p0, P1); log_msg(per)
  xa <- d0[year >= PP$p0 & year <= P1 & arrest %in% 1L]
  x <- xa[complete.cases(xa[, c(COVD, "centrum", "temp_min"), with = FALSE]) & !is.na(cadur)]; x[, centrum := droplevels(centrum)]
  knT <- as.numeric(quantile(x$temp_min, c(.10, .50, .90))); x[, c("ts1", "ts2") := as.data.table(rcs_basis(temp_min - 24, knT - 24, "ts"))]
  knD <- as.numeric(quantile(x$cadur, c(.10, .50, .90))); x[, c("dd1", "dd2") := as.data.table(rcs_basis(cadur - 30, knD - 30, "dd"))]
  x[, `:=`(dur10 = cadur / 10, tk = factor(fcase(temp_min <= 20, "<=20", temp_min <= 25, "20.1-25", default = ">25"), KCAT), code = CODE[as.character(centrum)])]
  P5 <- quantile(x$cadur, .05); P95 <- quantile(x$cadur, .95)
  # ---- 0. variation within hospitals ----
  cat(sprintf("\n==== 0. VARIATIE BINNEN ZIEKENHUIZEN, %s (%d patienten, %d ziekenhuizen) ====\n", per, nrow(x), uniqueN(x$centrum)))
  cat(sprintf("Duur: mediaan %.0f min (IQR %.0f-%.0f; P5-P95 %.0f-%.0f). Temperatuur: knopen %s C. Categorie: %s\n", median(x$cadur), quantile(x$cadur, .25), quantile(x$cadur, .75), P5, P95,
              paste(sprintf("%.1f", knT), collapse = "/"), paste(sprintf("%s C %d", KCAT, as.integer(table(x$tk)[KCAT])), collapse = " | ")))
  vw <- function(z) { tot <- var(x[[z]]); wi <- sum(x[, .(s = sum((get(z) - mean(get(z)))^2)), by = centrum]$s) / (nrow(x) - 1); 100 * wi / tot }
  rw <- cor(x[, temp_min - mean(temp_min), by = centrum]$V1, x[, cadur - mean(cadur), by = centrum]$V1)
  cat(sprintf("Deel van de variantie BINNEN ziekenhuizen: temperatuur %.0f%%, duur %.0f%%. Correlatie temperatuur-duur binnen ziekenhuizen r = %.2f.\n", vw("temp_min"), vw("cadur"), rw))
  hv <- x[, .(n = .N, sdT = sd(temp_min), sdD = sd(cadur), c1 = sum(tk == KCAT[1]), c2 = sum(tk == KCAT[2]), c3 = sum(tk == KCAT[3])), by = code][order(code)]
  hv[, k := (c1 >= MINCAT) + (c2 >= MINCAT) + (c3 >= MINCAT)]; VARI[[per]] <- cbind(periode = per, hv[, .(code, n_cat = fifelse(n < 50, "<50", fifelse(n <= 100, "50-100", ">100")), sdT, sdD, k)])
  cat("Per ziekenhuis (willekeurige code): grootte | SD temperatuur | SD duur | aantal temperatuurcategorieen met >= 10 patienten\n")
  for (i in seq(1, nrow(hv), by = 3)) { j <- i:min(i + 2, nrow(hv)); cat("  ", paste(sprintf("%s | %s pt | SD T %.1f C | SD duur %.0f min | %d cat.", hv$code[j],
    fifelse(hv$n[j] < 50, "<50", fifelse(hv$n[j] <= 100, "50-100", ">100")), hv$sdT[j], hv$sdD[j], hv$k[j]), collapse = "   ||   "), "\n") }
  SUBH <- hv[k >= 2]$code; cat(sprintf("Ziekenhuizen met >= 10 patienten in >= 2 categorieen: %d (%d patienten).\n", length(SUBH), sum(hv[k >= 2]$n)))
  pauze()
  # ---- A + B ----
  cat(sprintf("\n==== MODEL A (duur lineair) EN MODEL B (duur spline, knopen %s min), %s ====\n", paste(round(knD), collapse = "/"), per))
  cat(sprintf("B: lokale OR per 10 min langer rond %s min (alleen binnen P5-P95 = %.0f-%.0f min en ondersteund; '-' = niet getoond)\n", paste(DLOC, collapse = "/"), P5, P95))
  for (v in names(OUTD)) { xv <- odat(x, v); CTX <- paste(per, "AB", v)
    if (sum(xv[[v]] == 1) < MIN_EVD) { cat(sprintf("%s: < %d events\n", OUTD[[v]], MIN_EVD)); next }
    r <- safe({
      A <- lapply(c(TRUE, FALSE), function(ri) { cv <- if (ri) COVD else fe(COVD); m <- fit2(paste(v, "~", rhs("dur10", TSN, cv)), xv, ri); wz(m, "dur10") })
      B <- lapply(c(TRUE, FALSE), function(ri) { cv <- if (ri) COVD else fe(COVD)
        m0 <- fit2(paste(v, "~", rhs(TSN, cv)), xv, ri); ml <- fit2(paste(v, "~", rhs("dd1", TSN, cv)), xv, ri); ms <- fit2(paste(v, "~", rhs("dd1", "dd2", TSN, cv)), xv, ri)
        list(p = lrp(m0, ms), pnl = lrp(ml, ms), m = ms) })
      ms <- B[[1]]$m; bb <- function(d) rcs_basis(d - 30, knD - 30, "dd")[1, ]
      loc <- sapply(DLOC, function(d) { ok <- d >= P5 && d <= P95 && supd(xv$cadur, xv[[v]], d); if (!ok) return("-"); lin(ms, bb(d + 5) - bb(d - 5))$txt })
      cur <- rbindlist(lapply(DGR, function(d) { z <- lin(ms, bb(d) - bb(REF)); data.table(d = d, or = exp(z$e), lo = exp(z$e - 1.96 * z$se), hi = exp(z$e + 1.96 * z$se),
        ok = d >= P5 && d <= P95 && supd(xv$cadur, xv[[v]], d)) }))
      list(A = A, B = B, loc = loc, cur = cur) }, "A/B")
    if (is.null(r)) { cat(sprintf("%s: mislukt\n", OUTD[[v]])); next }
    CURB[[length(CURB) + 1]] <- cbind(periode = per, uitkomst = OUTD[[v]], r$cur)
    RES[[length(RES) + 1]] <- data.table(periode = per, uitkomst = OUTD[[v]], n = nrow(xv), events = sum(xv[[v]] == 1), A_RI = r$A[[1]]$txt, A_RI_p = r$A[[1]]$p, A_FE = r$A[[2]]$txt, A_FE_p = r$A[[2]]$p,
      B_RI_p = r$B[[1]]$p, B_RI_pnl = r$B[[1]]$pnl, B_FE_p = r$B[[2]]$p, B_FE_pnl = r$B[[2]]$pnl)
    cat(sprintf("%s (%d pt, %d events)\n  A: OR per 10 min RI %s p %s | FE %s p %s\n  B: RI verband p %s, niet-lineair p %s | FE verband p %s, niet-lineair p %s\n     lokaal: %s\n",
      OUTD[[v]], nrow(xv), sum(xv[[v]] == 1), r$A[[1]]$txt, fp(r$A[[1]]$p), r$A[[2]]$txt, fp(r$A[[2]]$p), fp(r$B[[1]]$p), fp(r$B[[1]]$pnl), fp(r$B[[2]]$p), fp(r$B[[2]]$pnl),
      paste(sprintf("%d min %s", DLOC, r$loc), collapse = " | "))) }
  pauze()
  # ---- C ----
  cat(sprintf("\n==== MODEL C: DUUR x TEMPERATUUR, %s ====\n", per))
  cat("Continu: duur (per 10 min) x temperatuur (spline); interactie p (2 df). OR per 10 min langer bij 18/20/22/24/26/28 C.\n")
  cat(sprintf("Categorieen (aanvullend): OR per 10 min binnen <=20 / 20.1-25 / >25 C; interactie p (2 df). Subset = %d ziekenhuizen met >= 10 pt in >= 2 categorieen.\n", length(SUBH)))
  for (v in names(OUTD)) { xv <- odat(x, v); if (sum(xv[[v]] == 1) < MIN_EVD) next; CTX <- paste(per, "C", v)
    cC <- function(z, ri) { cv <- if (ri) COVD else fe(COVD); z <- copy(z); z[, centrum := droplevels(centrum)]
      m1 <- fit2(paste(v, "~", rhs("dur10", TSN, cv)), z, ri); m2 <- fit2(paste(v, "~", rhs("dur10 * (ts1 + ts2)", cv)), z, ri)
      sl <- lapply(TLOC, function(tt) { bt <- rcs_basis(tt - 24, knT - 24, "ts")[1, ]; lin(m2, c(dur10 = 1, `dur10:ts1` = bt[["ts1"]], `dur10:ts2` = bt[["ts2"]])) })
      list(p = lrp(m1, m2), sl = sl, m = m2) }
    cK <- function(z, ri) { cv <- if (ri) COVD else fe(COVD); z <- copy(z); z[, centrum := droplevels(centrum)]
      m1 <- fit2(paste(v, "~", rhs("dur10", "tk", TSN, cv)), z, ri); m2 <- fit2(paste(v, "~", rhs("dur10 * tk", TSN, cv)), z, ri)
      sl <- lapply(KCAT, function(k) { w <- c(dur10 = 1); if (k != KCAT[1]) w[paste0("dur10:tk", k)] <- 1; lin(m2, w) })
      ct <- sapply(KCAT, function(k) sprintf("%d/%d", sum(z[tk == k][[v]] == 1), sum(z$tk == k)))
      list(p = lrp(m1, m2), sl = sl, ct = ct) }
    r <- safe(list(cri = cC(xv, TRUE), cfe = cC(xv, FALSE), kri = cK(xv, TRUE), kfe = cK(xv, FALSE)), "C")
    rs <- if (length(SUBH) >= 3) safe({ xs <- xv[code %in% SUBH]; list(c = cC(xs, TRUE), k = cK(xs, TRUE), n = nrow(xs), e = sum(xs[[v]] == 1)) }, "C subset") else NULL
    if (is.null(r)) { cat(sprintf("%s: mislukt\n", OUTD[[v]])); next }
    m2 <- r$cri$m; TG <- seq(18, 30, by = 0.5)
    CURC[[length(CURC) + 1]] <- rbindlist(lapply(TG, function(tt) { bt <- rcs_basis(tt - 24, knT - 24, "ts")[1, ]; z <- lin(m2, c(dur10 = 1, `dur10:ts1` = bt[["ts1"]], `dur10:ts2` = bt[["ts2"]]))
      data.table(periode = per, uitkomst = OUTD[[v]], t = tt, or = exp(z$e), lo = exp(z$e - 1.96 * z$se), hi = exp(z$e + 1.96 * z$se), ok = sum(abs(xv$temp_min - tt) <= 1) >= MIN_SUP) }))
    RES[[length(RES)]] <- cbind(RES[[length(RES)]], C_RI_pint = r$cri$p, C_FE_pint = r$cfe$p, K_RI_pint = r$kri$p, K_FE_pint = r$kfe$p)
    st <- function(L) paste(sprintf("%d C %s", TLOC, sapply(L, `[[`, "txt")), collapse = " | ")
    sk <- function(K) paste(sprintf("%s C (%s) %s", KCAT, K$ct, sapply(K$sl, `[[`, "txt")), collapse = " | ")
    cat(sprintf("%s (%d pt, %d events)\n  Continu RI: interactie p %s | %s\n  Continu FE: interactie p %s | %s\n  Categorie RI: interactie p %s | %s\n  Categorie FE: interactie p %s | %s\n",
      OUTD[[v]], nrow(xv), sum(xv[[v]] == 1), fp(r$cri$p), st(r$cri$sl), fp(r$cfe$p), st(r$cfe$sl), fp(r$kri$p), sk(r$kri), fp(r$kfe$p), sk(r$kfe)))
    if (!is.null(rs)) cat(sprintf("  Subset (%d pt, %d events), RI:\n    continu: interactie p %s | %s\n    categorie: interactie p %s | %s\n", rs$n, rs$e, fp(rs$c$p), st(rs$c$sl), fp(rs$k$p), sk(rs$k))) }
  pauze() }
R <- rbindlist(RES, fill = TRUE); write_out(R, SUB, "samenvatting"); write_out(rbindlist(CURB), SUB, "model_B_curven"); write_out(rbindlist(CURC), SUB, "model_C_helling_per_temperatuur")
write_out(rbindlist(VARI), SUB, "variatie_per_ziekenhuis")
PINE <- "#01796F"; BAND <- "#CFEBD6"
if (requireNamespace("ggplot2", quietly = TRUE)) safe({ library(ggplot2); th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
  CB <- rbindlist(CURB); CC <- rbindlist(CURC)
  for (per in unique(CB$periode)) {
    a <- CB[periode == per & ok == TRUE]; a[, uitkomst := factor(uitkomst, OUTD)]
    g <- ggplot(a, aes(d, or)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = BAND) + geom_line(colour = PINE, linewidth = 1) + geom_hline(yintercept = 1, linetype = 2) +
      facet_wrap(~ uitkomst, ncol = 3) + scale_y_log10() + labs(x = "Duur circulatiestilstand (min)", y = sprintf("OR versus %d min (95%%-BI), log-schaal", REF),
      title = sprintf("Model B: duur circulatiestilstand (spline) en uitkomst, %s", per),
      caption = "Spline (3 knopen) + temperatuur (spline), leeftijd, geslacht, EuroSCORE II + random intercept ziekenhuis. Alleen P5-P95 van de duur en ondersteunde waarden.\nAlleen patienten met circulatiestilstand.") + th
    ggsave(file.path(out_dir(SUB), sprintf("figuur_model_B_%s.png", per)), g, width = 11, height = 12, dpi = 300, bg = "white")
    b <- CC[periode == per & ok == TRUE]; b[, uitkomst := factor(uitkomst, OUTD)]
    g <- ggplot(b, aes(t, or)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = BAND) + geom_line(colour = PINE, linewidth = 1) + geom_hline(yintercept = 1, linetype = 2) +
      facet_wrap(~ uitkomst, ncol = 3) + scale_y_log10() + labs(x = "Nadirtemperatuur (\u00b0C)", y = "OR per 10 min langere stilstand (95%-BI), log-schaal",
      title = sprintf("Model C: effect van 10 min langere stilstand per nadirtemperatuur, %s", per),
      caption = "Duur (lineair) x temperatuur (spline) + leeftijd, geslacht, EuroSCORE II + random intercept ziekenhuis. Vlakke lijn = duur heeft bij elke temperatuur hetzelfde effect.\nAlleen patienten met circulatiestilstand.") + th
    ggsave(file.path(out_dir(SUB), sprintf("figuur_model_C_%s.png", per)), g, width = 11, height = 12, dpi = 300, bg = "white") } }, "figuren")
DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek")
cat(sprintf("\nDIAGNOSTIEK: %s\nKLAAR. Figuren en CSV in: %s\n", if (nrow(DG)) paste(DG[, .N, by = Type][, sprintf("%s %d", Type, N)], collapse = " | ") else "geen meldingen", normalizePath(out_dir(SUB))))
