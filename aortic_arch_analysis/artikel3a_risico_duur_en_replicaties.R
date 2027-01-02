# =============================================================================
# artikel3a_risico_duur_en_replicaties.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, 01-01-2027
# DEEL 1 (non-acute, with circulatory arrest):
# Standardised ABSOLUTE risk (%) versus duration of circulatory arrest, per outcome. Patients WITH circulatory arrest and known duration;
# 2018-2024 and 2013-2024; complete case. Model (as model B of the analysis plan): duration restricted cubic spline (3 knots, 10/50/90th
# percentile) + temperature spline (3 knots) + age, sex, EuroSCORE II + random intercept per hospital; risk for an average hospital,
# averaged over the patients' own covariates. 95% band = 2.5-97.5 percentiles of 1000 draws of the fixed effects. Shown only within
# the 5th-95th percentile of duration and where supported (>= 20 patients, >= 3 events and non-events within +-5 min). No threshold is estimated.
# Also: explicit likelihood-ratio test main effects vs duration x temperature interaction (temperature spline and linear; RI, FE, subset).
# Output deel 1: results/complete_case/paper3a_risico_duur/.
# DEEL 2:
# Replication of the analysis METHODS of four published temperature studies in the NHR data. No synthetic data.
# Choices of the author: adjustment ONLY with our primary set (age, sex, EuroSCORE II (logit), redo) + hospital (random intercept, or
# hospital as cluster in GEE); patients WITH circulatory arrest only (arrest 'no' with duration > 5 min counted as 'yes');
# non-acute and acute analysed separately; 2018-2024 and 2013-2024; complete case. No hemiarch/total-arch distinction (not available).
# Study 1 (STS hemiarch, GEE): interaction arrest time x temperature (unadjusted, Wald); GEE logistic (independence, cluster = hospital)
#   with temperature restricted cubic spline (4 knots) unadjusted and adjusted; outcomes operative mortality, 'hemiarch composite'
#   (death, stroke, renal failure, GI), STS-like major morbidity (renal failure, ventilation > 24 h, re-intervention bleeding, stroke,
#   + deep sternal wound infection / pacemaker if present), neurological (stroke with residual deficit).
# Study 2 (multicentre total arch): adjusted spline (4 knots, random intercept) for in-hospital mortality, stroke, paraplegia (if present)
#   and a composite (death, stroke, renal failure, paraplegia if present); lowest-risk temperature; subgroups: unilateral vs bilateral
#   antegrade cerebral perfusion, dissection vs no dissection, cannulation site (if present).
# Study 3 (single-centre, 4 groups <=20 / 20.1-24 / 24.1-28 / >28 C): baseline and outcomes per group (chi-square/Fisher, ANOVA/Kruskal-
#   Wallis, pairwise Bonferroni: a = vs <=20, b = vs 20.1-24, c = vs 24.1-28); logistic operative mortality (per 1 C, >20 vs <=20, 4 groups
#   with p for trend; unadjusted and adjusted); spline; long-term survival (restricted mean survival time to 5 years, Cox) if follow-up present.
# Study 4 (hemiarch, descriptive): outcomes <=20 vs >20 C (chi-square/Fisher, t-test); linear regression of length of stay on temperature.
# Variables that the studies use but that may not exist in the NHR data are looked up by name and skipped when absent.
# Output (aggregated only): resultaten_replicaties.txt + CSV in results/complete_case/paper3a_replicaties/. Run: source(file.choose()); press Enter between parts.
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
SUB <- "paper3a_replicaties"; set.seed(CONFIG$seed); NDRAW <- 1000; MIN_SUP <- 20; MIN_EV <- 3; HERC_MIN <- 5; BREEDTE <- 140
log_msg("Start artikel3a_replicaties")
d0 <- copy(analysis_datasets()[[1]])
if (is.function(getOption("a3p.hook"))) d0 <- getOption("a3p.hook")(d0)   # test option only
need <- c("year", "centrum", "acute", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "temp_min", "circ_arrest_b", "ca_min",
          "age", "female", "logit_es2", "prior_cs", "dzh", "d30", "renal")
miss <- setdiff(need, names(d0)); if (length(miss)) stop("variabele(n) niet in de data: ", paste(miss, collapse = ", "), ". Er is niets geschreven.")
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
d0 <- d0[acute %in% c(0L, 1L)]   # both non-acute and acute; analysed separately below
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



# =============================================================================
# DEEL 1: ABSOLUUT RISICO PER DUUR + CONTROLE INTERACTIE DUUR x TEMPERATUUR (non-acuut)
# =============================================================================
d0_all <- d0; d0 <- d0_all[acute %in% 0L]; SUB <- "paper3a_risico_duur"; DIAG <- list()
if ("delirium" %in% names(d0)) d0[, delier := fifelse(year >= 2022L, suppressWarnings(as.integer(as.character(delirium))), NA_integer_)]
OUTD <- c(operm = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", comp_major = "Major complicatie",
          renal = "Nierfalen", stroke_any = "Beroerte (elk)", stroke_def = "Beroerte met restverschijnselen", vent24 = "Beademing >24 uur",
          rethor = "Bloeding/tamponade", gi = "GI-complicatie", delier = "Delier (vanaf 2022)")
OUTD <- OUTD[names(OUTD) %in% names(d0)]; OUTA <- OUTD
COVD <- c("age10", "female", "logit_es2"); DG <- seq(15, 95, by = 5); MIN_EVD <- 10
pauze <- function() if (interactive()) invisible(readline("Druk op Enter voor het volgende deel: "))
supd <- function(d, y, g) { w <- abs(d - g) <= 5; n <- sum(w); e <- sum(y[w] == 1); n >= MIN_SUP && e >= MIN_EV && (n - e) >= MIN_EV }
f1 <- function(z, ok) paste(ifelse(ok, sprintf("%5.1f", z), "    -"), collapse = "")
ALL <- list()
cat(sprintf("ARTIKEL 3a - GESTANDAARDISEERD RISICO (%%) VERSUS DUUR CIRCULATIESTILSTAND - %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
cat("Alleen patienten MET circulatiestilstand en bekende duur; complete case. Duur (spline) + temperatuur (spline) + leeftijd, geslacht, EuroSCORE II + random intercept.\n")
cat("Risico voor een gemiddeld ziekenhuis; 95%-band uit 1000 trekkingen; alleen P5-P95 van de duur en ondersteund ('-' = niet getoond).\n")
for (PP in PERIODS) { per <- sprintf("%d-%d", PP$p0, P1); log_msg(per)
  xa <- d0[year >= PP$p0 & year <= P1 & arrest %in% 1L]
  x <- xa[complete.cases(xa[, c(COVD, "centrum", "temp_min"), with = FALSE]) & !is.na(cadur)]; x[, centrum := droplevels(centrum)]
  knT <- as.numeric(quantile(x$temp_min, c(.10, .50, .90))); x[, c("ts1", "ts2") := as.data.table(rcs_basis(temp_min - 24, knT - 24, "ts"))]
  knD <- as.numeric(quantile(x$cadur, c(.10, .50, .90))); x[, c("dd1", "dd2") := as.data.table(rcs_basis(cadur - 30, knD - 30, "dd"))]
  P5 <- quantile(x$cadur, .05); P95 <- quantile(x$cadur, .95)
  cat(sprintf("\n==== RISICO (%%) PER DUUR, %s (%d patienten; knopen duur %s min; P5-P95 %.0f-%.0f min) ====\n", per, nrow(x), paste(round(knD), collapse = "/"), P5, P95))
  cat(sprintf("%-10s %s\n", "Duur (min):", paste(sprintf("%5.0f", DG), collapse = "")))
  for (v in names(OUTD)) { xv <- odat(x, v); CTX <- paste(per, v)
    if (sum(xv[[v]] == 1) < MIN_EVD) { cat(sprintf("%s: < %d events\n", OUTD[[v]], MIN_EVD)); next }
    r <- safe({ sn <- c("dd1", "dd2")
      m0 <- fitm(paste(v, "~", rhs("ts1", "ts2", COVD)), xv, TRUE); ml <- fitm(paste(v, "~", rhs("dd1", "ts1", "ts2", COVD)), xv, TRUE)
      ms <- fitm(paste(v, "~", rhs(sn, "ts1", "ts2", COVD)), xv, TRUE)
      b <- cf(ms); V <- vc(ms); X <- Xf(ms); ns <- setdiff(names(b), sn); BF <- rcs_basis(DG - 30, knD - 30, "dd")
      l0 <- as.numeric(X[, ns, drop = FALSE] %*% b[ns]); r <- stdmean(l0, as.numeric(BF %*% b[sn]))
      Bd <- sweep(matrix(rnorm(length(b) * NDRAW), NDRAW) %*% cholish(V), 2, b, "+"); colnames(Bd) <- names(b)
      L0 <- X[, ns, drop = FALSE] %*% t(Bd[, ns, drop = FALSE]); CS <- BF %*% t(Bd[, sn, drop = FALSE])
      R <- vapply(seq_len(NDRAW), function(d) stdmean(L0[, d], CS[, d]), numeric(length(DG)))
      ok <- vapply(DG, function(g) g >= P5 && g <= P95 && supd(xv$cadur, xv[[v]], g), logical(1))
      list(p = lrp(m0, ms), pnl = lrp(ml, ms), cur = data.table(periode = per, uitkomst = OUTD[[v]], duur = DG, risico = 100 * r,
           lo = 100 * apply(R, 1, quantile, .025), hi = 100 * apply(R, 1, quantile, .975), ok = ok, n = nrow(xv), events = sum(xv[[v]] == 1))) }, "risico")
    if (is.null(r)) { cat(sprintf("%s: mislukt\n", OUTD[[v]])); next }
    k <- r$cur; ALL[[length(ALL) + 1]] <- cbind(k, p_verband = r$p, p_nietlin = r$pnl)
    cat(sprintf("%s (%d pt, %d events) | verband p %s, niet-lineair p %s\n", OUTD[[v]], nrow(xv), sum(xv[[v]] == 1), fp(r$p), fp(r$pnl)))
    cat(sprintf("%-10s %s\n%-10s %s\n%-10s %s\n", "  risico", f1(k$risico, k$ok), "  onder", f1(k$lo, k$ok), "  boven", f1(k$hi, k$ok))) }
  pauze() }

# ---- DEEL 2. CONTROLE INTERACTIE DUUR x TEMPERATUUR: expliciete likelihood-ratio-test, spline- en lineaire temperatuur ----------------
# Same patients (complete case per outcome, identical in both models), same covariates (age, sex, EuroSCORE II), same hospital structure.
# Main-effects model: duration (per 10 min) + temperature; interaction model: + duration x temperature. Temperature as spline (3 knots; 2 df)
# or linear (per 1 C, centred at 24 C; 1 df). RI = random intercept; FE = hospital fixed effect; subset = hospitals with >= 10 patients in
# >= 2 of the categories <=20 / 20.1-25 / >25 C (random intercept).
LRR <- list()
lrline <- function(m0, m1) { l0 <- as.numeric(logLik(m0)); l1 <- as.numeric(logLik(m1)); df <- attr(logLik(m1), "df") - attr(logLik(m0), "df"); chi <- max(2 * (l1 - l0), 0)
  list(txt = sprintf("logL %.1f vs %.1f, LR %.2f (%d df) p %s", l0, l1, chi, df, fp(pchisq(chi, df, lower.tail = FALSE))), l0 = l0, l1 = l1, chi = chi, df = df, p = pchisq(chi, df, lower.tail = FALSE)) }
for (PP in PERIODS) { per <- sprintf("%d-%d", PP$p0, P1)
  xa <- d0[year >= PP$p0 & year <= P1 & arrest %in% 1L]
  x <- xa[complete.cases(xa[, c(COVD, "centrum", "temp_min"), with = FALSE]) & !is.na(cadur)]; x[, centrum := droplevels(centrum)]
  knT <- as.numeric(quantile(x$temp_min, c(.10, .50, .90))); x[, c("ts1", "ts2") := as.data.table(rcs_basis(temp_min - 24, knT - 24, "ts"))]
  x[, `:=`(dur10 = cadur / 10, Tl = temp_min - 24, tk = fcase(temp_min <= 20, 1L, temp_min <= 25, 2L, default = 3L))]
  hk <- x[, .(k = sum(tabulate(tk, 3) >= 10)), by = centrum]; SUBH <- as.character(hk[k >= 2]$centrum)
  cat(sprintf("\n==== CONTROLE INTERACTIE DUUR x TEMPERATUUR, %s (%d patienten; subset %d ziekenhuizen) ====\n", per, nrow(x), length(SUBH)))
  cat("Per uitkomst: logL hoofdeffecten vs met interactie, LR-toets. Lineair: OR per 10 min langer bij 18 / 22 / 26 / 28 C (RI).\n")
  for (v in names(OUTD)) { xv <- odat(x, v); if (sum(xv[[v]] == 1) < MIN_EVD) next; CTX <- paste(per, "LR", v)
    r <- safe({
      run <- function(z, ri, form) { z <- copy(z); z[, centrum := droplevels(centrum)]; cv <- if (ri) COVD else c(COVD, "centrum")
        tt <- if (form == "spline") c("ts1", "ts2") else "Tl"; it <- if (form == "spline") "dur10 * (ts1 + ts2)" else "dur10 * Tl"
        m0 <- fitm(paste(v, "~", rhs("dur10", tt, cv)), z, ri); m1 <- fitm(paste(v, "~", rhs(it, cv)), z, ri); c(lrline(m0, m1), list(m = m1, n = nrow(z), e = sum(z[[v]] == 1))) }
      xs <- xv[as.character(centrum) %in% SUBH]
      res <- list(); for (form in c("spline", "lineair")) res[[form]] <- list(RI = run(xv, TRUE, form), FE = run(xv, FALSE, form), SUB = run(xs, TRUE, form))
      res }, "LR")
    if (is.null(r)) { cat(sprintf("%s: mislukt\n", OUTD[[v]])); next }
    m <- r$lineair$RI$m; sl <- paste(sapply(c(18, 22, 26, 28), function(tt) { w <- c(dur10 = 1, `dur10:Tl` = tt - 24); b <- cf(m); V <- vc(m); e <- sum(w * b[names(w)]); se <- sqrt(as.numeric(t(w) %*% V[names(w), names(w)] %*% w)); sprintf("%d C %s", tt, fo(e, se)) }), collapse = " | ")
    cat(sprintf("%s (%d pt, %d events; subset %d pt, %d events)\n", OUTD[[v]], r$spline$RI$n, r$spline$RI$e, r$spline$SUB$n, r$spline$SUB$e))
    for (form in c("spline", "lineair")) { q <- r[[form]]
      cat(sprintf("  %-7s RI: %s\n          FE: %s\n          subset: %s\n", form, q$RI$txt, q$FE$txt, q$SUB$txt))
      for (an in c("RI", "FE", "SUB")) LRR[[length(LRR) + 1]] <- data.table(periode = per, uitkomst = OUTD[[v]], temperatuur = form, analyse = an, n = q[[an]]$n, events = q[[an]]$e,
        logL_hoofd = q[[an]]$l0, logL_interactie = q[[an]]$l1, LR = q[[an]]$chi, df = q[[an]]$df, p = q[[an]]$p) }
    cat(sprintf("  lineair, OR per 10 min: %s\n", sl)) }
  pauze() }
write_out(rbindlist(LRR), SUB, "controle_interactie_LR")
A <- rbindlist(ALL); write_out(A, SUB, "risico_per_duur")
PINE <- "#01796F"; LIGHT <- "#8FD19E"
if (requireNamespace("ggplot2", quietly = TRUE)) safe({ library(ggplot2)
  a <- A[ok == TRUE]; a[, `:=`(uitkomst = factor(uitkomst, OUTD), periode = factor(periode, c("2018-2024", "2013-2024")))]
  g <- ggplot(a, aes(duur, risico, colour = periode, fill = periode)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) + geom_line(linewidth = 1) +
    facet_wrap(~ uitkomst, ncol = 3, scales = "free_y") + coord_cartesian(ylim = c(0, NA)) +
    scale_colour_manual(values = c("2018-2024" = PINE, "2013-2024" = LIGHT), name = NULL) + scale_fill_manual(values = c("2018-2024" = PINE, "2013-2024" = LIGHT), name = NULL) +
    labs(x = "Duur circulatiestilstand (min)", y = "Gestandaardiseerd risico (%) met 95%-band", title = "Risico versus duur circulatiestilstand",
         caption = "Duur (spline) + temperatuur (spline), leeftijd, geslacht, EuroSCORE II + random intercept ziekenhuis; gemiddeld ziekenhuis. Alleen P5-P95 en ondersteund.\nAlleen patienten met circulatiestilstand.") +
    theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "top")
  ggsave(file.path(out_dir(SUB), "figuur_risico_per_duur.png"), g, width = 11, height = 13, dpi = 300, bg = "white") }, "figuur")
DG2 <- rbindlist(DIAG); if (nrow(DG2)) write_out(DG2, SUB, "diagnostiek")
cat(sprintf("\nDEEL 1 DIAGNOSTIEK: %s\nDEEL 1 KLAAR. Figuur en CSV in: %s\n", if (nrow(DG2)) paste(DG2[, .N, by = Type][, sprintf("%s %d", Type, N)], collapse = " | ") else "geen meldingen", normalizePath(out_dir(SUB))))

pauze()
# =============================================================================
# DEEL 2: REPLICATIE VAN VIER TEMPERATUURSTUDIES (non-acuut en acuut)
# =============================================================================
d0 <- d0_all; SUB <- "paper3a_replicaties"; DIAG <- list(); log_msg("Deel 2")
suppressMessages(library(survival)); HAS_GEE <- TRUE   # GEE computed in base R (see gee() below)
OUT <- character(0); BREEDTE <- 175
P <- function(...) { for (l in c(...)) { ind <- nchar(l) - nchar(sub("^ +", "", l)); w <- strwrap(l, width = BREEDTE, indent = ind, exdent = ind + 4); if (!length(w)) w <- ""; OUT <<- c(OUT, w); cat(w, sep = "\n") } }
pauze <- function() if (interactive()) invisible(readline("Druk op Enter voor het volgende deel: "))
is1 <- function(x) { if (is.logical(x)) return(x %in% TRUE); z <- suppressWarnings(as.numeric(as.character(x))); !is.na(z) & z == 1 }
nm <- names(d0); find <- function(pat, not = "^$") { z <- grep(pat, nm, ignore.case = TRUE, value = TRUE); z <- z[!grepl(not, z, ignore.case = TRUE)]; if (length(z)) z[1] else NA_character_ }
FV <- c(dswi = find("dswi|mediastinit|sternumwond|diepe_wond|sternal_inf"), pacemaker = find("pacemaker|^pm_imp"), parapl = find("parapleg|paraplegie|dwarslaes"),
        los = find("^los$|^los_d|opnameduur|ligduur|length_of_stay"), readm = find("heropname|readm"), af = find("atriumfib|boezemfib|afib|^af_post"),
        effusion = find("effus|pericardvocht|pleuravocht"), cannul = find("canul|cannul|kanul"), urg = find("^urgentie$"), dissect = find("^seg_ad$"),
        acp = find("^sacp_cat$"), ecc = find("^ecc_min$"), aox = find("^aox_min$"), time_d = find("^time_d$"), status = find("^status$"))
binv <- function(v) { z <- suppressWarnings(as.numeric(as.character(d0[[v]]))); z[z %in% -1] <- NA; fifelse(is.na(z), NA_integer_, as.integer(z == 1)) }
for (k in c("dswi", "pacemaker", "parapl", "readm", "af", "effusion")) if (!is.na(FV[[k]])) d0[, (paste0("x_", k)) := binv(FV[[k]])]
if (!"delier" %in% names(d0) && "delirium" %in% nm) d0[, delier := fifelse(year >= 2022L, suppressWarnings(as.integer(as.character(delirium))), NA_integer_)]
if (!is.na(FV[["los"]])) d0[, x_los := suppressWarnings(as.numeric(as.character(get(FV[["los"]]))))]
has <- function(v) v %in% names(d0)
d0[, hemi_comp := compo(intersect(c("operm", "stroke_any", "renal", "gi"), names(d0)))]
d0[, sts_morb := compo(intersect(c("renal", "vent24", "rethor", "stroke_any", "x_dswi", "x_pacemaker"), names(d0)))]
d0[, tac := compo(intersect(c("dzh", "stroke_any", "renal", "x_parapl"), names(d0)))]
if (has("x_dswi") || has("x_pacemaker")) NULL
d0[, grp4 := factor(fcase(temp_min <= 20, "DH <=20", temp_min <= 24, "LMH 20.1-24", temp_min <= 28, "HMH 24.1-28", temp_min > 28, "MH >28", default = NA_character_),
                    c("DH <=20", "LMH 20.1-24", "HMH 24.1-28", "MH >28"))]
if (!is.na(FV[["urg"]])) d0[, urgent := fifelse(is.na(get(FV[["urg"]])), NA_integer_, as.integer(get(FV[["urg"]]) != 10))]
if (!is.na(FV[["dissect"]])) d0[, dissectie := fifelse(is.na(get(FV[["dissect"]])), NA_integer_, as.integer(is1(get(FV[["dissect"]]))))]
if (!is.na(FV[["acp"]])) d0[, acp_side := fcase(get(FV[["acp"]]) == "Antegrade unilateral", "unilateraal", get(FV[["acp"]]) == "Antegrade bilateral", "bilateraal", default = NA_character_)]
if (!is.na(FV[["time_d"]]) && !is.na(FV[["status"]])) d0[, `:=`(t_years = pmax(as.numeric(get(FV[["time_d"]])), 0.5) / 365.25, st = as.integer(get(FV[["status"]])))]
LAB <- c(operm = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", hemi_comp = "Hemiarch-composiet (dood/beroerte/nierfalen/GI)",
         sts_morb = "STS-achtige major morbiditeit", stroke_def = "Beroerte met restverschijnselen (neurologisch)", stroke_any = "Beroerte (elk)", renal = "Nierfalen",
         vent24 = "Beademing >24 uur", rethor = "Re-interventie bloeding/tamponade", gi = "GI-complicatie", delier = "Delier (vanaf 2022)", x_parapl = "Paraplegie",
         tac = "Totale-boog-composiet (dood/beroerte/nierfalen/paraplegie)", x_readm = "Heropname", x_af = "Atriumfibrilleren", x_effusion = "Pericard-/pleuravocht")
LAB <- LAB[names(LAB) %in% names(d0)]
KN4 <- c(.05, .35, .65, .95); TG <- c(18, 20, 22, 26, 28, 30); MINE <- 10
# GEE with independence working correlation = logistic regression estimates with cluster-robust (sandwich) covariance, clusters = hospitals
# (identical to geepack::geeglm(corstr = "independence"); computed in base R so that no extra package is needed)
gee <- function(f, x) { m <- glm(as.formula(f), binomial, x); X <- model.matrix(m); mu <- fitted(m); y <- m$y
  cl <- x$centrum[as.integer(rownames(model.frame(m)))]; if (length(cl) != nrow(X)) cl <- x$centrum
  B <- solve(crossprod(X * sqrt(mu * (1 - mu)))); U <- rowsum(X * (y - mu), as.character(cl)); V <- B %*% crossprod(U) %*% B
  dimnames(V) <- list(colnames(X), colnames(X)); list(coef = coef(m), V = V) }
wald <- function(m, terms) { b <- m$coef[terms]; V <- m$V[terms, terms, drop = FALSE]; ch <- as.numeric(t(b) %*% solve(V) %*% b); pchisq(ch, length(terms), lower.tail = FALSE) }
# spline of temperature (4 knots), centred at 24 C; type = "gee" (Wald), "ri" (glmer, LR), "glm" (LR)
rcsT <- function(v, x, cov, type) {
  kn <- as.numeric(quantile(x$temp_min, KN4)); B <- rcs_basis(x$temp_min - 24, kn - 24, "ts"); sn <- colnames(B); x <- cbind(x, B)
  f1 <- paste(v, "~", rhs(sn, cov)); sup <- support(x$temp_min, x[[v]], FG)
  if (type == "gee") { m <- gee(f1, x); b <- m$coef; V <- m$V; pall <- wald(m, sn); pnl <- wald(m, sn[-1]) } else {
    ri <- type == "ri"; m0 <- fitm(paste(v, "~", rhs(cov)), x, ri); ml <- fitm(paste(v, "~", rhs(sn[1], cov)), x, ri); m <- fitm(f1, x, ri)
    b <- cf(m); V <- vc(m); pall <- lrp(m0, m); pnl <- lrp(ml, m) }
  BF <- rcs_basis(FG - 24, kn - 24, "ts"); D <- sweep(BF, 2, rcs_basis(0, kn - 24, "ts")[1, ], "-"); e <- as.numeric(D %*% b[sn]); se <- sqrt(pmax(rowSums((D %*% V[sn, sn]) * D), 0))
  low <- if (any(sup)) FG[sup][which.min(e[sup])] else NA
  at <- sapply(TG, function(t) { i <- which.min(abs(FG - t)); if (!sup[i]) sprintf("%d C -", t) else sprintf("%d C %.2f (%.2f-%.2f)", t, exp(e[i]), exp(e[i] - 1.96 * se[i]), exp(e[i] + 1.96 * se[i])) })
  sprintf("verband p %s, niet-lineair p %s | laagste %s C | OR vs 24 C: %s", fp(pall), fp(pnl), if (is.na(low)) "-" else sprintf("%.1f", low), paste(at, collapse = " | ")) }
cnt <- function(x, v) sprintf("%d pt, %d events", nrow(x), sum(x[[v]] == 1))
prep_x <- function(ac, p0) { x <- d0[acute %in% ac & year >= p0 & year <= P1 & arrest %in% 1L]
  x <- x[complete.cases(x[, c(COV3, "centrum", "temp_min"), with = FALSE])]; x[, `:=`(centrum = droplevels(centrum), Tc = temp_min - 24, dur10 = cadur / 10)]; x }
ov <- function(x, v) { z <- x[!is.na(get(v))]; if (v == "d1y") z <- z[year <= D1Y_LAST]; z[, centrum := droplevels(centrum)]; z }
POPS <- list(list(ac = 0L, lab = "NON-ACUUT"), list(ac = 1L, lab = "ACUUT"))
P(sprintf("ARTIKEL 3a - REPLICATIE VAN VIER TEMPERATUURSTUDIES IN DE NHR-DATA - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "Alleen patienten MET circulatiestilstand; correctie alleen leeftijd, geslacht, EuroSCORE II, redo + ziekenhuis; non-acuut en acuut apart; complete case.", "")
for (PO in POPS) for (PP in PERIODS) { per <- sprintf("%d-%d", PP$p0, P1); x <- prep_x(PO$ac, PP$p0); tag <- sprintf("%s, %s (%d patienten met stilstand, %d ziekenhuizen)", PO$lab, per, nrow(x), uniqueN(x$centrum))
  if (nrow(x) < 50) { P(sprintf("==== %s: te weinig patienten ====", tag)); next }
  CTX <- paste(PO$lab, per); log_msg(CTX)
  # ---------------- Study 1 ----------------
  P(sprintf("==== STUDIE 1 (STS hemiarch, GEE), %s ====", tag))
  for (v in intersect(c("operm", "hemi_comp", "sts_morb", "stroke_def"), names(LAB))) { xv <- ov(x, v); if (sum(xv[[v]] == 1) < MINE) { P(sprintf("  %s: < %d events", LAB[[v]], MINE)); next }
    xd <- xv[!is.na(dur10)]
    it <- safe(if (HAS_GEE) { m <- gee(paste(v, "~ Tc * dur10"), xd); z <- m$coef["Tc:dur10"]; s <- sqrt(m$V["Tc:dur10", "Tc:dur10"]); sprintf("ratio van OR %s p %s", fo(z, s), fp(2 * pnorm(-abs(z / s)))) } else "-", "S1 interactie")
    u <- if (HAS_GEE) safe(rcsT(v, xv, character(0), "gee"), "S1 gee ongecorr") else NULL
    a <- if (HAS_GEE) safe(rcsT(v, xv, COV3, "gee"), "S1 gee gecorr") else NULL
    r <- safe(rcsT(v, xv, COV3, "ri"), "S1 RI")
    P(sprintf("  %s (%s)", LAB[[v]], cnt(xv, v)), sprintf("    interactie stilstandduur x temperatuur (ongecorrigeerd, GEE): %s", if (is.null(it)) "mislukt" else it),
      sprintf("    GEE ongecorrigeerd: %s", if (is.null(u)) "-" else u), sprintf("    GEE gecorrigeerd: %s", if (is.null(a)) "-" else a), sprintf("    random intercept gecorrigeerd: %s", if (is.null(r)) "mislukt" else r)) }
  P(""); pauze()
  # ---------------- Study 2 ----------------
  P(sprintf("==== STUDIE 2 (multicentrum totale boog; spline 4 knopen, gecorrigeerd, random intercept), %s ====", tag))
  O2 <- intersect(c("dzh", "stroke_any", "x_parapl", "tac"), names(LAB))
  SG <- list(list(n = "alle patienten", f = function(z) z))
  if (has("acp_side")) SG <- c(SG, list(list(n = "unilaterale ACP", f = function(z) z[acp_side %in% "unilateraal"]), list(n = "bilaterale ACP", f = function(z) z[acp_side %in% "bilateraal"])))
  if (has("dissectie")) SG <- c(SG, list(list(n = "dissectie", f = function(z) z[dissectie %in% 1L]), list(n = "geen dissectie", f = function(z) z[dissectie %in% 0L])))
  if (!is.na(FV[["cannul"]])) for (lv in head(names(sort(table(x[[FV[["cannul"]]]]), decreasing = TRUE)), 3)) SG <- c(SG, list(list(n = paste("canulatie", lv), f = local({ l <- lv; function(z) z[as.character(get(FV[["cannul"]])) == l] }))))
  for (sg in SG) { xs <- sg$f(x); P(sprintf("  Subgroep %s (%d patienten):", sg$n, nrow(xs)))
    for (v in O2) { xv <- ov(xs, v); if (sum(xv[[v]] == 1) < MINE) { P(sprintf("    %s: < %d events", LAB[[v]], MINE)); next }
      r <- safe(rcsT(v, xv, COV3, "ri"), paste("S2", sg$n, v)); P(sprintf("    %s (%s): %s", LAB[[v]], cnt(xv, v), if (is.null(r)) "mislukt" else r)) } }
  P(""); pauze()
  # ---------------- Study 3 ----------------
  P(sprintf("==== STUDIE 3 (4 groepen DH <=20 / LMH 20.1-24 / HMH 24.1-28 / MH >28 C), %s ====", tag))
  G <- levels(x$grp4); x3 <- x[!is.na(grp4)]; P(paste("  n per groep:", paste(sprintf("%s %d", G, as.integer(table(x3$grp4))), collapse = " | ")))
  pw <- function(fun) { L <- character(length(G)); for (j in 2:length(G)) for (i in 1:(j - 1)) { p <- tryCatch(min(1, 6 * fun(G[i], G[j])), error = function(e) NA); if (!is.na(p) && p < .05) L[j] <- paste0(L[j], letters[i]) }; L }
  catv <- function(v, z) { z <- z[!is.na(get(v))]; if (uniqueN(z[[v]] == 1) < 2) return(sprintf("alle %d patienten gelijk (%s)", nrow(z), if (all(z[[v]] == 1)) "ja" else "nee")); tb <- table(z$grp4, z[[v]] == 1); p <- tryCatch(if (min(suppressWarnings(chisq.test(tb))$expected) < 5) fisher.test(tb, simulate.p.value = TRUE, B = 5000)$p.value else chisq.test(tb)$p.value, error = function(e) NA)
    L <- pw(function(a, b) { t2 <- table(droplevels(z[grp4 %in% c(a, b)]$grp4), z[grp4 %in% c(a, b)][[v]] == 1); if (min(suppressWarnings(chisq.test(t2))$expected) < 5) fisher.test(t2)$p.value else chisq.test(t2)$p.value })
    paste0(paste(sprintf("%d/%d (%.1f%%)%s", sapply(G, function(g) sum(z[grp4 == g][[v]] == 1)), sapply(G, function(g) nrow(z[grp4 == g])), sapply(G, function(g) 100 * mean(z[grp4 == g][[v]] == 1)), L), collapse = " | "), " | p ", fp(p)) }
  conv <- function(v, z, mean_sd = FALSE) { z <- z[!is.na(get(v))]; p <- if (mean_sd) summary(aov(get(v) ~ grp4, z))[[1]][1, 5] else kruskal.test(get(v) ~ grp4, z)$p.value
    L <- pw(function(a, b) if (mean_sd) t.test(z[grp4 == a][[v]], z[grp4 == b][[v]])$p.value else wilcox.test(z[grp4 == a][[v]], z[grp4 == b][[v]], exact = FALSE)$p.value)
    st <- sapply(G, function(g) { y <- z[grp4 == g][[v]]; if (mean_sd) sprintf("%.1f (%.1f)", mean(y), sd(y)) else sprintf("%.1f [%.1f-%.1f]", median(y), quantile(y, .25), quantile(y, .75)) })
    paste0(paste(paste0(st, L), collapse = " | "), " | p ", fp(p)) }
  x3[, es2 := 100 * plogis(logit_es2)]
  P("  Baseline (a/b/c = Bonferroni-p < .05 versus DH / LMH / HMH):")
  P(sprintf("    Leeftijd, gem (SD): %s", conv("age", x3, TRUE)), sprintf("    Vrouw: %s", catv("female", x3)), sprintf("    EuroSCORE II (%%), mediaan [IQR]: %s", conv("es2", x3)), sprintf("    Redo: %s", catv("redo", x3)))
  for (v in intersect(c("conc", "root_inv", "desc_inv", "hybrid_fet", "urgent", "dissectie"), names(x3))) P(sprintf("    %s: %s", v, catv(v, x3)))
  for (v in intersect(c("cadur", FV[["ecc"]], FV[["aox"]]), names(x3))) if (!is.na(v)) P(sprintf("    %s (min), mediaan [IQR]: %s", v, conv(v, x3)))
  P("  Uitkomsten per groep:")
  for (v in intersect(c("operm", "dzh", "d30", "renal", "stroke_any", "stroke_def", "vent24", "rethor", "gi", "delier", "x_parapl"), names(LAB))) { z <- ov(x3, v); if (nrow(z)) P(sprintf("    %s: %s", LAB[[v]], safe(catv(v, z), "S3 uitkomst"))) }
  if (has("x_los")) P(sprintf("    Opnameduur (dagen), mediaan [IQR]: %s", safe(conv("x_los", x3), "S3 los")))
  z <- ov(x3, "operm"); z[, `:=`(gt20 = as.integer(temp_min > 20), gnum = as.integer(grp4))]
  lg <- function(cov, ri) { out <- c()
    m <- fitm(paste("operm ~", rhs("temp_min", cov)), z, ri); w <- wz(m, "temp_min"); out <- c(out, sprintf("per 1 C warmer %s p %s", w$txt, fp(w$p)))
    m <- fitm(paste("operm ~", rhs("gt20", cov)), z, ri); w <- wz(m, "gt20"); out <- c(out, sprintf(">20 vs <=20 %s p %s", w$txt, fp(w$p)))
    m <- fitm(paste("operm ~", rhs("grp4", cov)), z, ri); out <- c(out, paste(sapply(G[-1], function(g) { w <- wz(m, paste0("grp4", g)); sprintf("%s vs DH %s p %s", g, w$txt, fp(w$p)) }), collapse = " | "))
    m <- fitm(paste("operm ~", rhs("gnum", cov)), z, ri); w <- wz(m, "gnum"); c(out, sprintf("p voor trend %s", fp(w$p))) }
  P("  Logistische regressie operatieve sterfte:")
  u <- safe(lg(character(0), FALSE), "S3 ongecorr"); a <- safe(lg(COV3, TRUE), "S3 gecorr")
  P(sprintf("    ongecorrigeerd: %s", if (is.null(u)) "mislukt" else paste(u, collapse = " || ")), sprintf("    gecorrigeerd (random intercept): %s", if (is.null(a)) "mislukt" else paste(a, collapse = " || ")))
  r <- safe(rcsT("operm", z, COV3, "ri"), "S3 spline"); P(sprintf("    spline (4 knopen, gecorrigeerd): %s", if (is.null(r)) "mislukt" else r))
  if (has("t_years")) { s <- x3[!is.na(t_years) & !is.na(st)]
    if (nrow(s) > 50 && sum(s$st) >= 10) { km <- survfit(Surv(t_years, st) ~ grp4, s); lr <- survdiff(Surv(t_years, st) ~ grp4, s)
      rm <- summary(km, rmean = 5)$table[, "rmean"]; pl <- pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE)
      cx <- safe({ m <- coxph(as.formula(paste("Surv(t_years, st) ~ grp4 +", rhs(COV3), "+ strata(centrum)")), s); ss <- summary(m)$conf.int; co <- summary(m)$coefficients
        paste(sapply(G[-1], function(g) { k <- paste0("grp4", g); sprintf("%s HR %.2f (%.2f-%.2f) p %s", g, ss[k, 1], ss[k, 3], ss[k, 4], fp(co[k, "Pr(>|z|)"])) }), collapse = " | ") }, "S3 cox")
      P(sprintf("  Lange termijn (%d pt, %d overleden; mediane follow-up %.1f jaar): RMST tot 5 jaar %s | log-rank p %s", nrow(s), sum(s$st), median(s$t_years),
                paste(sprintf("%s %.2f j", sub("grp4=", "", names(rm)), rm), collapse = " | "), fp(pl)), sprintf("    Cox gecorrigeerd (strata ziekenhuis), vs DH: %s", if (is.null(cx)) "mislukt" else cx)) } } else P("  Lange termijn: geen follow-up-variabelen gevonden.")
  P(""); pauze()
  # ---------------- Study 4 ----------------
  P(sprintf("==== STUDIE 4 (hemiarch, beschrijvend; <=20 vs >20 C), %s ====", tag))
  x4 <- copy(x); x4[, diep := factor(fifelse(temp_min <= 20, "<=20", ">20"), c("<=20", ">20"))]
  for (v in intersect(c("d30", "d1y", "x_readm", "renal", "x_effusion", "stroke_any", "x_af"), names(LAB))) { zz <- ov(x4, v); if (!nrow(zz)) next
    tb <- table(zz$diep, zz[[v]] == 1); p <- tryCatch(if (min(suppressWarnings(chisq.test(tb))$expected) < 5) fisher.test(tb)$p.value else chisq.test(tb)$p.value, error = function(e) NA)
    P(sprintf("  %s: <=20 %d/%d (%.1f%%) | >20 %d/%d (%.1f%%) | p %s", LAB[[v]], sum(zz[diep == "<=20"][[v]] == 1), nrow(zz[diep == "<=20"]), 100 * mean(zz[diep == "<=20"][[v]] == 1),
              sum(zz[diep == ">20"][[v]] == 1), nrow(zz[diep == ">20"]), 100 * mean(zz[diep == ">20"][[v]] == 1), fp(p))) }
  for (v in intersect(c("cadur", FV[["ecc"]], FV[["aox"]], "x_los"), names(x4))) if (!is.na(v)) { zz <- x4[!is.na(get(v))]
    tt <- tryCatch(t.test(get(v) ~ diep, zz), error = function(e) NULL)
    if (!is.null(tt)) P(sprintf("  %s: gemiddeld <=20 %.1f vs >20 %.1f (t-test p %s)", v, tt$estimate[1], tt$estimate[2], fp(tt$p.value))) }
  if (has("x_los")) { zz <- x4[!is.na(x_los)]
    l1 <- safe({ m <- lm(x_los ~ temp_min, zz); co <- summary(m)$coefficients; sprintf("%.2f dagen per 1 C (p %s)", co["temp_min", 1], fp(co["temp_min", 4])) }, "S4 lm")
    l2 <- safe({ m <- lm(as.formula(paste("x_los ~ temp_min +", rhs(COV3), "+ centrum")), zz); co <- summary(m)$coefficients; sprintf("%.2f dagen per 1 C (p %s)", co["temp_min", 1], fp(co["temp_min", 4])) }, "S4 lm adj")
    P(sprintf("  Lineaire regressie opnameduur op temperatuur: ongecorrigeerd %s | gecorrigeerd (+ ziekenhuis vast) %s", if (is.null(l1)) "-" else l1, if (is.null(l2)) "-" else l2)) } else P("  Opnameduur: niet gevonden.")
  P(""); pauze() }
DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek")
P(sprintf("DIAGNOSTIEK: %s", if (nrow(DG)) paste(DG[, .N, by = Type][, sprintf("%s %d", Type, N)], collapse = " | ") else "geen meldingen"))
writeLines(OUT, file.path(out_dir(SUB), "resultaten_replicaties.txt"))
cat(sprintf("KLAAR. Resultaten in: %s\n", normalizePath(out_dir(SUB))))
