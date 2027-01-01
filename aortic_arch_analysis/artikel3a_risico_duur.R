# =============================================================================
# artikel3a_risico_duur.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, non-acute, 01-01-2027
# Standardised ABSOLUTE risk (%) versus duration of circulatory arrest, per outcome. Patients WITH circulatory arrest and known duration;
# 2018-2024 and 2013-2024; complete case. Model (as model B of the analysis plan): duration restricted cubic spline (3 knots, 10/50/90th
# percentile) + temperature spline (3 knots) + age, sex, EuroSCORE II + random intercept per hospital; risk for an average hospital,
# averaged over the patients' own covariates. 95% band = 2.5-97.5 percentiles of 1000 draws of the fixed effects. Shown only within
# the 5th-95th percentile of duration and where supported (>= 20 patients, >= 3 events and non-events within +-5 min). No threshold is estimated.
# Deel 2: explicit likelihood-ratio test main effects vs duration x temperature interaction (temperature spline and linear; RI, FE, subset).
# Output (aggregated only): CSV + figures in results/complete_case/paper3a_risico_duur/. Run: source(file.choose()); Enter between periods.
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
SUB <- "paper3a_risico_duur"; set.seed(CONFIG$seed); NDRAW <- 1000; MIN_SUP <- 20; MIN_EV <- 3; HERC_MIN <- 5; BREEDTE <- 140
log_msg("Start artikel3a_risico_duur")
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
cat(sprintf("\nDIAGNOSTIEK: %s\nKLAAR. Figuur en CSV in: %s\n", if (nrow(DG2)) paste(DG2[, .N, by = Type][, sprintf("%s %d", Type, N)], collapse = " | ") else "geen meldingen", normalizePath(out_dir(SUB))))
