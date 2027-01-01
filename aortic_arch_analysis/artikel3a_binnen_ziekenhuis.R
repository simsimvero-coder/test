# =============================================================================
# artikel3a_binnen_ziekenhuis.R  (standalone, ONE file; run after run_v36.R)   Paper 3a, non-acute, 01-01-2027
# Is the temperature-outcome association also present WITHIN individual hospitals? Patients with circulatory arrest; 2018-2024 and
# 2013-2024; complete case; same population and covariates as the primary analysis (age, sex, EuroSCORE II, redo).
# A. Pooled within-hospital curve: spline of the deviation from the hospital's own mean nadir (Tw = T - hospital mean), adjusted for the
#    hospital mean (Tm), covariates and random intercept: OR versus the hospital's own mean (Tw = 0).
# B. Random slope per hospital (1 + T | hospital): does the slope differ between hospitals (LR test; SD of slopes), and each hospital's
#    own (shrunken) OR per 5 C warmer with 95% interval.
# C. Observed outcome per hospital in nadir groups <=20 / 20.1-25 / 25.1-30 C (cells with < 10 patients not shown).
# Hospitals are shown ONLY with random letter codes (random order, no names, no ranking); hospital size only in categories.
# Output (aggregated): results/complete_case/paper3a_binnen_ziekenhuis/. Run: source(file.choose()); press Enter between parts.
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
SUB <- "paper3a_binnen_ziekenhuis"; set.seed(CONFIG$seed); NDRAW <- 1000; MIN_SUP <- 20; MIN_EV <- 3; HERC_MIN <- 5; BREEDTE <- 140
log_msg("Start artikel3a_binnen_ziekenhuis")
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



pauze <- function() if (interactive()) invisible(readline("Foto's gemaakt? Druk op Enter voor het volgende deel: "))
OUTB <- c(operm = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", renal = "Nierfalen")
OUTB <- OUTB[names(OUTB) %in% names(d0)]
GW <- seq(-6, 6, by = 0.5); MINC <- 10
set.seed(CONFIG$seed); LV <- sort(unique(as.character(d0$centrum[!is.na(d0$centrum)]))); CODE <- setNames(sample(LETTERS[seq_along(LV)]), LV)
sizecat <- function(n) ifelse(n < 50, "<50", ifelse(n <= 100, "50-100", ">100"))
ALLA <- list(); ALLB <- list(); ALLC <- list()
cat(sprintf("ARTIKEL 3a - TEMPERATUUR EN UITKOMST BINNEN ZIEKENHUIZEN - %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
cat("Ziekenhuizen alleen met willekeurige lettercodes (geen namen, geen rangorde). Correctie: leeftijd, geslacht, EuroSCORE II, redo.\n")
for (PP in PERIODS) { per <- sprintf("%d-%d", PP$p0, P1); CTX <- per; log_msg(per)
  xa <- d0[year >= PP$p0 & year <= P1 & arrest %in% 1L]; x <- xa[complete.cases(xa[, c(COV3, "centrum", "temp_min"), with = FALSE])]; x[, centrum := droplevels(centrum)]
  x[, `:=`(Tm = mean(temp_min), code = CODE[as.character(centrum)]), by = centrum]; x[, `:=`(Tw = temp_min - Tm, Tmc = Tm - 24, Tc = temp_min - 24)]
  # ---- A: pooled within-hospital curve ----
  cat(sprintf("\n==== DEEL A. VERBAND BINNEN ZIEKENHUIZEN, GEPOOLD (%s; %d patienten, %d ziekenhuizen) ====\n", per, nrow(x), uniqueN(x$centrum)))
  cat("OR ten opzichte van de eigen gemiddelde temperatuur van het ziekenhuis (Tw = 0); '-' = te weinig data. Gecorrigeerd voor ziekenhuisgemiddelde + covariaten + random intercept.\n")
  cat(sprintf("%-20s %s\n", "Afwijking (C):", paste(sprintf("%6.1f", GW), collapse = "")))
  for (v in names(OUTB)) { xv <- odat(x, v); if (sum(xv[[v]] == 1) < 10) next; CTX <- paste(per, "A", v)
    r <- safe({ kn <- as.numeric(quantile(xv$Tw, c(.10, .50, .90))); B <- rcs_basis(xv$Tw, kn, "w"); xv <- cbind(xv, B)
      m0 <- fitm(paste(v, "~", rhs("Tmc", COV3)), xv, TRUE); ml <- fitm(paste(v, "~", rhs("w1", "Tmc", COV3)), xv, TRUE); ms <- fitm(paste(v, "~", rhs("w1", "w2", "Tmc", COV3)), xv, TRUE)
      lin <- wz(ml, "w1", 5); b <- cf(ms); V <- vc(ms); D <- rcs_basis(GW, kn, "w") - matrix(rcs_basis(0, kn, "w"), length(GW), 2, byrow = TRUE)
      e <- as.numeric(D %*% b[c("w1", "w2")]); se <- sqrt(pmax(rowSums((D %*% V[c("w1", "w2"), c("w1", "w2")]) * D), 0))
      sup <- vapply(GW, function(g) sum(abs(xv$Tw - g) <= 1) >= MIN_SUP, logical(1))
      list(lin = lin, p_all = lrp(m0, ms), p_nl = lrp(ml, ms), cur = data.table(periode = per, uitkomst = OUTB[[v]], tw = GW, or = exp(e), lo = exp(e - 1.96 * se), hi = exp(e + 1.96 * se), sup = sup)) }, "binnen-spline")
    if (is.null(r)) { cat(sprintf("%s: mislukt\n", OUTB[[v]])); next }; ALLA[[length(ALLA) + 1]] <- r$cur; k <- r$cur
    cat(sprintf("%s (%s) | lineair OR per 5 C warmer dan eigen gemiddelde %s p %s | spline verband p %s, niet-lineair p %s\n", OUTB[[v]], nev(xv, v), r$lin$txt, fp(r$lin$p), fp(r$p_all), fp(r$p_nl)))
    f <- function(z) paste(ifelse(k$sup, sprintf("%6.2f", z), "     -"), collapse = "")
    cat(sprintf("%-20s %s\n%-20s %s\n%-20s %s\n", "  OR", f(k$or), "  onder", f(k$lo), "  boven", f(k$hi))) }
  pauze()
  # ---- B: random slope per hospital ----
  cat(sprintf("\n==== DEEL B. HELLING PER ZIEKENHUIS (random slope; %s) ====\n", per))
  cat("Per ziekenhuis (willekeurige code, alfabetisch): grootte | gemiddelde nadir | % <=20 | % >25 | eigen OR per 5 C warmer (95% interval, 'geshrinkt' naar het gemiddelde).\n")
  for (v in names(OUTB)) { xv <- odat(x, v); if (sum(xv[[v]] == 1) < 10) next; CTX <- paste(per, "B", v)
    r <- safe({ m1 <- fitm(paste(v, "~", rhs("Tc", COV3)), xv, TRUE)
      m2 <- withCallingHandlers(suppressMessages(lme4::glmer(as.formula(paste(v, "~", rhs("Tc", COV3), "+ (1 + Tc | centrum)")), data = xv, family = binomial,
                  control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))), warning = function(w) { diag_add("waarschuwing", conditionMessage(w)); invokeRestart("muffleWarning") })
      pr <- lrp(m1, m2); vcr <- as.data.frame(lme4::VarCorr(m2)); sds <- vcr$sdcor[vcr$var1 == "Tc" & is.na(vcr$var2)]
      re <- lme4::ranef(m2, condVar = TRUE)$centrum; pv <- attr(re, "postVar"); bT <- lme4::fixef(m2)["Tc"]; seT <- sqrt(vc(m2)["Tc", "Tc"])
      cs <- rownames(re); sl <- bT + re[, "Tc"]; ses <- sqrt(pv[2, 2, ] + seT^2)
      hs <- xv[, .(n = .N, Tm = mean(temp_min), p20 = 100 * mean(temp_min <= 20), p25 = 100 * mean(temp_min > 25), ev = sum(get(v) == 1)), by = centrum]
      hs <- hs[match(cs, as.character(centrum))]
      list(pr = pr, sd = sds, sing = lme4::isSingular(m2), fix = wz(m1, "Tc", 5),
           tab = data.table(periode = per, uitkomst = OUTB[[v]], code = CODE[cs], grootte = sizecat(hs$n), Tm = round(hs$Tm * 2) / 2, p20 = hs$p20, p25 = hs$p25,
                            or5 = exp(5 * sl), lo = exp(5 * (sl - 1.96 * ses)), hi = exp(5 * (sl + 1.96 * ses)))[order(code)]) }, "random slope")
    if (is.null(r)) { cat(sprintf("%s: mislukt\n", OUTB[[v]])); next }; ALLB[[length(ALLB) + 1]] <- r$tab
    cat(sprintf("%s (%s) | gepoold OR per 5 C %s p %s | verschil in helling tussen ziekenhuizen: LR p %s (conservatief), SD helling %.3f per C (= factor %.2f in OR per 5 C)%s\n",
                OUTB[[v]], nev(xv, v), r$fix$txt, fp(r$fix$p), fp(r$pr), r$sd, exp(5 * r$sd), if (r$sing) " [singulier: helling verschilt niet aantoonbaar]" else ""))
    if (v == "operm") for (i in seq_len(nrow(r$tab))) with(r$tab[i], cat(sprintf("  %s | %s pt | nadir %.1f | <=20 %.0f%% | >25 %.0f%% | OR per 5 C %.2f (%.2f-%.2f)\n", code, grootte, Tm, p20, p25, or5, lo, hi))) }
  pauze()
  # ---- C: observed per hospital in nadir groups ----
  cat(sprintf("\n==== DEEL C. GEOBSERVEERD PER ZIEKENHUIS, OPERATIEVE STERFTE PER TEMPERATUURGROEP (%s; cellen < %d patienten niet getoond) ====\n", per, MINC))
  xc <- odat(x, "operm"); xc[, grp := fcase(temp_min <= 20, "<=20", temp_min <= 25, "20.1-25", temp_min <= 30, "25.1-30", default = NA_character_)]
  tb <- xc[!is.na(grp), .(n = .N, ev = sum(operm == 1)), by = .(code, grp)]
  ALLC[[length(ALLC) + 1]] <- cbind(periode = per, tb[n >= MINC])
  for (cd in sort(unique(tb$code))) { z <- tb[code == cd]; cel <- sapply(c("<=20", "20.1-25", "25.1-30"), function(g) { q <- z[grp == g]; if (!nrow(q) || q$n < MINC) sprintf("%s: <%d pt", g, MINC) else sprintf("%s: %d/%d (%.1f%%)", g, q$ev, q$n, 100 * q$ev / q$n) })
    cat(sprintf("  %s | %s\n", cd, paste(cel, collapse = " | "))) }
  tp <- xc[!is.na(grp), .(n = .N, ev = sum(operm == 1)), by = grp][order(grp)]
  cat(sprintf("  Alle ziekenhuizen | %s\n", paste(sprintf("%s: %d/%d (%.1f%%)", tp$grp, tp$ev, tp$n, 100 * tp$ev / tp$n), collapse = " | ")))
  pauze() }
A <- rbindlist(ALLA); Bt <- rbindlist(ALLB); Ct <- rbindlist(ALLC)
write_out(A, SUB, "binnen_ziekenhuis_curven"); write_out(Bt, SUB, "helling_per_ziekenhuis"); write_out(Ct, SUB, "sterfte_per_ziekenhuis_groep")
PINE <- "#01796F"; LIGHT <- "#8FD19E"; BAND <- "#CFEBD6"
if (requireNamespace("ggplot2", quietly = TRUE)) safe({ library(ggplot2); th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
  for (per in unique(A$periode)) { a <- A[periode == per & sup == TRUE]; a[, uitkomst := factor(uitkomst, OUTB)]
    g <- ggplot(a, aes(tw, or)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = BAND) + geom_line(colour = PINE, linewidth = 1) + geom_hline(yintercept = 1, linetype = 2) +
      facet_wrap(~ uitkomst, scales = "free_y") + scale_y_log10() + labs(x = "Nadir t.o.v. eigen ziekenhuisgemiddelde (\u00b0C)", y = "OR (95%-BI), log-schaal",
      title = sprintf("Verband binnen ziekenhuizen (gepoold), %s", per), caption = "Spline van de afwijking van het eigen ziekenhuisgemiddelde; gecorrigeerd voor ziekenhuisgemiddelde, leeftijd, geslacht, EuroSCORE II, redo + random intercept.") + th
    ggsave(file.path(out_dir(SUB), paste0("figuur_binnen_ziekenhuis_", per, ".png")), g, width = 10, height = 6.5, dpi = 300, bg = "white")
    b <- Bt[periode == per & uitkomst == OUTB[["operm"]]]
    if (nrow(b)) { g <- ggplot(b, aes(or5, factor(code, rev(sort(unique(code)))))) + geom_vline(xintercept = 1, linetype = 2) + geom_segment(aes(x = lo, xend = hi, yend = factor(code, rev(sort(unique(code))))), colour = PINE) +
        geom_point(colour = PINE, size = 2.5) + scale_x_log10() + labs(x = "OR operatieve sterfte per 5 \u00b0C warmer (95%-interval), log-schaal", y = "Ziekenhuis (willekeurige code)",
        title = sprintf("Helling per ziekenhuis, %s (random slope)", per), caption = "Geshrinkte schattingen (naar het gemiddelde toe); codes willekeurig, alfabetische volgorde.") + th
      ggsave(file.path(out_dir(SUB), paste0("figuur_helling_per_ziekenhuis_", per, ".png")), g, width = 7, height = 6, dpi = 300, bg = "white") }
    cc <- Ct[periode == per]; cc[, `:=`(pct = 100 * ev / n, grp = factor(grp, c("<=20", "20.1-25", "25.1-30")))]
    if (nrow(cc)) { g <- ggplot(cc, aes(grp, pct, group = code)) + geom_line(colour = "grey60") + geom_point(aes(size = n), colour = "grey45", shape = 21, fill = "white") +
        stat_summary(aes(group = 1), fun = mean, geom = "line", colour = PINE, linewidth = 1.3) + scale_size_area(max_size = 5, name = "n") +
        labs(x = "Nadirtemperatuur (\u00b0C)", y = "Operatieve sterfte (%)", title = sprintf("Operatieve sterfte per ziekenhuis en temperatuurgroep, %s", per),
        caption = sprintf("Elke grijze lijn = een ziekenhuis (zonder code); cellen met < %d patienten weggelaten.\nGroene lijn = ongewogen gemiddelde van de ziekenhuizen.", MINC)) + th
      ggsave(file.path(out_dir(SUB), paste0("figuur_sterfte_per_ziekenhuis_", per, ".png")), g, width = 8, height = 5.5, dpi = 300, bg = "white") } } }, "figuren")
DG <- rbindlist(DIAG); if (nrow(DG)) write_out(DG, SUB, "diagnostiek")
cat(sprintf("\nDIAGNOSTIEK: %s\nKLAAR. Figuren en CSV in: %s\n", if (nrow(DG)) paste(DG[, .N, by = Type][, sprintf("%s %d", Type, N)], collapse = " | ") else "geen meldingen", normalizePath(out_dir(SUB))))
