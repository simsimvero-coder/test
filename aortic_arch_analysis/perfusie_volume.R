# =============================================================================
# perfusie_volume.R  (standalone; run after run_all.R)   Papers 2 and 3, descriptive.
# Do low-volume centres use other perfusion strategies than high-volume centres?
# Cohort as in paper 2: isolated arch operations (without concomitant CABG or mitral,
# tricuspid or pulmonary valve surgery), 2018-2024, groups by definition D1, volume
# counted over the same operations in the same group.
#   1. Centres below versus at or above the median mean annual volume.
#   2. Centre-years below versus at or above the breakpoint of the main analysis
#      (read from results/complete_case/volume_isolated_D1/segmented_model.csv, operative
#      mortality; or set DREMPEL_ACUUT / DREMPEL_NIETACUUT before sourcing).
#   3. The same per 10 operations per year more (continuous), adjusted for age, sex,
#      logit EuroSCORE II, previous cardiac surgery and year.
#   4. Four strategies (circulatory arrest yes/no x nadir temperature) by volume.
# P values account for the centres (CR2, Satterthwaite). Descriptive; no adjustment for
# multiple testing. Output: results/complete_case/volume_perfusion/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "volume_perfusion"; options(width = 200)
log_msg("Start perfusie_volume")
P0 <- 2018L; P1 <- max(CONFIG$study_years)
specs <- load_derived("specs.rds")
d0 <- copy(analysis_datasets()[[1]]); cohort <- copy(load_derived("cohort.rds"))
need <- c("conc_cabg", "mklepchir", "tklepchir", "pklepchir")
for (nm in c("d0", "cohort")) { miss <- setdiff(need, names(get(nm)))
  if (length(miss)) stop("perfusie_volume: variable(s) not in the data: ", paste(miss, collapse = ", "), ". Nothing was written.") }
is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
iso <- function(d) !(is1(d$conc_cabg) | is1(d$mklepchir) | is1(d$tklepchir) | is1(d$pklepchir))
d0 <- d0[iso(d0)]; cohort <- cohort[iso(cohort)]
d0[, `:=`(grp = group_of(d0, "D1"), centrum = as.character(centrum))]; cohort[, `:=`(grp = group_of(cohort, "D1"), centrum = as.character(centrum))]
vg <- cohort[!is.na(grp) & year >= P0 & year <= P1, .(vol = .N), by = .(centrum, year, grp)]
cm <- vg[, .(vol_mean = sum(vol) / (P1 - P0 + 1)), by = .(centrum, grp)]
d <- merge(d0[!is.na(grp) & year >= P0 & year <= P1], vg, by = c("centrum", "year", "grp"))
d <- merge(d, cm, by = c("centrum", "grp"))
GR <- group_labels("D1")
d[, `:=`(arrest = as.integer(circ_arrest_b), temp_known = as.integer(!is.na(temp_min)),
         deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)), cold24 = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 24)),
         warm28 = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min > 28)),
         ca_dur = fifelse(circ_arrest_b == 1 & ca_min > 0, as.numeric(ca_min), NA_real_),
         cpb = fifelse(ecc_min > 0, as.numeric(ecc_min), NA_real_), clamp = fifelse(aox_min > 0, as.numeric(aox_min), NA_real_))]
d[, `:=`(ca40 = fifelse(is.na(ca_dur), NA_integer_, as.integer(ca_dur >= 40)), cpb240 = fifelse(is.na(cpb), NA_integer_, as.integer(cpb >= 240)))]
CONT <- c(temp_min = "Nadirtemperatuur (C)", ca_dur = "Duur circulatiestilstand (min)", cpb = "ECC-duur (min)", clamp = "Klemtijd (min)",
          age = "Leeftijd (jaar)", euroscore2 = "EuroSCORE II (%)")
BIN <- c(temp_known = "Temperatuur geregistreerd", deep = "Diepe hypothermie (<=20 C)", cold24 = "Nadir <=24 C", warm28 = "Nadir >28 C", arrest = "Circulatiestilstand",
         ca40 = "Stilstand >=40 min", cpb240 = "ECC >=240 min", hybrid_fet = "FET / hybride", root_inv = "Wortel", desc_inv = "Descendens",
         conc_valve = "Aortaklepchirurgie", prior_cs = "Eerdere hartoperatie")
CONT <- CONT[names(CONT) %in% names(d)]; BIN <- BIN[names(BIN) %in% names(d)]
rhs <- paste(c("year_c", covar_terms(COVARS_M1, specs)), collapse = " + ")
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < .001, "<.001", sprintf("%.3f", p)))
cr2p <- function(m, x, term) tryCatch({ r <- clubSandwich::coef_test(m, vcov = "CR2", cluster = x$centrum, test = "Satterthwaite"); r <- r[r$Coef == term, ]
  tq <- qt(.975, r$df_Satt); c(r$beta, r$beta - tq * r$SE, r$beta + tq * r$SE, r$p_Satt) }, error = function(e) rep(NA_real_, 4))
med <- function(x) if (all(is.na(x))) "-" else sprintf("%.1f [%.1f-%.1f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pct <- function(x) { x <- x[!is.na(x)]; if (!length(x)) "-" else sprintf("%d/%d (%.1f)", sum(x == 1), length(x), 100 * mean(x == 1)) }

compare <- function(x, lowlab, highlab) {            # x has column 'low' (1 = low volume)
  r1 <- rbindlist(lapply(names(CONT), function(v) { xx <- x[!is.na(get(v))]; if (uniqueN(xx$low) < 2) return(NULL)
    a <- cr2p(lm(as.formula(paste(v, "~ low")), xx), xx, "low")
    data.table(Kenmerk = CONT[[v]], Laag = med(xx[low == 1][[v]]), Hoog = med(xx[low == 0][[v]]),
               `Verschil laag-hoog` = if (is.na(a[1])) "-" else sprintf("%+.1f (%+.1f tot %+.1f)", a[1], a[2], a[3]), P = fp(a[4])) }))
  r2 <- rbindlist(lapply(names(BIN), function(v) { xx <- x[!is.na(get(v))]; if (uniqueN(xx$low) < 2 || min(table(factor(xx[[v]], 0:1))) < 5) return(NULL)
    a <- cr2p(glm(as.formula(paste(v, "~ low")), binomial, xx), xx, "low")
    data.table(Kenmerk = BIN[[v]], Laag = pct(xx[low == 1][[v]]), Hoog = pct(xx[low == 0][[v]]),
               `Verschil laag-hoog` = if (is.na(a[1])) "-" else sprintf("OR %.2f (%.2f-%.2f)", exp(a[1]), exp(a[2]), exp(a[3])), P = fp(a[4])) }))
  r <- rbind(r1, r2); setnames(r, c("Laag", "Hoog"), c(lowlab, highlab)); r
}
strategies <- function(x, cut) { x <- x[!is.na(arrest) & !is.na(temp_min)]
  x[, s := fcase(arrest == 1 & temp_min <= cut, sprintf("A Stilstand, <=%d C", cut), arrest == 1, sprintf("B Stilstand, >%d C", cut),
                 temp_min <= cut, sprintf("C Geen stilstand, <=%d C", cut), default = sprintf("D Geen stilstand, >%d C", cut))]
  t <- dcast(x[, .N, by = .(s, low)], s ~ low, value.var = "N", fill = 0); for (k in c("0", "1")) if (!k %in% names(t)) t[, (k) := 0L]
  p <- tryCatch(suppressWarnings(chisq.test(as.matrix(t[, .(`1`, `0`)]))$p.value), error = function(e) NA_real_)
  t[, .(Strategie = s, Laag = sprintf("%d (%.1f)", `1`, 100 * `1` / sum(`1`)), Hoog = sprintf("%d (%.1f)", `0`, 100 * `0` / sum(`0`)), `P (chi2)` = c(fp(p), rep("", .N - 1)))] }

bp_file <- file.path("results", "complete_case", "volume_isolated_D1", "segmented_model.csv")
bp <- if (file.exists(bp_file)) fread(bp_file)[outcome == "opmort" & volume == "Centre-year volume, same group", .(group, breakpoint)] else NULL
manual <- c(Acute = if (exists("DREMPEL_ACUUT")) as.numeric(DREMPEL_ACUUT) else NA, `Non-acute` = if (exists("DREMPEL_NIETACUUT")) as.numeric(DREMPEL_NIETACUUT) else NA)

out <- c(sprintf("PERFUSIE NAAR CENTRUMVOLUME (D1, geisoleerde boogoperaties, %d-%d) - %s", P0, P1, format(Sys.time(), "%Y-%m-%d %H:%M")), "")
pr <- function(x) if (is.null(x) || !nrow(x)) "(geen rijen)" else capture.output(print(x, nrows = 200, row.names = FALSE, class = FALSE))
for (g in GR) {
  x <- d[grp == g]; cen <- unique(x[, .(centrum, vol_mean)]); X1 <- median(cen$vol_mean)
  log_msg(g, ": ", nrow(x), " patients, ", nrow(cen), " centres")
  # ---- 1. centres below / above the median mean annual volume ----
  x[, low := as.integer(vol_mean < X1)]
  lab1 <- c(sprintf("Laag (<%.0f/jr)", X1), sprintf("Hoog (>=%.0f/jr)", X1))
  T1 <- compare(x, lab1[1], lab1[2]); write_out(T1, SUB, paste0("1_median_", gsub("[^A-Za-z]", "", g)))
  n1 <- x[, .(Centra = uniqueN(centrum), Patienten = .N), by = .(Volume = fifelse(low == 1, lab1[1], lab1[2]))]
  out <- c(out, strrep("#", 30), toupper(g), strrep("#", 30), "", sprintf("1. Centra onder en boven het mediane jaarvolume (%.1f)", X1), pr(n1), pr(T1), "")
  S1 <- strategies(copy(x), 24L); S1b <- strategies(copy(x), 28L)
  # ---- 2. centre-years below / above the breakpoint ----
  X2 <- if (!is.na(manual[[g]])) manual[[g]] else if (!is.null(bp) && g %in% bp$group) bp[group == g, breakpoint][1] else NA_real_
  if (!is.na(X2) && uniqueN(x$vol < X2) == 2) { x[, low := as.integer(vol < X2)]
    lab2 <- c(sprintf("Laag (<%.0f/jr)", X2), sprintf("Hoog (>=%.0f/jr)", X2))
    T2 <- compare(x, lab2[1], lab2[2]); write_out(T2, SUB, paste0("2_breakpoint_", gsub("[^A-Za-z]", "", g)))
    n2 <- x[, .(Centra = uniqueN(centrum), `Centrum-jaren` = uniqueN(paste(centrum, year)), Patienten = .N), by = .(Volume = fifelse(low == 1, lab2[1], lab2[2]))]
    out <- c(out, sprintf("2. Centrum-jaren onder en boven het knikpunt (%.0f per jaar)", X2), pr(n2), pr(T2), "")
    S2 <- strategies(copy(x), 24L)
  } else { out <- c(out, "2. Centrum-jaren onder en boven het knikpunt", "(knikpunt niet beschikbaar)", ""); S2 <- NULL }
  # ---- 3. per 10 operations per year more ----
  x[, vol10 := vol / 10]
  T3 <- rbind(rbindlist(lapply(names(CONT)[1:min(4, length(CONT))], function(v) { xx <- x[!is.na(get(v))]; f <- as.formula(paste(v, "~ vol10 +", rhs))
      xx <- xx[complete.cases(xx[, intersect(all.vars(f), names(xx)), with = FALSE])]; if (nrow(xx) < 50) return(NULL)
      a <- cr2p(lm(f, xx), xx, "vol10"); data.table(Kenmerk = CONT[[v]], n = nrow(xx), `Per 10 operaties/jaar meer` = sprintf("%+.1f (%+.1f tot %+.1f)", a[1], a[2], a[3]), P = fp(a[4])) })),
    rbindlist(lapply(setdiff(names(BIN), c("prior_cs", "temp_known")), function(v) { xx <- x[!is.na(get(v))]; f <- as.formula(paste(v, "~ vol10 +", rhs))
      xx <- xx[complete.cases(xx[, intersect(all.vars(f), names(xx)), with = FALSE])]; if (nrow(xx) < 50 || min(table(factor(xx[[v]], 0:1))) < 10) return(NULL)
      a <- cr2p(glm(f, binomial, xx), xx, "vol10"); data.table(Kenmerk = BIN[[v]], n = nrow(xx), `Per 10 operaties/jaar meer` = sprintf("OR %.2f (%.2f-%.2f)", exp(a[1]), exp(a[2]), exp(a[3])), P = fp(a[4])) })))
  write_out(T3, SUB, paste0("3_per10_", gsub("[^A-Za-z]", "", g)))
  out <- c(out, "3. Per 10 operaties per jaar meer (gecorrigeerd voor case mix)", pr(T3), "",
           "4. Vier strategieen, centra onder en boven de mediaan: n (%)", pr(S1), pr(S1b),
           if (!is.null(S2)) c("   Centrum-jaren onder en boven het knikpunt: n (%)", pr(S2)), "")
}
f_out <- file.path(out_dir(SUB), "overzicht_perfusie_volume.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
