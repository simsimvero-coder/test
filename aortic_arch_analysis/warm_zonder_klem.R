# =============================================================================
# warm_zonder_klem.R  (standalone; run after run_all.R)   Paper 3, descriptive.
# How many patients were operated WITHOUT circulatory arrest, with a nadir
# temperature ABOVE 28 C and with a cross-clamp time of ZERO; in which centres,
# what operation, and with which outcomes?
#   1. Step by step: no arrest -> temperature -> cross-clamp time (0 / >0 / missing).
#   2. The target group next to three comparison groups: who they are.
#   3. Crude outcomes of the same groups, n/N (%).
#   4. The target group per centre (anonymised letter) and per period.
#   5. Check of the registration in the target group.
# Only counts; no model (the group is small). Groups by definition D1, D2 and D3
# are shown as rows in table 2. Output: results/warm_no_clamp/
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table))
SUB <- "warm_no_clamp"; options(width = 230)
log_msg("Start warm_zonder_klem")
d <- copy(analysis_datasets()[[1]])[!is.na(acute)]
d[, `:=`(arrest = as.integer(circ_arrest_b), period = cut(year, c(2012, 2016, 2020, 2024), c("2013-2016", "2017-2020", "2021-2024")))]
d[, temp_cat := fcase(is.na(temp_min), "temperature missing", temp_min > 28, ">28 C", default = "<=28 C")]
d[, clamp_cat := fcase(is.na(aox_min), "clamp time missing", aox_min == 0, "clamp time 0", default = "clamp time >0")]
if (!"centre_lab" %in% names(d)) { cm <- sort(unique(as.character(d$centrum))); d[, centre_lab := LETTERS[match(as.character(centrum), cm)]] }
for (def in names(GROUP_DEFS)) d[, (paste0("grp_", def)) := group_of(d, def)]
OUTS <- c(dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality", stroke_def = "Stroke with deficit",
          renal = "Renal failure", vent24 = "Ventilation >24 h", major_compl = "Major complication", comp_primary = "Primary composite")
OUTS <- OUTS[names(OUTS) %in% names(d)]
end_of <- function(v) if (v == "d1y") CONFIG$d1y_last_year else max(CONFIG$study_years)
med <- function(x) if (all(is.na(x))) "-" else sprintf("%.0f [%.0f-%.0f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pc <- function(x) { x <- x[!is.na(x)]; if (!length(x)) "-" else sprintf("%d/%d (%.1f)", sum(x == 1), length(x), 100 * mean(x == 1)) }
has <- function(v) v %in% names(d)

# ---- 1. step by step ----
S1 <- d[, .N, by = .(arrest = fcase(is.na(arrest), "arrest unknown", arrest == 1, "arrest", default = "no arrest"), temp_cat, clamp_cat)][order(arrest, temp_cat, clamp_cat)]
S1w <- dcast(S1, arrest + temp_cat ~ clamp_cat, value.var = "N", fill = 0)

# ---- 2 and 3. target group and comparison groups ----
GR <- list("TARGET: no arrest, >28 C, clamp 0" = d[arrest == 0 & temp_cat == ">28 C" & clamp_cat == "clamp time 0"],
           "No arrest, >28 C, clamp >0"        = d[arrest == 0 & temp_cat == ">28 C" & clamp_cat == "clamp time >0"],
           "No arrest, <=28 C"                 = d[arrest == 0 & temp_cat == "<=28 C"],
           "No arrest, clamp 0, any temperature (incl. missing)" = d[arrest == 0 & clamp_cat == "clamp time 0"],
           "Arrest (all)"                      = d[arrest == 1])
desc <- function(x) c(n = nrow(x), centres = uniqueN(x$centrum), age = med(x$age), female = pc(x$female), euroscore2 = med(x$euroscore2),
  previous_cardiac_surgery = pc(x$prior_cs), acute_D1 = pc(as.integer(x$grp_D1 == "Acute")), acute_D2 = pc(as.integer(x$grp_D2 == "Acute")),
  acute_D3 = pc(as.integer(x$grp_D3 == "Acute")), elective_D2_D3 = pc(as.integer(x$grp_D3 == "Elective")),
  root = if (has("root_inv")) pc(x$root_inv) else "-", descending = if (has("desc_inv")) pc(x$desc_inv) else "-",
  fet_hybrid = if (has("hybrid_fet")) pc(x$hybrid_fet) else "-", valve = if (has("conc_valve")) pc(x$conc_valve) else "-",
  cabg = if (has("conc_cabg")) pc(x$conc_cabg) else "-", nadir_temp = med(x$temp_min), cpb_min = med(x$ecc_min),
  cpb_time_0_or_missing = sum(is.na(x$ecc_min) | x$ecc_min == 0), clamp_min = med(x$aox_min),
  p_2013_2016 = sum(x$period == "2013-2016"), p_2017_2020 = sum(x$period == "2017-2020"), p_2021_2024 = sum(x$period == "2021-2024"))
S2 <- data.table(variable = names(desc(GR[[1]]))); for (g in names(GR)) S2[, (g) := desc(GR[[g]])]
S3 <- data.table(outcome = unname(OUTS)); for (g in names(GR)) S3[, (g) := vapply(names(OUTS), function(v) pc(GR[[g]][year <= end_of(v)][[v]]), "")]

# ---- 4. target group per centre and period ----
tg <- GR[[1]]
S4 <- merge(d[, .(all_patients = .N, no_arrest = sum(arrest == 0, na.rm = TRUE)), by = centre_lab],
            tg[, .(target = .N, in_hospital_deaths = sum(dzh == 1, na.rm = TRUE), p_2013_2016 = sum(period == "2013-2016"),
                   p_2017_2020 = sum(period == "2017-2020"), p_2021_2024 = sum(period == "2021-2024")), by = centre_lab], by = "centre_lab", all.x = TRUE)
for (v in setdiff(names(S4), "centre_lab")) set(S4, which(is.na(S4[[v]])), v, 0L)
S4 <- S4[order(centre_lab)]

# ---- 5. registration check in the target group ----
S5 <- data.table(check = c("target group", "arrest duration recorded > 0", "CPB time 0 or missing", "CPB time > 0",
                           "urgency emergency or salvage"),
                 n = c(nrow(tg), sum(tg$ca_min > 0, na.rm = TRUE), sum(is.na(tg$ecc_min) | tg$ecc_min == 0), sum(tg$ecc_min > 0, na.rm = TRUE),
                       sum(tg$grp_D2 == "Acute", na.rm = TRUE)))

write_out(S1, SUB, "1_steps"); write_out(S2, SUB, "2_characteristics"); write_out(S3, SUB, "3_outcomes")
write_out(S4, SUB, "4_per_centre"); write_out(S5, SUB, "5_registration_check")
pr <- function(x) capture.output(print(x, nrows = 500, row.names = FALSE))
out <- c(sprintf("Without circulatory arrest, nadir temperature >28 C, cross-clamp time 0 - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "==== 1. Stap voor stap: arrest / temperatuur / klemtijd (aantallen) ====", pr(S1w), "",
  "==== 2. Wie zijn het? Doelgroep naast vergelijkingsgroepen ====", pr(S2), "",
  "==== 3. Ruwe uitkomsten, n/N (%) ====", pr(S3), "",
  "==== 4. Doelgroep per centrum (letter) en periode ====", pr(S4), "",
  "==== 5. Controle van de registratie in de doelgroep ====", pr(S5), "",
  "Let op: kleine aantallen; alleen beschrijvend. Aantallen per centrum niet buiten de beveiligde omgeving brengen zonder toets op herleidbaarheid.")
f_out <- file.path(out_dir(SUB), "overzicht_warm_zonder_klem.txt")
writeLines(out, f_out); cat(out, sep = "\n"); cat("\nKLAAR. Overzicht:", normalizePath(f_out), "\n")
