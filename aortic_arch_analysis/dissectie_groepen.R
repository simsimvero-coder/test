# =============================================================================
# dissectie_groepen.R  (standalone; run after run_all.R)
# Chronic dissection (code 30) and infection (code 40) exist only from handbook
# v22.2.0 (operations from 1 July 2022). Before that, chronic dissections could not
# be recorded as such. The handbook defines acute dissection (code 20) as surgery
# within 2 weeks of onset, so an elective operation with code 20 is probably a
# chronic dissection (or the urgency is wrong). This script
#   A. counts codes 30 and 40 per year, and dissection code 20 by urgency per year;
#   B. (v36) compares the dissection-code groups 1-3 and the reference group 6; chronic
#      dissection and infection (4, 5) are excluded from the study and only counted (A).
#      Original list of groups:
#        1 dissection code + emergency/salvage (urgentie 30/40)
#        2 dissection code + urgent (urgentie 20)
#        3 dissection code + elective (urgentie 10)   <- probable chronic dissection
#        4 chronic dissection (code 30; from July 2022)
#        5 infection (code 40; from July 2022)
#        6 elective aneurysm (urgentie 10, aneurysm code, no dissection code): reference
#      and the combined subgroup "probable chronic dissection" (3 + 4);
#   C. paper 1 sensitivity: acute versus non-acute (definition D1) and the year trend
#      in the acute group, with the elective operations with a dissection code
#      (group 3) removed from the acute group.
# Groups 4 and 5 are outside the analysis cohort and come from validated.rds with
# the same surgical selection. Nothing is recoded in the stored data.
# Output: results/<method>/dissection_groups/overzicht_dissectie_groepen.txt
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(survival) })
SUB <- "dissection_groups"
options(width = 250)
log_msg("Start dissectie_groepen")
specs <- load_derived("specs.rds")
safe <- function(expr, what) tryCatch(expr, error = function(e) { log_msg("  skipped (", what, "): ", conditionMessage(e)); NULL })

dv <- readRDS(derived_path("validated.rds"))
s <- dv[included == TRUE & !is.na(jaar) & jaar %in% CONFIG$study_years & ECC %in% c(10, 20, 30) &
        !(aotachir_benadering %in% c(20, 21)) & !(chir_benadering %in% 50)]
if (isTRUE(CONFIG$exclude_no_aortic_approach)) s <- s[!(aotachir_benadering %in% 0)]
if (!isTRUE(CONFIG$keep_unknown_approach)) s <- s[!is.na(aotachir_benadering)]
if ("drop_duplicate" %in% names(s)) s <- s[drop_duplicate == FALSE]
s <- copy(s); if (!"year" %in% names(s)) s[, year := jaar]
s[, centrum := as.character(centrum)]
GL <- c("1 Dissection code, emergency/salvage", "2 Dissection code, urgent", "3 Dissection code, elective",
        "4 Chronic dissection (code 30)", "5 Infection (code 40)", "6 Elective aneurysm (reference)")
s[, dg := fcase(p_infect %in% TRUE, GL[5], p_chronic %in% TRUE, GL[4],
                seg_ad %in% TRUE & urgentie %in% c(30, 40), GL[1], seg_ad %in% TRUE & urgentie %in% 20, GL[2],
                seg_ad %in% TRUE & urgentie %in% 10, GL[3],
                urgentie %in% 10 & seg_aneur10 %in% TRUE, GL[6], default = NA_character_)]

# ---- A. Codes per year ---------------------------------------------------------------------
A1 <- s[, .(operations = .N, chronic_code30 = sum(p_chronic %in% TRUE), infection_code40 = sum(p_infect %in% TRUE),
            dissection20_emergency_salvage = sum(dg == GL[1], na.rm = TRUE), dissection20_urgent = sum(dg == GL[2], na.rm = TRUE),
            dissection20_elective = sum(dg == GL[3], na.rm = TRUE),
            dissection20_urgency_unknown = sum(seg_ad %in% TRUE & is.na(urgentie) & !(p_chronic %in% TRUE) & !(p_infect %in% TRUE))), by = year][order(year)]
write_out(A1, SUB, "A_codes_per_year")

# ---- B. Six groups side by side ---------------------------------------------------------------
med <- function(x) if (all(is.na(x))) NA_character_ else sprintf("%.1f [%.1f-%.1f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
pc  <- function(x) { x <- x[!is.na(x)]; if (!length(x)) NA_character_ else sprintf("%d/%d (%.1f)", sum(x == 1), length(x), 100 * mean(x == 1)) }
km  <- function(d, t) safe({ d <- d[!is.na(time_d) & !is.na(status)]; if (nrow(d) < 10) return(NA_character_)
  f <- survfit(Surv(pmax(time_d, .5) / 365.25, status) ~ 1, d); q <- summary(f, times = t, extend = TRUE)
  if (max(d$time_d) / 365.25 < t) NA_character_ else sprintf("%.1f (%.1f-%.1f)", 100 * q$surv, 100 * q$lower, 100 * q$upper) }, "KM")
s[, `:=`(deep = fifelse(is.na(temp_min), NA_integer_, as.integer(temp_min <= 20)),
         ca_arrest = fifelse(circ_arrest_b %in% 1 & ca_min > 0, ca_min, NA_real_), ecc_pos = fifelse(ecc_min > 0, ecc_min, NA_real_))]
d1y_ok <- function(d) d[year <= CONFIG$d1y_last_year]
row_block <- function(d) list(
  "n" = as.character(nrow(d)), "Years" = paste(range(d$year), collapse = "-"), "Centres" = as.character(uniqueN(d$centrum)),
  "Operations before 2022 / 2022 / after 2022" = sprintf("%d / %d / %d", sum(d$year < 2022), sum(d$year == 2022), sum(d$year > 2022)),
  "Age, median [IQR]" = med(d$age), "Female, n/N (%)" = pc(d$female), "EuroSCORE II, median [IQR]" = med(d$euroscore2),
  "Previous cardiac surgery" = pc(d$prior_cs), "Aortic root involved" = pc(d$root_inv), "Descending aorta involved" = pc(d$desc_inv),
  "FET / hybrid" = pc(d$hybrid_fet), "Concomitant valve surgery" = pc(d$conc_valve), "Concomitant CABG" = pc(d$conc_cabg),
  "Nadir temperature, median [IQR]" = med(d$temp_min), "Deep hypothermia (<=20 C)" = pc(d$deep),
  "Circulatory arrest" = pc(d$circ_arrest_b), "Arrest duration (min), median [IQR]" = med(d$ca_arrest),
  "CPB time (min), median [IQR]" = med(d$ecc_pos), "Cross-clamp time (min), median [IQR]" = med(d$aox_min),
  "In-hospital mortality" = pc(d$dzh), "30-day mortality" = pc(d$d30), "One-year mortality" = pc(d1y_ok(d)$d1y),
  "Stroke with permanent deficit" = pc(d$stroke_def), "Renal failure" = pc(d$renal), "Primary composite" = pc(d$comp_primary),
  "Survival at 1 year, % (95% CI)" = km(d, 1), "Survival at 5 years, % (95% CI)" = km(d, 5))
KEEP <- GL[c(1, 2, 3, 6)]      # v36: chronic dissection and infection are excluded from the study and not analysed
cols <- setNames(lapply(KEEP, function(g) s[dg %in% g]), KEEP)
B <- data.table(variable = names(row_block(cols[[1]])))
for (g in names(cols)) B[, (g) := unlist(lapply(row_block(cols[[g]]), function(z) if (is.null(z) || is.na(z)) "-" else z))]
write_out(B, SUB, "B_six_groups_side_by_side")

# ---- C. Paper 1 sensitivity: remove elective operations with dissection code from the acute group ------
cc <- analysis_datasets()
OUTS <- c(comp_primary = "Primary composite", dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality")
OUTS <- OUTS[names(OUTS) %in% names(cc[[1]])]
end_of <- function(v) if (v == "d1y") CONFIG$d1y_last_year else max(CONFIG$study_years)
row_of <- function(fit, term) {
  if (is.null(fit)) return(data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  tt <- term; p <- fit$pooled[fit$pooled$term == tt]
  if (!nrow(p)) return(data.table(or = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_))
  data.table(or = exp(p$estimate), lower = exp(p$lower), upper = exp(p$upper), p = p$p)
}
sets <- list("Primary (D1)" = function(d) d,
             "Elective operations with dissection code removed" = function(d) d[!(seg_ad %in% TRUE & urgentie %in% 10)])
C <- rbindlist(lapply(names(sets), function(sn) rbindlist(lapply(names(OUTS), function(v) {
  dl0 <- lapply(cc, function(d) sets[[sn]](d[!is.na(get(v)) & year <= end_of(v)]))
  f1 <- build_formula(v, c(COVARS_M1, "acute"), specs); dl <- complete_for(dl0, f1)
  a <- cbind(data.table(set = sn, outcome = v, estimate = "Acute vs non-acute (M1)", n = nrow(dl[[1]]), events = sum(dl[[1]][[v]] == 1)),
             row_of(safe(fit_pooled(f1, dl), paste(sn, v)), "acute"))
  f2 <- build_formula(v, COVARS_M1, specs); dl2 <- complete_for(lapply(dl0, function(d) d[acute == 1]), f2)
  b <- cbind(data.table(set = sn, outcome = v, estimate = "Year trend, acute group (M1)", n = nrow(dl2[[1]]), events = sum(dl2[[1]][[v]] == 1)),
             row_of(safe(fit_pooled(f2, dl2), paste(sn, v, "trend")), "year_c"))
  rbind(a, b) }))))
write_out(C, SUB, "C_paper1_sensitivity")

out <- c(sprintf("Dissection groups, chronic dissection and infection - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "Codes 30 (chronic dissection) and 40 (infection) exist from handbook v22.2.0 (operations from 1 July 2022).", "",
  "==== A. Codes per jaar ====", capture.output(print(A1, row.names = FALSE)), "",
  "==== B. Dissectiecode naar urgentie, met electief aneurysma als referentie; n/N (%) of mediaan [IQR] ====",
  paste0("   G", c(1, 2, 3, 6), " = ", sub("^[0-9+]+ ", "", names(cols))),
  capture.output(print(setnames(copy(B), c("variable", paste0("G", c(1, 2, 3, 6)))), row.names = FALSE)), "",
  "==== C. Artikel 1, gevoeligheid: electieve operaties met dissectiecode uit de acute groep ====",
  capture.output(print(C[, .(estimate, outcome, set, n, events, OR = sprintf("%.3f (%.3f-%.3f)", or, lower, upper), p = signif(p, 3))][order(estimate, outcome)], row.names = FALSE)))
f_out <- file.path(out_dir(SUB), "overzicht_dissectie_groepen.txt")
writeLines(out, f_out); cat(out, sep = "\n")
log_msg("Done. Overview in ", f_out)
