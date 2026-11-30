# =============================================================================
# checks_v36.R  (standalone; run after run_all.R)   Data and model checks of v36.
#   1. Follow-up time: negative, zero and missing values (survival analyses set
#      values below 0.5 day to 0.5 day; negative values should not exist).
#   2. Aortic pathology unknown: patients without any recorded pathology code are
#      treated as "no dissection code" in the group definitions; their number per
#      definition and group.
#   3. Collinearity: generalised variance inflation factors (GVIF; Fox & Monette
#      1992) of the primary model M1 (with and without acute presentation) and of
#      the perfusion models of paper 3, per group (definition D1). GVIF^(1/(2 df))
#      is comparable to the square root of a VIF: above about 2.2 (VIF > 5) is
#      a concern, above about 3.2 (VIF > 10) serious. Plus Spearman correlations
#      between the perfusion variables.
# Nothing is changed in the data. Output: results/complete_case/checks_v36/
# =============================================================================
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(splines) })
SUB <- "checks_v36"
options(width = 230)
log_msg("Start checks_v36")
specs <- load_derived("specs.rds")
co <- copy(analysis_datasets()[[1]])

# ---- 1. Follow-up -------------------------------------------------------------------------
F1 <- co[, .(patients = .N, follow_up_missing = sum(is.na(time_d)), negative = sum(time_d < 0, na.rm = TRUE),
             zero = sum(time_d == 0, na.rm = TRUE), between_0_and_half_day = sum(time_d > 0 & time_d < .5, na.rm = TRUE),
             status_missing = sum(is.na(status)))]
write_out(F1, SUB, "1_follow_up_time")

# ---- 2. Pathology unknown -------------------------------------------------------------------
pv <- intersect(c("aorta_asc_path", "aortaboog_path", "aorta_desc_path"), names(co))
P2 <- NULL
if (length(pv)) {
  m <- as.matrix(co[, ..pv]); co[, path_known := rowSums(!is.na(m))]
  P2 <- rbindlist(lapply(names(GROUP_DEFS), function(df) { g <- group_of(co, df); g[is.na(g)] <- "Neither group"
    co[, .(definition = df, patients = .N, no_pathology_code_recorded = sum(path_known == 0),
           some_segment_unknown = sum(path_known > 0 & path_known < length(pv))), by = .(group = g)][order(group)] }))
  write_out(P2, SUB, "2_pathology_unknown")
}

# ---- 3. Collinearity --------------------------------------------------------------------------
gvif <- function(f, d) {
  d <- d[complete.cases(d[, intersect(all.vars(f), names(d)), with = FALSE])]
  X <- model.matrix(f, d); asg <- attr(X, "assign"); labs <- attr(terms(f), "term.labels")
  keep <- which(asg > 0 & apply(X, 2, sd) > 0); X <- X[, keep, drop = FALSE]; asg <- asg[keep]
  R <- cor(X); dR <- det(R)
  rbindlist(lapply(unique(asg), function(j) { i <- which(asg == j)
    g <- det(R[i, i, drop = FALSE]) * det(R[-i, -i, drop = FALSE]) / dR
    data.table(term = sub("ns\\((\\w+),.*", "\\1 (spline)", labs[j]), df = length(i), gvif = g, gvif_scaled = g^(1 / (2 * length(i)))) }))[, n := nrow(d)][]
}
co[, `:=`(tlow2 = -temp_min / 2, arrest = as.integer(circ_arrest_b),
          ca10_all = fcase(circ_arrest_b %in% 0, 0, circ_arrest_b %in% 1 & ca_min > 0, ca_min / 10, default = NA_real_),
          cpb30 = fifelse(ecc_min > 0, ecc_min / 30, NA_real_), aox30 = aox_min / 30)]
m1 <- c("year_c", covar_terms(COVARS_M1, specs))
proc <- intersect(c("root_inv", "desc_inv", "conc_valve", "conc_cabg", "hybrid_fet"), names(co))
MODELS <- list("M1 (primary)" = m1, "M1 + acute" = c(m1, "acute"),
               "Paper 3 strategy: temperature + arrest + arrest duration" = c("tlow2", "arrest", "ca10_all", m1, proc),
               "Paper 3 all five: + CPB + cross-clamp time" = c("tlow2", "arrest", "ca10_all", "cpb30", "aox30", m1, proc))
V <- rbindlist(lapply(list(All = NULL, Acute = 1L, "Non-acute" = 0L), function(g) { d <- if (is.null(g)) co[!is.na(acute)] else co[acute %in% g]
  rbindlist(lapply(names(MODELS), function(mn) { tm <- MODELS[[mn]]; if (!is.null(g)) tm <- setdiff(tm, "acute")
    if (mn == "M1 + acute" && !is.null(g)) return(NULL)
    tm <- tm[vapply(tm, function(x) { v <- all.vars(as.formula(paste("~", x))); all(vapply(v, function(z) uniqueN(d[[z]][!is.na(d[[z]])]) > 1, logical(1))) }, logical(1))]
    r <- tryCatch(gvif(as.formula(paste("~", paste(tm, collapse = " + "))), d), error = function(e) NULL)
    if (is.null(r)) NULL else cbind(model = mn, r) })) }), idcol = "group")
write_out(V, SUB, "3_collinearity_gvif")
cv <- intersect(c("temp_min", "ca_min", "ecc_min", "aox_min", "euroscore2", "age"), names(co))
CM <- round(cor(as.matrix(co[circ_arrest_b %in% 1, ..cv]), use = "pairwise.complete.obs", method = "spearman"), 2)
write_out(data.table(variable = rownames(CM), CM), SUB, "3b_spearman_perfusion_variables")

f3 <- function(x) { x <- copy(x); num <- names(x)[vapply(x, is.double, logical(1))]; if (length(num)) x[, (num) := lapply(.SD, signif, 3), .SDcols = num]; x[] }
out <- c(sprintf("Checks v36 - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "==== 1. Follow-uptijd ====", capture.output(print(F1, row.names = FALSE)), "",
  "==== 2. Pathologie onbekend, per groepsdefinitie ====", if (is.null(P2)) "(pathologievariabelen niet in cohort)" else capture.output(print(P2, row.names = FALSE)), "",
  "==== 3. Collineariteit: GVIF per model en groep (gvif_scaled > 2.2 aandacht, > 3.2 ernstig) ====",
  capture.output(print(f3(V), nrows = 500, row.names = FALSE)), "",
  "==== 3b. Spearman-correlaties perfusievariabelen (patienten met arrest) ====", capture.output(print(CM)))
f_out <- file.path(out_dir(SUB), "overzicht_checks_v36.txt")
writeLines(out, f_out); cat(out, sep = "\n")
log_msg("Done. Overview in ", f_out)
