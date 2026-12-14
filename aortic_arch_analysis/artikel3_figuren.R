# =============================================================================
# artikel3_figuren.R  (standalone; run after artikel3_mediatie_curven.R)   Paper 3.
# Publication figures from the STORED aggregated output (CSV) in
# results/complete_case/paper3_mediation_curves/; fits NO models. The only patient-level step is
# the share of patients per degree of nadir temperature (grey bars under the curves in Figure 2).
# Adjusted = centre fixed effect + CR2 (MAIN; pine green, 95% band); unadjusted = CR2 (grey, dashed).
# Main figures: isolated arch operations (without concomitant CABG or mitral/tricuspid/pulmonary valve
# surgery), 2013-2024, acute and non-acute.
#   Figure 1  Arrest duration: OR per minute vs 30 min (in-hospital and one-year mortality, renal
#             failure, ventilation >24 h).
#   Figure 2  Nadir temperature: OR per degree vs 20 C (in-hospital and one-year mortality, renal
#             failure), with the share of patients per degree.
#   Figure 3  Forest plot of the two consistent strategy contrasts in all four populations.
#   Figure 4  Mediation (non-acute; within-centre total and indirect effect, centre bootstrap).
# Supplement: per population (both periods, with/without concomitant surgery) duration and
#   temperature curves for every outcome (vs 20 C and vs 24 C).
# Output: results/complete_case/paper3_figures/ (PNG 600 dpi and PDF).
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages({ library(data.table); library(ggplot2) })
IN <- res_path("paper3_mediation_curves"); SUB <- "paper3_figures"; OUT <- out_dir(SUB)
if (!length(list.files(IN, pattern = "^or_duur_"))) stop("Eerst artikel3_mediatie_curven.R draaien: geen CSV in ", IN)
PINE <- "#0A7353"; BAND <- "#CFE9DC"; GREY <- "#7F8C8D"; INK <- "#1F2A2E"; GRID <- "#E3E8E6"; BAR <- "#D5DBDB"
MAIN <- "Centrum vast + CR2 (HOOFD)"; UNADJ <- "Ongecorrigeerd (CR2)"
OUTL <- c(dzh = "In-hospital mortality", d30 = "30-day mortality", d1y = "One-year mortality", renal = "Renal failure",
          stroke_def = "Stroke with deficit", gi = "Gastrointestinal complication", vent24 = "Ventilation >24 h",
          rethor = "Re-intervention for bleeding", delier22 = "Delirium")
GRPL <- c(Acute = "Acute", Nonacute = "Non-acute")
rd <- function(f) { f <- file.path(IN, paste0(f, ".csv")); if (file.exists(f)) fread(f, encoding = "UTF-8") else NULL }
th <- theme_minimal(base_size = 9, base_family = "sans") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = INK, size = 9), axis.text = element_text(colour = INK),
        axis.title = element_text(colour = INK), legend.position = "bottom", legend.title = element_blank(),
        panel.spacing = unit(0.9, "lines"), plot.margin = margin(6, 8, 6, 6))
save2 <- function(p, name, w, h) {
  if (requireNamespace("ragg", quietly = TRUE)) ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 600, bg = "white", device = ragg::agg_png)
  else ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, bg = "white", device = if (capabilities("cairo")) cairo_pdf else "pdf")
  cat("  ", name, "\n")
}
# OR curves for a set of outcomes and tags; ref = reference value (vertical line)
curves <- function(prefix, tags, outs) {
  rbindlist(lapply(tags, function(tg) rbindlist(lapply(outs, function(v) {
    x <- rd(paste0(prefix, "_", v, "_", tg)); if (is.null(x)) return(NULL)
    x <- x[Analyse %in% c(MAIN, UNADJ)]
    x[, `:=`(outc = factor(OUTL[[v]], OUTL), grp = factor(GRPL[[sub(".*_", "", tg)]], GRPL),
             Analysis = factor(fifelse(Analyse == MAIN, "Adjusted (within centre)", "Unadjusted"), c("Adjusted (within centre)", "Unadjusted")))]
    x }))))
}
orplot <- function(d, ref, xlab, rows = "grp", bars = NULL, ylim = c(0.25, 4)) {
  d <- copy(d); d[, `:=`(lo = pmax(lo, ylim[1]), hi = pmin(hi, ylim[2]), OR = pmin(pmax(OR, ylim[1]), ylim[2]))]
  p <- ggplot(d, aes(x, OR))
  if (!is.null(bars)) p <- p + geom_rect(data = bars, aes(xmin = x - 0.42, xmax = x + 0.42, ymin = ylim[1], ymax = ylim[1] * exp(h)),
                                         inherit.aes = FALSE, fill = BAR, colour = NA)
  p + geom_hline(yintercept = 1, colour = INK, linewidth = 0.35) + geom_vline(xintercept = ref, colour = GREY, linewidth = 0.3, linetype = "dotted") +
    geom_ribbon(data = d[Analysis == "Adjusted (within centre)"], aes(ymin = lo, ymax = hi), fill = BAND, colour = NA) +
    geom_line(aes(colour = Analysis, linetype = Analysis), linewidth = 0.7) +
    scale_colour_manual(values = c(PINE, GREY)) + scale_linetype_manual(values = c("solid", "dashed")) +
    scale_y_log10(limits = ylim, breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) +
    facet_grid(as.formula(paste(rows, "~ outc"))) + labs(x = xlab, y = "Odds ratio (log scale)") + th
}
MT <- c("zonder_2013_Acute", "zonder_2013_Nonacute")
cat("Figuren naar:", normalizePath(OUT), "\n")

# ---- Figure 1: arrest duration ------------------------------------------------------------------
d1 <- curves("or_duur", MT, c("dzh", "d1y", "renal", "vent24"))
if (nrow(d1)) save2(orplot(d1, 30, "Duration of circulatory arrest (min); reference 30 min"), "Figure1_arrest_duration", 7.2, 4.4)

# ---- Figure 2: nadir temperature (with share of patients per degree) ----------------------------
d2 <- curves("or_temperatuur", MT, c("dzh", "d1y", "renal"))
bars <- NULL
dd <- tryCatch(copy(analysis_datasets()[[1]]), error = function(e) NULL)
if (!is.null(dd) && all(c("temp_min", "conc_cabg", "mklepchir", "tklepchir", "pklepchir", "year") %in% names(dd))) {
  is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
  dd[, `:=`(grp0 = group_of(dd, "D1"), iso = !(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)))]
  dd <- dd[!is.na(grp0) & iso & year >= min(CONFIG$study_years) & year <= max(CONFIG$study_years) & !is.na(temp_min)]
  bars <- dd[, .(n = .N), by = .(grp = factor(fifelse(grp0 == "Acute", "Acute", "Non-acute"), GRPL), x = round(temp_min))]
  bars[, share := n / sum(n), by = grp]
  rng <- d2[, .(lo = min(x), hi = max(x)), by = grp]
  bars <- merge(bars, rng, by = "grp")[x >= lo & x <= hi]
  bars[, h := 0.9 * share / max(share)]                      # bar height: up to ~0.9 log-units above the axis floor
  bars <- rbindlist(lapply(unique(as.character(d2$outc)), function(o) cbind(bars, outc = factor(o, levels(d2$outc)))))
}
if (nrow(d2)) {
  d2[, outc := droplevels(outc)]; if (!is.null(bars)) bars[, outc := factor(as.character(outc), levels(d2$outc))]
  p2 <- orplot(d2, 20, "Nadir temperature (°C); reference 20 °C", bars = bars)
  if (!is.null(bars)) p2 <- p2 + labs(caption = "Grey bars: share of patients per degree of nadir temperature (relative scale).")
  save2(p2, "Figure2_nadir_temperature", 7.2, 4.6)
}

# ---- Figure 3: forest plot of the two consistent contrasts --------------------------------------
num <- function(s) as.numeric(regmatches(s, gregexpr("[0-9]+\\.?[0-9]*", s))[[1]])
POPL <- c(zonder_2013 = "Isolated, 2013-2024 (main)", zonder_2018 = "Isolated, 2018-2024",
          met_2013 = "All arch operations, 2013-2024", met_2018 = "All arch operations, 2018-2024")
F3 <- list(list(lab = "Non-acute: renal failure\narrest ≤20 °C vs no arrest >20 °C", v = "renal", g = "Nonacute", s = "S5",
                cmp = "Stilstand, diep (<=20 C) vs Geen stilstand, >20 C"),
           list(lab = "Acute: stroke with deficit\narrest ≤20 °C vs arrest >28 °C", v = "stroke_def", g = "Acute", s = "S6",
                cmp = "Stilstand, diep (<=20 C) vs Stilstand, mild (>28 C)"))
f3 <- rbindlist(lapply(F3, function(f) rbindlist(lapply(names(POPL), function(pp) {
  x <- rd(paste0("paren_", f$s, "_", f$v, "_", pp, "_", f$g)); if (is.null(x)) return(NULL)
  r <- x[Vergelijking == f$cmp]; if (!nrow(r)) return(NULL)
  o <- r[[paste0("OR (95% BI)_", MAIN)]]; if (grepl("niet", o)) return(NULL); v3 <- num(o)
  data.table(panel = f$lab, pop = POPL[[pp]], OR = v3[1], lo = v3[2], hi = v3[3], p = r[[paste0("p_", MAIN)]],
             ab = paste0(r$`A: events/n`, " vs ", r$`B: events/n`)) }))))
if (nrow(f3)) {
  f3[, `:=`(pop = factor(pop, rev(POPL)), panel = factor(panel, vapply(F3, `[[`, "", "lab")))]; f3[, txt := sprintf("%.2f (%.2f-%.2f)  p%s  %s", OR, lo, hi, ifelse(p == "<.001", "<.001", paste0("=", sub("^0", "", p))), ab)]
  p3 <- ggplot(f3, aes(OR, pop)) + geom_vline(xintercept = 1, colour = INK, linewidth = 0.35) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, colour = PINE, linewidth = 0.6) +
    geom_point(shape = 15, size = 2.6, colour = PINE) +
    geom_text(aes(x = 130, label = txt), hjust = 0, size = 2.6, colour = INK) +
    coord_cartesian(clip = "off") +
    scale_x_log10(limits = c(0.08, 100), breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 10, 25, 50), labels = c("0.1", "0.25", "0.5", "1", "2", "4", "10", "25", "50")) +
    facet_wrap(~ panel, ncol = 1, scales = "free_y") + labs(x = "Odds ratio, adjusted within centre (log scale)", y = NULL) + th +
    theme(panel.grid.major.y = element_blank(), plot.margin = margin(6, 190, 6, 6))
  save2(p3, "Figure3_forest_strategy", 7.2, 4.2)
}

# ---- Figure 4: mediation (non-acute) ------------------------------------------------------------
pci <- function(s) { v <- as.numeric(regmatches(s, gregexpr("[-+]?[0-9]+\\.?[0-9]*", s))[[1]]); v[1:3] }
MED <- c(zonder_2013_Nonacute = "Isolated arch operations", met_2013_Nonacute = "All arch operations")
MEDL <- c("Duur stilstand" = "Arrest duration", "Nierfalen" = "Renal failure", "Reinterventie bloeding" = "Re-intervention for bleeding")
UL <- c(Ziekenhuissterfte = "In-hospital", `30-dagensterfte` = "30-day", Eenjaarssterfte = "One-year")
f4 <- rbindlist(lapply(names(MED), function(tg) {
  x <- rd(paste0("mediatie_", tg)); if (is.null(x)) return(NULL)
  x <- x[Analyse == "Centrum vast | bootstrap centra" & Mediator %in% names(MEDL) & Uitkomst %in% names(UL)]
  tot <- t(sapply(x[[6]], pci)); ind <- t(sapply(x[[8]], pci))
  rbind(data.table(pop = MED[[tg]], out = UL[x$Uitkomst], med = MEDL[x$Mediator], eff = "Indirect (via mediator)", est = ind[, 1], lo = ind[, 2], hi = ind[, 3]),
        unique(data.table(pop = MED[[tg]], out = UL[x$Uitkomst], med = "Total effect", eff = "Total effect", est = tot[, 1], lo = tot[, 2], hi = tot[, 3]), by = c("out")))
}))
if (nrow(f4)) {
  f4[, `:=`(out = factor(out, UL), med = factor(med, rev(c("Total effect", MEDL))), pop = factor(pop, MED))]
  p4 <- ggplot(f4, aes(est, med, colour = eff)) + geom_vline(xintercept = 0, colour = INK, linewidth = 0.35) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.6) + geom_point(size = 2.2, shape = 15) +
    scale_colour_manual(values = c("Indirect (via mediator)" = PINE, "Total effect" = INK)) +
    facet_grid(pop ~ out) + labs(x = "Risk difference, deep hypothermia (≤20 °C) vs warmer (percentage points; within centre, centre bootstrap)", y = NULL) + th
  save2(p4, "Figure4_mediation_nonacute", 7.2, 4.4)
}

# ---- Supplement: every population, every outcome ------------------------------------------------
TAGS <- unique(sub("^(dzh|d30|d1y|renal|stroke_def|gi|vent24|rethor)_", "", sub("^or_duur_", "", sub("\\.csv$", "", list.files(IN, pattern = "^or_duur_")))))
for (tg in sort(TAGS)) {
  pl <- sprintf("%s, %s, %s", GRPL[[sub(".*_", "", tg)]], if (grepl("^zonder", tg)) "isolated arch operations" else "all arch operations",
                if (grepl("_2013_", tg)) "2013-2024" else "2018-2024")
  for (sp in list(list(pre = "or_duur", ref = 30, xl = "Duration of circulatory arrest (min); reference 30 min", nm = "duration"),
                  list(pre = "or_temperatuur", ref = 20, xl = "Nadir temperature (°C); reference 20 °C", nm = "temperature_ref20"),
                  list(pre = "or_temperatuur_ref24", ref = 24, xl = "Nadir temperature (°C); reference 24 °C", nm = "temperature_ref24"))) {
    d <- curves(sp$pre, tg, names(OUTL)); if (!nrow(d)) next
    p <- orplot(d, sp$ref, sp$xl, rows = ".") + facet_wrap(~ outc, ncol = 4) + labs(title = pl) +
      theme(plot.title = element_text(size = 9, face = "bold", colour = INK))
    save2(p, paste0("Supp_", sp$nm, "_", tg), 7.2, 4.6)
  }
}
cat("\nKLAAR. Figuren in:", normalizePath(OUT), "\n")
