# =============================================================================
# artikel3_figuren.R  (standalone; run after artikel3_mediatie_curven.R)   Paper 3.
# Publication figures from the STORED aggregated output (CSV) in
# results/complete_case/paper3_mediation_curves/; fits NO models. The only patient-level step is
# the share of patients per degree of nadir temperature (grey bars in Supplementary Figure S2).
# Adjusted = centre fixed effect + CR2 (MAIN; pine green, 95% band); unadjusted = CR2 (grey, dashed).
# Main figures: isolated arch operations (without concomitant CABG or mitral/tricuspid/pulmonary valve
# surgery), 2013-2024, acute and non-acute.
# Main figures (all eight populations: acute/non-acute x isolated/all arch operations x 2013-2024/2018-2024):
#   Figure 1  Arrest duration groups (Murana): 31-60 and >60 vs <=30 min (in-hospital and one-year
#             mortality, renal failure, ventilation >24 h).
#   Figure 2  Nadir temperature: OR of the coldest degree on the curve vs 24 C (in-hospital and one-year
#             mortality, renal failure), with p for the curve.
#   Figure 3  Forest plot of the two consistent strategy contrasts (four populations each).
#   Figure 4  Mediation (non-acute, 2013-2024; within-centre total and indirect effect, centre bootstrap).
# Supplementary figures: S1 arrest-duration curves (OR per minute vs 30 min) and S2 nadir-temperature
#   curves (OR per degree vs 20 C, with the share of patients per degree), isolated 2013-2024; then, per
#   population, duration and temperature curves for every outcome (vs 20 C and vs 24 C).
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

# ---- Supplementary Figure S1: arrest duration curves ------------------------------------------------------------------
d1 <- curves("or_duur", MT, c("dzh", "d1y", "renal", "vent24"))
if (nrow(d1)) save2(orplot(d1, 30, "Duration of circulatory arrest (min); reference 30 min"), "SuppFigure1_arrest_duration_curves", 7.2, 4.4)

# ---- Supplementary Figure S2: nadir temperature curves (with share of patients per degree) ----------------------------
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
  save2(p2, "SuppFigure2_nadir_temperature_curves", 7.2, 4.6)
}

# ---- Population labels and the printed overview (duration-group ORs and curve p-values) ------
POP8 <- c(zonder_2013_Acute = "Isolated, acute, 2013-24", zonder_2013_Nonacute = "Isolated, non-acute, 2013-24",
          met_2013_Acute = "All arch, acute, 2013-24", met_2013_Nonacute = "All arch, non-acute, 2013-24",
          zonder_2018_Acute = "Isolated, acute, 2018-24", zonder_2018_Nonacute = "Isolated, non-acute, 2018-24",
          met_2018_Acute = "All arch, acute, 2018-24", met_2018_Nonacute = "All arch, non-acute, 2018-24")
OVL <- c(Ziekenhuissterfte = "dzh", `30-dagensterfte` = "d30", Eenjaarssterfte = "d1y", Nierfalen = "renal",
         `Beroerte met restverschijnselen` = "stroke_def", `Gastro-intestinale complicatie` = "gi",
         `Beademing >24 uur` = "vent24", `Reinterventie bloeding/tamponade` = "rethor")
ovf <- file.path(IN, "overzicht_artikel3_mediatie_curven.txt")
OV <- if (file.exists(ovf)) readLines(ovf, warn = FALSE) else character()
escR <- function(x) gsub("([][(){}.+*?^$|\\\\])", "\\\\\\1", x)
ovparse <- function() {                 # one row per population x outcome: C MAIN row and B1 MAIN p
  H <- grep("^#{10,} ", OV); E <- grep("^==== ", OV); res <- list()
  for (h in seq_along(H)) {
    hl <- OV[H[h]]; tg <- paste0(if (grepl("ZONDER", hl)) "zonder" else "met", "_", sub(".*\\| (\\d{4})-.*", "\\1", hl), "_",
                                 if (grepl("NON-ACUTE", hl)) "Nonacute" else "Acute")
    hend <- if (h < length(H)) H[h + 1] - 1 else length(OV)
    for (e in E[E > H[h] & E <= hend]) {
      lab <- sub("^==== ([^:]+):.*", "\\1", OV[e]); if (!lab %in% names(OVL)) next
      nx <- c(E[E > e], H[H > e], length(OV) + 1); seg <- OV[e:(min(nx) - 1)]
      ci <- grep("^C\\. DUURGROEPEN", seg); b1 <- grep("^B1\\. ", seg); b1b <- grep("^B1b\\. ", seg)
      cm <- if (length(ci)) grep(paste0("^ ", escR(MAIN)), seg[ci:length(seg)], value = TRUE)[1] else NA
      pb <- if (length(b1) && length(b1b)) grep(paste0("^ ", escR(MAIN)), seg[b1:b1b], value = TRUE)[1] else NA
      nums <- rep(NA_real_, 8)
      if (!is.na(cm)) {                 # two cells "OR (lo-hi), p=..." or "niet schatbaar, p=-"
        cs <- sub(paste0("^ ", escR(MAIN)), "", cm)
        cells <- regmatches(cs, gregexpr("([0-9.]+ \\([0-9.]+-[0-9.]+\\)|niet schatbaar), p=[-<.0-9]+", cs))[[1]]
        for (k in seq_along(cells)[1:min(2, length(cells))]) if (!grepl("niet", cells[k])) {
          z <- regmatches(cells[k], gregexpr("[0-9]+\\.[0-9]+|<\\.001", cells[k]))[[1]]
          z <- suppressWarnings(as.numeric(ifelse(z == "<.001", "0.0005", z)))
          if (length(z) == 4 && z[2] < z[3] && z[1] > 0) nums[(k - 1) * 4 + 1:4] <- z }
      }
      pz <- if (is.na(pb)) NA_character_ else strsplit(trimws(sub(paste0("^ ", escR(MAIN)), "", pb)), "\\s+")[[1]][1]
      res[[length(res) + 1]] <- data.table(tag = tg, v = OVL[[lab]], o1 = nums[1], l1 = nums[2], h1 = nums[3], p1 = nums[4],
                                           o2 = nums[5], l2 = nums[6], h2 = nums[7], p2 = nums[8], pcurve = pz)
    }
  }
  rbindlist(res)
}
OVD <- if (length(OV)) ovparse() else data.table()
fdot <- function(lim, br) list(scale_x_log10(breaks = br, labels = format(br, drop0trailing = TRUE)), coord_cartesian(xlim = lim, clip = "off"))
thf <- th + theme(panel.grid.major.y = element_blank())

# ---- Figure 1: arrest duration groups ----------------------------------------------------------
F1O <- c(dzh = "In-hospital mortality", d1y = "One-year mortality", renal = "Renal failure", vent24 = "Ventilation >24 h")
if (nrow(OVD)) {
  g1 <- OVD[v %in% names(F1O) & tag %in% names(POP8) & !is.na(o2)]
  d1g <- rbind(g1[, .(tag, v, grp = "31-60 vs \u226430 min", OR = o1, lo = l1, hi = h1)], g1[, .(tag, v, grp = ">60 vs \u226430 min", OR = o2, lo = l2, hi = h2)])
  d1g[, `:=`(lo = pmax(lo, 0.2), hi = pmin(hi, 22))]
  d1g[, `:=`(pop = factor(POP8[tag], rev(POP8)), out = factor(F1O[v], F1O), grp = factor(grp, c(">60 vs \u226430 min", "31-60 vs \u226430 min")))]
  p1 <- ggplot(d1g, aes(OR, pop, colour = grp)) + geom_vline(xintercept = 1, colour = INK, linewidth = 0.35) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.55, position = position_dodge(0.6)) +
    geom_point(shape = 15, size = 1.8, position = position_dodge(0.6)) +
    scale_colour_manual(values = c(PINE, "#8FCDB4"), breaks = levels(d1g$grp)) + fdot(c(0.2, 22), c(0.25, 0.5, 1, 2, 4, 8, 16)) +
    facet_wrap(~ out, ncol = 2) + labs(x = "Odds ratio, adjusted within centre (log scale)", y = NULL) + thf
  save2(p1, "Figure1_arrest_duration_groups", 7.2, 6.2)
}

# ---- Figure 2: coldest degree vs 24 C ----------------------------------------------------------
F2O <- c(dzh = "In-hospital mortality", d1y = "One-year mortality", renal = "Renal failure")
f2 <- rbindlist(lapply(names(POP8), function(tg) rbindlist(lapply(names(F2O), function(v) {
  x <- rd(paste0("or_temperatuur_ref24_", v, "_", tg)); if (is.null(x)) return(NULL)
  x <- x[Analyse == MAIN][which.min(x)]; if (!nrow(x)) return(NULL)
  pc <- NA_character_
  data.table(tag = tg, v = v, x = x$x, OR = x$OR, lo = x$lo, hi = x$hi, pcurve = pc) }))))
if (nrow(f2)) {
  for (i in seq_len(nrow(f2))) f2$pcurve[i] <- if (nrow(OVD)) OVD[tag == f2$tag[i] & v == f2$v[i]]$pcurve[1] else NA
  f2[, `:=`(lo = pmax(lo, 0.3), hi = pmin(hi, 16))]
  f2[, `:=`(pop = factor(POP8[tag], rev(POP8)), out = factor(F2O[v], F2O), acute = fifelse(grepl("_Acute$", tag), "Acute", "Non-acute"),
            lab = sprintf("%g \u00b0C vs 24 \u00b0C; p curve %s", x, ifelse(is.na(pcurve), "-", sub("^0\\.", ".", pcurve))))]
  p2b <- ggplot(f2, aes(OR, pop, colour = acute)) + geom_vline(xintercept = 1, colour = INK, linewidth = 0.35) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.55) + geom_point(shape = 15, size = 1.9) +
    geom_text(aes(x = 19, label = lab), hjust = 0, size = 2.3, colour = INK) +
    scale_colour_manual(values = c(Acute = GREY, `Non-acute` = PINE)) + fdot(c(0.3, 16), c(0.5, 1, 2, 4, 8)) +
    facet_wrap(~ out, ncol = 1) + labs(x = "Odds ratio for the coldest degree vs 24 \u00b0C, adjusted within centre (log scale)", y = NULL) +
    thf + theme(plot.margin = margin(6, 120, 6, 6))
  save2(p2b, "Figure2_coldest_vs_24C", 7.2, 6.4)
}

# ---- Figure 3: forest plot of the two consistent contrasts --------------------------------------
num <- function(s) as.numeric(regmatches(s, gregexpr("[0-9]+\\.?[0-9]*", s))[[1]])
POPL <- c(zonder_2013 = "Isolated, 2013-24 (main)", met_2013 = "All arch, 2013-24", zonder_2018 = "Isolated, 2018-24", met_2018 = "All arch, 2018-24")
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
  rbind(data.table(pop = MED[[tg]], out = UL[x$Uitkomst], med = MEDL[x$Mediator], eff = "Indirect effect via mediator", est = ind[, 1], lo = ind[, 2], hi = ind[, 3]),
        data.table(pop = MED[[tg]], out = UL[x$Uitkomst], med = MEDL[x$Mediator], eff = "Total effect", est = tot[, 1], lo = tot[, 2], hi = tot[, 3]))
}))
if (nrow(f4)) {
  f4[, `:=`(out = factor(paste(out, "mortality"), paste(UL, "mortality")), med = factor(med, rev(MEDL)), pop = factor(pop, MED),
            eff = factor(eff, c("Total effect", "Indirect effect via mediator")))]
  p4 <- ggplot(f4, aes(est, med, colour = eff)) + geom_vline(xintercept = 0, colour = INK, linewidth = 0.35) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.55, position = position_dodge(0.55)) +
    geom_point(shape = 15, size = 1.9, position = position_dodge(0.55)) +
    scale_colour_manual(values = c(GREY, PINE), breaks = c("Total effect", "Indirect effect via mediator")) + facet_grid(pop ~ out) +
    labs(x = "Risk difference, deep hypothermia (\u226420 \u00b0C) vs warmer, percentage points\n(non-acute; within centre; 95% CI by centre bootstrap)", y = NULL) + thf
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
