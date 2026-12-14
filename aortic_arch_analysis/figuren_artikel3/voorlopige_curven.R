# Provisional curve figures for paper 3 (isolated arch operations, 2013-2024), drawn from aggregated
# curve values transcribed from the R output of artikel3_mediatie_curven.R (14 December 2026).
# Adjusted = centre fixed effect + CR2 (pine green, 95% band); unadjusted = grey dashed. No patient data.
suppressMessages({ library(data.table); library(ggplot2) })
setwd(if (dir.exists("figuren_artikel3")) "." else "..")
d <- fread("figuren_artikel3/curven_hoofdanalyse_2013_2024.csv")
PINE <- "#0A7353"; BAND <- "#CFE9DC"; GREY <- "#7F8C8D"; INK <- "#1F2A2E"; GRID <- "#E3E8E6"
OL <- c(dzh = "In-hospital mortality", d1y = "One-year mortality", renal = "Renal failure", vent24 = "Ventilation >24 h")
d[, `:=`(outc = factor(OL[outcome], OL), grp = factor(fifelse(pop == "Acute", "Acute", "Non-acute"), c("Acute", "Non-acute")),
         Analysis = factor(fifelse(analysis == "adjusted", "Adjusted (within centre)", "Unadjusted"), c("Adjusted (within centre)", "Unadjusted")))]
th <- theme_minimal(base_size = 9, base_family = "DejaVu Sans") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = INK), axis.text = element_text(colour = INK),
        legend.position = "bottom", legend.title = element_blank(), panel.spacing = unit(0.9, "lines"))
base <- function(x, ylab, ref = NULL, logy = FALSE) {
  p <- ggplot(x, aes(x, est)) +
    geom_ribbon(data = x[analysis == "adjusted"], aes(ymin = lo, ymax = hi), fill = BAND) +
    geom_line(aes(colour = Analysis, linetype = Analysis), linewidth = 0.7) +
    scale_colour_manual(values = c(PINE, GREY)) + scale_linetype_manual(values = c("solid", "dashed")) +
    facet_grid(grp ~ outc) + labs(y = ylab) + th
  if (!is.null(ref)) p <- p + geom_hline(yintercept = 1, colour = INK, linewidth = 0.35) + geom_vline(xintercept = ref, colour = GREY, linetype = "dotted", linewidth = 0.3)
  if (logy) p <- p + scale_y_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8), labels = c("0.1", "0.25", "0.5", "1", "2", "4", "8")) +
    coord_cartesian(ylim = c(0.1, 10))
  p
}
sv <- function(p, n) ggsave(file.path("figuren_artikel3", paste0(n, ".png")), p, width = 7.4, height = 4.6, dpi = 300, bg = "white", device = ragg::agg_png)
sv(base(d[section == "B1b"], "Odds ratio vs 20 °C (log scale)", 20, TRUE) + labs(x = "Nadir temperature (°C)"), "voorlopig_E_OR_temperatuur")
sv(base(d[section == "B2b"], "Odds ratio vs 30 min (log scale)", 30, TRUE) + labs(x = "Duration of circulatory arrest (min)"), "voorlopig_F_OR_duur")
sv(base(d[section == "B1"], "Standardised risk (%)") + labs(x = "Nadir temperature (°C)"), "voorlopig_G_risico_temperatuur")
sv(base(d[section == "B2"], "Standardised risk (%)") + labs(x = "Duration of circulatory arrest (min)"), "voorlopig_H_risico_duur")
cat("klaar\n")
