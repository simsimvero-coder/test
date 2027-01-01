# figuur_per_graad.R - outcomes per 1 C band of nadir temperature (patients with circulatory arrest), from the aggregated
# per-degree table (per_graad_met_stilstand_aggregaat.csv; counts only, read from artikel3a_per_graad.R output 01-01-2027).
# Points = observed % (events/n); bars = 95% Wilson interval; open points = band with < 20 patients (unreliable).
suppressMessages(library(ggplot2))
args <- commandArgs(trailingOnly = FALSE); here <- dirname(sub("--file=", "", args[grep("--file=", args)]))
if (!length(here) || here == "") here <- "."
d <- read.csv(file.path(here, "per_graad_met_stilstand_aggregaat.csv"), check.names = FALSE)
BL <- c("<=17", sprintf("%d.1-%d", 17:29, 18:30), ">30"); LAB <- c("\u226417", sprintf("%d\u2013%d", 17:29, 18:30), ">30")
d$band <- factor(d$band, BL, LAB)
wil <- function(x, n, z = 1.96) { p <- x / n; c0 <- p + z^2 / (2 * n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)); d <- 1 + z^2 / n; cbind((c0 - h) / d, (c0 + h) / d) }
ci <- wil(d$events, d$n); d$pct <- 100 * d$events / d$n; d$lo <- 100 * ci[, 1]; d$hi <- 100 * ci[, 2]
d$betrouwbaar <- ifelse(d$n >= 20, "groot", "klein")
GREEN <- c("2018-2024" = "#01796F", "2013-2024" = "#8FD19E")   # pine green (main period) / light green (sensitivity)
thema <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  axis.text.x = element_text(angle = 45, hjust = 1, size = 8), legend.position = "top", strip.text = element_text(face = "bold"))
fig <- function(dd, titel, bestand, w = 9, h = 5.2, facet = FALSE) {
  pd <- position_dodge(width = 0.55)
  g <- ggplot(dd, aes(band, pct, colour = periode, group = periode)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.5, position = pd, alpha = 0.8) +
    geom_line(linewidth = 0.5, position = pd, alpha = 0.6) +
    geom_point(aes(shape = betrouwbaar), size = 2.2, stroke = 0.9, fill = "white", position = pd) +
    scale_colour_manual(values = GREEN, name = NULL) + scale_shape_manual(values = c(groot = 16, klein = 21), labels = c(groot = "n \u2265 20", klein = "n < 20"), name = NULL) +
    labs(x = "Nadirtemperatuur (\u00b0C)", y = "Percentage (95%-BI)", title = titel,
         caption = "Getallen onder de as: aantal pati\u00ebnten per band (2018\u20132024). Alleen pati\u00ebnten met circulatiestilstand; complete case. Open punt = band met < 20 pati\u00ebnten. BI volgens Wilson.") + thema
  if (facet) g <- g + facet_wrap(~ uitkomst, ncol = 3, scales = "free_y") + coord_cartesian(ylim = c(0, NA)) +
    labs(caption = "Alleen pati\u00ebnten met circulatiestilstand; complete case. Open punt = < 20 pati\u00ebnten in de band (voor delier: alleen operaties vanaf 2022). BI volgens Wilson.") else
    g <- g + coord_cartesian(ylim = c(0, min(60, max(dd$hi) + 2))) +
      geom_text(data = subset(dd, periode == "2018-2024"), aes(y = 0, label = n), colour = "grey35", size = 2.6, vjust = 1.6, inherit.aes = TRUE, show.legend = FALSE)
  ggsave(file.path(here, bestand), g, width = w, height = h, dpi = 300, bg = "white"); invisible(g) }
fig(subset(d, uitkomst == "Operatieve sterfte"), "Operatieve sterfte per graad nadirtemperatuur", "figuur_per_graad_operatieve_sterfte.png")
VOLG <- c("Operatieve sterfte", "Ziekenhuissterfte", "30-dagensterfte", "Eenjaarssterfte", "Nierfalen", "Beroerte", "Bloeding/tamponade", "GI-complicatie", "Delier (vanaf 2022)")
da <- d; da$uitkomst <- factor(da$uitkomst, VOLG)
fig(da, "Uitkomsten per graad nadirtemperatuur", "figuur_per_graad_alle_uitkomsten.png", w = 12, h = 10, facet = TRUE)
cat("Klaar\n")
