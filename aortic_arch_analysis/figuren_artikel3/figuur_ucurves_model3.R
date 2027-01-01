# figuur_ucurves_model3.R - U-curves from the PRIMARY model (model 3: spline 3 knots + age, sex, EuroSCORE II, redo + random intercept
# per hospital; standardised risk for an average hospital), artikel3a_primair_nieuw.R run 28-12-2026.
# Aggregated input only: ucurve_punten_model3.csv = model-3 predicted risks at 18/20/22/24/26/28 C (transcribed from the output) and
# per_graad_met_stilstand_aggregaat.csv = observed % per 1 C band. The line is a smooth (natural spline) interpolation through the
# six model points; no 95% band (pointwise band only available from artikel3a_ucurves.R in myDRE). Points marked * in the output
# (temperature outside the supported range) are shown open and not used for the line.
suppressMessages(library(ggplot2))
args <- commandArgs(trailingOnly = FALSE); here <- dirname(sub("--file=", "", args[grep("--file=", args)])); if (!length(here) || here == "") here <- "."
p <- read.csv(file.path(here, "ucurve_punten_model3.csv"), check.names = FALSE, stringsAsFactors = FALSE)
o <- read.csv(file.path(here, "per_graad_met_stilstand_aggregaat.csv"), check.names = FALSE, stringsAsFactors = FALSE)
NM <- c("Operatieve sterfte", "Ziekenhuissterfte", "30-dagensterfte", "Eenjaarssterfte", "Major complicatie", "Nierfalen", "Beroerte elk",
        "Beroerte restverschijnselen", "Beademing >24 u", "Bloeding/tamponade", "GI")
p <- p[p$uitkomst %in% NM, ]; p$uitkomst <- factor(p$uitkomst, NM)
omap <- c("Operatieve sterfte" = "Operatieve sterfte", "Ziekenhuissterfte" = "Ziekenhuissterfte", "30-dagensterfte" = "30-dagensterfte",
          "Eenjaarssterfte" = "Eenjaarssterfte", "Nierfalen" = "Nierfalen", "Beroerte" = "Beroerte elk", "Bloeding/tamponade" = "Bloeding/tamponade", "GI-complicatie" = "GI")
o <- o[o$periode == "2018-2024" & o$uitkomst %in% names(omap) & o$n >= 20 & o$band != "<=17" & o$band != ">30", ]
o$uitkomst <- factor(omap[o$uitkomst], NM); o$t <- as.numeric(sub("^([0-9]+)\\.1-([0-9]+)$", "\\2", o$band)) - 0.5; o$pct <- 100 * o$events / o$n
curve <- do.call(rbind, lapply(split(p, list(p$periode, p$uitkomst), drop = TRUE), function(z) { z <- z[z$ondersteund == 1, ]; if (nrow(z) < 3) return(NULL)
  s <- spline(z$t, z$risico, n = 200, method = "natural"); data.frame(periode = z$periode[1], uitkomst = z$uitkomst[1], t = s$x, risico = s$y) }))
lab <- unique(p[, c("periode", "uitkomst", "laagste", "laagste_tekst", "p_verband", "p_nietlin", "n", "events")])
lab$tekst <- sprintf("laagste %s \u00b0C\nverband p %s; niet-lin. p %s\nn %s, %s events", lab$laagste_tekst, lab$p_verband, lab$p_nietlin, lab$n, lab$events)
PINE <- "#01796F"; LIGHT <- "#8FD19E"
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "top")
CAP <- paste("Lijn = gestandaardiseerd risico uit model 3 (spline 3 knopen + leeftijd, geslacht, EuroSCORE II, redo + random intercept ziekenhuis; gemiddeld ziekenhuis),",
             "vloeiend door de modelwaarden bij 18\u201328 \u00b0C (dichte punten). Open groen punt = buiten ondersteund bereik. Grijze open punten = geobserveerd % per graad",
             "(2018\u20132024, banden \u2265 20 pati\u00ebnten). Stippellijn = laagste risico. Geen 95%-band (volgt uit artikel3a_ucurves.R in myDRE).", sep = "\n")
panel <- function(per, file) { cc <- curve[curve$periode == per, ]; pp <- p[p$periode == per, ]; ll <- lab[lab$periode == per, ]
  g <- ggplot(cc, aes(t, risico)) + geom_line(colour = PINE, linewidth = 1.1) +
    geom_point(data = pp, aes(t, risico, shape = factor(ondersteund)), colour = PINE, fill = "white", size = 1.8, stroke = 0.9) +
    scale_shape_manual(values = c("1" = 16, "0" = 21), guide = "none") +
    geom_vline(data = ll, aes(xintercept = laagste), colour = PINE, linetype = 3) +
    geom_text(data = ll, aes(x = Inf, y = Inf, label = tekst), hjust = 1.02, vjust = 1.15, size = 2.5, colour = "grey25") +
    facet_wrap(~ uitkomst, ncol = 3, scales = "free_y") + coord_cartesian(xlim = c(17.5, 29.5), ylim = c(0, NA)) + scale_x_continuous(breaks = seq(18, 28, 2)) +
    labs(x = "Nadirtemperatuur (\u00b0C)", y = "Gestandaardiseerd risico (%)", title = sprintf("Risico versus nadirtemperatuur, %s (model 3)", per), caption = CAP) + th
  if (per == "2018-2024") g <- g + geom_point(data = o, aes(t, pct), inherit.aes = FALSE, colour = "grey50", shape = 21, fill = NA, size = 1.6)
  ggsave(file.path(here, file), g, width = 11, height = 12, dpi = 300, bg = "white") }
panel("2018-2024", "figuur_ucurves_model3_2018-2024.png"); panel("2013-2024", "figuur_ucurves_model3_2013-2024.png")
cc <- curve[curve$uitkomst == "Operatieve sterfte", ]; pp <- p[p$uitkomst == "Operatieve sterfte", ]; ll <- lab[lab$uitkomst == "Operatieve sterfte", ]
cc$periode <- factor(cc$periode, c("2018-2024", "2013-2024")); pp$periode <- factor(pp$periode, levels(cc$periode))
g <- ggplot(cc, aes(t, risico, colour = periode)) + geom_line(linewidth = 1.3) + geom_point(data = pp, size = 2.2) +
  geom_vline(data = ll, aes(xintercept = laagste, colour = factor(periode, levels(cc$periode))), linetype = 3, show.legend = FALSE) +
  geom_point(data = o[o$uitkomst == "Operatieve sterfte", ], aes(t, pct), inherit.aes = FALSE, colour = "grey50", shape = 21, size = 2) +
  scale_colour_manual(values = c("2018-2024" = PINE, "2013-2024" = LIGHT), name = NULL) + scale_x_continuous(breaks = 18:29) +
  coord_cartesian(xlim = c(17.5, 29.5), ylim = c(0, 14)) +
  labs(x = "Nadirtemperatuur (\u00b0C)", y = "Gestandaardiseerd risico op operatieve sterfte (%)", title = "Operatieve sterfte versus nadirtemperatuur (model 3)",
       caption = paste0(paste(sprintf("%s: laagste %s \u00b0C, verband p %s, niet-lineair p %s", ll$periode, ll$laagste_tekst, ll$p_verband, ll$p_nietlin), collapse = "\n"),
                        "\nGrijze open punten = geobserveerd % per graad (2018\u20132024, \u2265 20 pati\u00ebnten). Geen 95%-band (volgt uit artikel3a_ucurves.R in myDRE).")) + th
ggsave(file.path(here, "figuur_ucurve_model3_operatieve_sterfte.png"), g, width = 8, height = 5.5, dpi = 300, bg = "white")
cat("Klaar\n")
