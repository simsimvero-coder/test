# figuur_ucurves_band_en_binnen.R - figures from aggregated output of artikel3a_ucurves_en_binnen_ziekenhuis.R (myDRE run 01-01-2027),
# transcribed from the console. No patient data.
#   ucurves_band_model3.csv            : model 3 standardised risk (%) + 95% band per 0.5 C, both periods (empty = not supported)
#   binnen_ziekenhuis_deelA.csv        : within-hospital OR vs own hospital mean (2018-2024)
#   binnen_ziekenhuis_deelB_2018.csv   : random-slope OR per 5 C per hospital (random codes)
#   binnen_ziekenhuis_deelC_2018.csv   : observed operative mortality per hospital and nadir group (cells >= 10 pt)
#   per_graad_met_stilstand_aggregaat.csv : observed % per 1 C band (grey points)
suppressMessages(library(ggplot2))
args <- commandArgs(trailingOnly = FALSE); here <- dirname(sub("--file=", "", args[grep("--file=", args)])); if (!length(here) || here == "") here <- "."
rd <- function(f) read.csv(file.path(here, f), check.names = FALSE, stringsAsFactors = FALSE)
PINE <- "#01796F"; LIGHT <- "#8FD19E"; BAND <- "#CFEBD6"
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "top",
                                           plot.caption = element_text(hjust = 0, size = 8, colour = "grey30"))
sv <- function(g, f, w, h) ggsave(file.path(here, f), g, width = w, height = h, dpi = 300, bg = "white")
NM <- c("Operatieve sterfte", "Ziekenhuissterfte", "30-dagensterfte", "Eenjaarssterfte", "Major complicatie", "Nierfalen", "Beroerte (elk)",
        "Beroerte met restverschijnselen", "Beademing >24 uur", "Bloeding/tamponade", "GI-complicatie")
u <- rd("ucurves_band_model3.csv"); u <- u[!is.na(u$risico), ]; u$uitkomst <- factor(u$uitkomst, NM)
u$laagste <- as.numeric(sub(" .*", "", u$laagste_tekst))
lab <- unique(u[, c("periode", "uitkomst", "laagste", "laagste_tekst", "p_verband", "p_nietlin", "n", "events")])
lab$tekst <- sprintf("laagste %s \u00b0C\nverband p %.3f; niet-lin. p %.3f\nn %d, %d events", lab$laagste_tekst, lab$p_verband, lab$p_nietlin, lab$n, lab$events)
o <- rd("per_graad_met_stilstand_aggregaat.csv")
omap <- c("Operatieve sterfte" = "Operatieve sterfte", "Ziekenhuissterfte" = "Ziekenhuissterfte", "30-dagensterfte" = "30-dagensterfte", "Eenjaarssterfte" = "Eenjaarssterfte",
          "Nierfalen" = "Nierfalen", "Beroerte" = "Beroerte (elk)", "Bloeding/tamponade" = "Bloeding/tamponade", "GI-complicatie" = "GI-complicatie")
o <- o[o$uitkomst %in% names(omap) & o$n >= 20 & !o$band %in% c("<=17", ">30"), ]
o$uitkomst <- factor(omap[o$uitkomst], NM); o$t <- as.numeric(sub("^([0-9]+)\\.1-([0-9]+)$", "\\2", o$band)) - 0.5; o$pct <- 100 * o$events / o$n
CAPU <- paste0("Model 3: spline (3 knopen) + leeftijd, geslacht, EuroSCORE II, redo + random intercept ziekenhuis; gestandaardiseerd risico voor een gemiddeld ziekenhuis.\n",
               "Band = 95%-interval (1000 trekkingen); curve alleen waar ondersteund (>= 20 pt en >= 3 events binnen \u00b11 \u00b0C). Stippellijn = laagste risico.\n",
               "Open grijze punten = geobserveerd % per graad (banden >= 20 pati\u00ebnten). Alleen pati\u00ebnten met circulatiestilstand; complete case.")
for (per in c("2018-2024", "2013-2024")) {
  cc <- u[u$periode == per, ]; ll <- lab[lab$periode == per, ]; oo <- o[o$periode == per, ]
  g <- ggplot(cc, aes(t, risico)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = BAND) + geom_line(colour = PINE, linewidth = 1.1) +
    geom_point(data = oo, aes(t, pct), inherit.aes = FALSE, colour = "grey50", shape = 21, size = 1.5) +
    geom_vline(data = ll, aes(xintercept = laagste), colour = PINE, linetype = 3) +
    geom_text(data = ll, aes(x = Inf, y = Inf, label = tekst), hjust = 1.02, vjust = 1.15, size = 2.4, colour = "grey25") +
    facet_wrap(~ uitkomst, ncol = 3, scales = "free_y") + coord_cartesian(xlim = c(17.7, 29.3), ylim = c(0, NA)) + scale_x_continuous(breaks = seq(18, 28, 2)) +
    labs(x = "Nadirtemperatuur (\u00b0C)", y = "Gestandaardiseerd risico (%)", title = sprintf("Risico versus nadirtemperatuur, %s (model 3)", per), caption = CAPU) + th
  sv(g, sprintf("figuur_ucurves_band_%s.png", per), 11, 13) }
cc <- u[u$uitkomst == "Operatieve sterfte", ]; cc$periode <- factor(cc$periode, c("2018-2024", "2013-2024")); ll <- lab[lab$uitkomst == "Operatieve sterfte", ]
g <- ggplot(cc, aes(t, risico, colour = periode, fill = periode)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, colour = NA) + geom_line(linewidth = 1.3) +
  geom_vline(data = ll, aes(xintercept = laagste, colour = factor(periode, levels(cc$periode))), linetype = 3, show.legend = FALSE) +
  scale_colour_manual(values = c("2018-2024" = PINE, "2013-2024" = LIGHT), name = NULL) + scale_fill_manual(values = c("2018-2024" = PINE, "2013-2024" = LIGHT), name = NULL) +
  scale_x_continuous(breaks = 18:29) + coord_cartesian(xlim = c(17.7, 29.3), ylim = c(0, NA)) +
  labs(x = "Nadirtemperatuur (\u00b0C)", y = "Gestandaardiseerd risico op operatieve sterfte (%)", title = "Operatieve sterfte versus nadirtemperatuur (model 3)",
       caption = paste0(paste(sprintf("%s: laagste %s \u00b0C; verband p %.3f, niet-lineair p %.3f; n %d, %d events", ll$periode, ll$laagste_tekst, ll$p_verband, ll$p_nietlin, ll$n, ll$events), collapse = "\n"),
                        "\nModel 3 (gemiddeld ziekenhuis); band = 95%-interval; curve alleen waar ondersteund.")) + th
sv(g, "figuur_ucurve_band_operatieve_sterfte.png", 8, 5.6)
# ---- within hospital: A ----
A0 <- rd("binnen_ziekenhuis_deelA.csv"); A0 <- A0[!is.na(A0$or), ]
for (per in unique(A0$periode)) { a <- A0[A0$periode == per, ]; a$uitkomst <- factor(a$uitkomst, NM)
la <- unique(a[, c("uitkomst", "n_events", "lineair_OR_per5C", "p_spline", "p_nietlin")])
la$tekst <- sprintf("%s\nOR per 5 \u00b0C warmer %s\nspline p %.3f; niet-lin. p %.3f", la$n_events, la$lineair_OR_per5C, la$p_spline, la$p_nietlin)
g <- ggplot(a, aes(afwijking, or)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = BAND) + geom_line(colour = PINE, linewidth = 1.1) + geom_hline(yintercept = 1, linetype = 2) +
  geom_text(data = la, aes(x = Inf, y = Inf, label = tekst), hjust = 1.02, vjust = 1.15, size = 2.5, colour = "grey25") +
  facet_wrap(~ uitkomst, ncol = 3) + scale_y_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8)) + scale_x_continuous(breaks = seq(-6, 6, 2)) +
  labs(x = "Nadirtemperatuur ten opzichte van het eigen ziekenhuisgemiddelde (\u00b0C; negatief = kouder dan gebruikelijk)", y = "OR (95%-BI), log-schaal",
       title = sprintf("Verband binnen ziekenhuizen (gepoold), %s", per),
       caption = "Spline van de afwijking van het eigen ziekenhuisgemiddelde; gecorrigeerd voor ziekenhuisgemiddelde, leeftijd, geslacht, EuroSCORE II, redo + random intercept.\nReferentie = eigen gemiddelde (afwijking 0). Alleen pati\u00ebnten met circulatiestilstand.") + th
sv(g, sprintf("figuur_binnen_ziekenhuis_%s.png", per), 11, 7.5) }
# ---- B: forest ----
POOL <- list("2018-2024" = "gepoold OR 0.79 (0.48-1.28), p 0.332; verschil in helling tussen ziekenhuizen LR p 0.304",
             "2013-2024" = "gepoold OR 0.79 (0.51-1.22), p 0.286; verschil in helling tussen ziekenhuizen LR p 0.749, SD helling 0.093 per \u00b0C")
for (per in names(POOL)) { b <- rd(sprintf("binnen_ziekenhuis_deelB_%s.csv", substr(per, 1, 4))); b$code <- factor(b$code, rev(sort(b$code)))
  g <- ggplot(b, aes(or5, code)) + geom_vline(xintercept = 1, linetype = 2) + geom_vline(xintercept = 0.79, colour = PINE, linetype = 3) +
    geom_segment(aes(x = lo, xend = hi, yend = code), colour = PINE) + geom_point(colour = PINE, size = 2.6) + scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4)) +
    labs(x = "OR operatieve sterfte per 5 \u00b0C warmer (95%-interval), log-schaal", y = "Ziekenhuis (willekeurige code)", title = sprintf("Helling per ziekenhuis, %s", per),
         caption = paste0("Random slope (1 + temperatuur | ziekenhuis); geshrinkte schattingen. Stippellijn = ", POOL[[per]], ".\nCodes willekeurig, alfabetische volgorde (codes verschillen niet tussen perioden).")) + th
  sv(g, sprintf("figuur_helling_per_ziekenhuis_%s.png", per), 7.5, 6) }
# ---- C: per hospital ----
for (per in c("2018-2024", "2013-2024")) {
  cc <- rd(sprintf("binnen_ziekenhuis_deelC_%s.csv", substr(per, 1, 4))); cc$pct <- 100 * cc$events / cc$n; cc$groep <- factor(cc$groep, c("<=20", "20.1-25", "25.1-30"))
  h <- cc[cc$code != "Alle", ]; al <- cc[cc$code == "Alle", ]; al <- al[order(al$groep), ]
  g <- ggplot(h, aes(groep, pct, group = code)) + geom_line(colour = "grey65") + geom_point(aes(size = n), shape = 21, colour = "grey45", fill = "white") +
    geom_line(data = al, aes(group = 1), colour = PINE, linewidth = 1.4) + geom_point(data = al, aes(group = 1), colour = PINE, size = 3) +
    scale_size_area(max_size = 6, name = "n") + scale_x_discrete(labels = c("\u226420", "20,1\u201325", "25,1\u201330")) +
    labs(x = "Nadirtemperatuur (\u00b0C)", y = "Operatieve sterfte (%)", title = sprintf("Operatieve sterfte per ziekenhuis en temperatuurgroep, %s", per),
         caption = paste0("Grijs = een ziekenhuis (alleen cellen met >= 10 pati\u00ebnten). Groen = alle ziekenhuizen samen: ",
                          paste(sprintf("%s %.1f%% (%d/%d)", c("\u226420", "20,1-25", "25,1-30"), al$pct, al$events, al$n), collapse = ", "), ".")) + th
  sv(g, sprintf("figuur_sterfte_per_ziekenhuis_%s.png", per), 8, 5.6) }
cat("Klaar\n")
