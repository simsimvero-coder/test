# figuur_duur_x_temperatuur.R - figures per outcome from aggregated output of artikel3a_duur_en_temperatuur.R (deel 2; myDRE 01-01-2027),
# transcribed from the console. Patients WITH circulatory arrest only. Adjustment: age, sex, EuroSCORE II + temperature (spline).
#   model_B_lokaal.csv     : local OR per 10 min longer around 20-90 min (duration spline, random intercept; only P5-P95 and supported)
#   model_C_duur_x_temp.csv: OR per 10 min longer at 18-28 C (duration x temperature spline, random intercept) + subset point estimates
# Output: figuur_duur_temp_<uitkomst>.png (panel A duration, panel B temperature) and figuur_model_C_alle_uitkomsten.png.
suppressMessages({ library(ggplot2); library(patchwork) })
args <- commandArgs(trailingOnly = FALSE); here <- dirname(sub("--file=", "", args[grep("--file=", args)])); if (!length(here) || here == "") here <- "."
B <- read.csv(file.path(here, "model_B_lokaal.csv"), stringsAsFactors = FALSE); C <- read.csv(file.path(here, "model_C_duur_x_temp.csv"), stringsAsFactors = FALSE)
NM <- c("Operatieve sterfte", "Ziekenhuissterfte", "30-dagensterfte", "Eenjaarssterfte", "Major complicatie", "Nierfalen", "Beroerte (elk)",
        "Beroerte met restverschijnselen", "Beademing >24 uur", "Bloeding/tamponade", "GI-complicatie", "Delier (vanaf 2022)")
PER <- c("2018-2024", "2013-2024"); COL <- c("2018-2024" = "#01796F", "2013-2024" = "#8FD19E")
B$periode <- factor(B$periode, PER); C$periode <- factor(C$periode, PER)
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "top", legend.title = element_blank(),
                                           plot.title = element_text(face = "bold", size = 11), plot.caption = element_text(hjust = 0, size = 8, colour = "grey30"))
fp <- function(p) sub("^0", "", sprintf("%.3f", p))
ylog <- function(lim) scale_y_log10(breaks = c(0.5, 0.75, 1, 1.25, 1.5, 2, 3), limits = lim)
for (u in NM) {
  b <- B[B$uitkomst == u, ]; cc <- C[C$uitkomst == u, ]
  lim <- range(c(b$lo, b$hi, cc$lo, cc$hi, cc$subset_or, 0.9, 1.1), na.rm = TRUE)
  pb <- unique(b[, c("periode", "p_verband", "p_nietlin")]); pc <- unique(cc[, c("periode", "p_int_RI", "p_int_FE", "p_int_subset")])
  gA <- ggplot(b, aes(duur, or, colour = periode)) + geom_hline(yintercept = 1, linetype = 2, colour = "grey40") +
    geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 4), size = 0.35) +
    geom_line(aes(group = periode), position = position_dodge(width = 4), linewidth = 0.6) +
    scale_colour_manual(values = COL, drop = FALSE) + scale_x_continuous(breaks = c(20, 30, 40, 50, 60, 75, 90), limits = c(15, 95)) + ylog(lim) +
    labs(title = "A. Effect van 10 min langere stilstand, naar duur", x = "Duur circulatiestilstand (min)", y = "OR per 10 min langer (95%-BI), log-schaal",
         caption = paste0("Duur als spline (3 knopen); alleen P5-P95 en ondersteunde waarden.\n",
                          paste(sprintf("%s: verband p %s, niet-lineair p %s", pb$periode, pb$p_verband, pb$p_nietlin), collapse = "\n"))) + th
  gB <- ggplot(cc, aes(t, or, colour = periode, fill = periode)) + geom_hline(yintercept = 1, linetype = 2, colour = "grey40") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) + geom_line(linewidth = 1.1) + geom_point(size = 1.8) +
    geom_line(aes(y = subset_or), linetype = 3, linewidth = 0.8) +
    scale_colour_manual(values = COL, drop = FALSE) + scale_fill_manual(values = COL, drop = FALSE) + scale_x_continuous(breaks = seq(18, 28, 2)) + ylog(lim) +
    labs(title = "B. Effect van 10 min langere stilstand, naar nadirtemperatuur", x = "Nadirtemperatuur (\u00b0C)", y = "OR per 10 min langer (95%-BI), log-schaal",
         caption = paste0("Duur (lineair) x temperatuur (spline). Stippellijn = subset (ziekenhuizen met meerdere temperaturen).\n",
                          paste(sprintf("%s: interactie p %s (RI), %s (vast centrum), %s (subset)", pc$periode, fp(pc$p_int_RI), fp(pc$p_int_FE), fp(pc$p_int_subset)), collapse = "\n"))) + th
  g <- (gA | gB) + plot_annotation(title = paste0(u, " \u2014 duur circulatiestilstand en nadirtemperatuur"),
    subtitle = "Alleen pati\u00ebnten met circulatiestilstand; leeftijd, geslacht, EuroSCORE II, temperatuur + random intercept ziekenhuis",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.subtitle = element_text(size = 10, colour = "grey30")))
  f <- paste0("figuur_duur_temp_", gsub("[^a-z0-9]+", "_", tolower(sub(" \\(.*", "", u))), ".png")
  ggsave(file.path(here, f), g, width = 13, height = 5.8, dpi = 300, bg = "white") }
C$uitkomst <- factor(C$uitkomst, NM)
lab <- unique(C[, c("periode", "uitkomst", "p_int_RI", "p_int_subset")])
lab <- do.call(rbind, lapply(split(lab, lab$uitkomst, drop = TRUE), function(z) data.frame(uitkomst = z$uitkomst[1],
  tekst = paste(sprintf("%s: p %s (subset %s)", z$periode, fp(z$p_int_RI), fp(z$p_int_subset)), collapse = "\n"))))
g <- ggplot(C, aes(t, or, colour = periode, fill = periode)) + geom_hline(yintercept = 1, linetype = 2, colour = "grey40") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 1) + geom_point(size = 1.3) +
  geom_text(data = lab, aes(x = 17.6, y = Inf, label = tekst), inherit.aes = FALSE, hjust = 0, vjust = 1.2, size = 2.4, colour = "grey25") +
  facet_wrap(~ uitkomst, ncol = 3) + scale_y_log10(breaks = c(0.5, 0.75, 1, 1.25, 1.5, 2)) + scale_x_continuous(breaks = seq(18, 28, 2)) +
  scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
  labs(x = "Nadirtemperatuur (\u00b0C)", y = "OR per 10 min langere stilstand (95%-BI), log-schaal",
       title = "Neemt het risico van langere circulatiestilstand bij elke nadirtemperatuur in dezelfde mate toe?",
       caption = "Model C: duur (lineair) x temperatuur (spline) + leeftijd, geslacht, EuroSCORE II + random intercept ziekenhuis. p = interactie duur x temperatuur.\nAlleen pati\u00ebnten met circulatiestilstand. Vlakke lijn = duur weegt bij elke temperatuur even zwaar.") +
  th + theme(strip.text = element_text(face = "bold"))
ggsave(file.path(here, "figuur_model_C_alle_uitkomsten.png"), g, width = 11, height = 13, dpi = 300, bg = "white")
cat("Klaar\n")
