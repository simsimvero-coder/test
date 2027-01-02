# figuren_artikel3a_set2.R - figures from aggregated, transcribed myDRE output (no patient data). Non-acute, patients WITH circulatory arrest.
#  1. figuur_forest_modellen.png     : operative mortality 20-25 vs <=20 C and 25-30 vs 20-25 C in models M1-M8 (+/- duration), both periods
#                                       (95% CI as printed where available, otherwise reconstructed from OR and p (Wald), marked open)
#  2. figuur_risico_per_duur.png     : standardised absolute risk (%) versus arrest duration per outcome (risico_per_duur.csv)
#  3. figuur_4groepen.png            : observed outcomes per group DH <=20 / 20.1-24 / 24.1-28 / >28 C (replication study 3)
suppressMessages(library(ggplot2))
args <- commandArgs(trailingOnly = FALSE); here <- dirname(sub("--file=", "", args[grep("--file=", args)])); if (!length(here) || here == "") here <- "."
rd <- function(f) read.csv(file.path(here, f), check.names = FALSE, stringsAsFactors = FALSE)
PINE <- "#01796F"; LIGHT <- "#8FD19E"; PER <- c("2018-2024", "2013-2024"); COL <- c("2018-2024" = PINE, "2013-2024" = LIGHT)
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "top", legend.title = element_blank(),
        strip.text = element_text(face = "bold"), plot.caption = element_text(hjust = 0, size = 8, colour = "grey30"))
sv <- function(g, f, w, h) ggsave(file.path(here, f), g, width = w, height = h, dpi = 300, bg = "white")

# 1. forest
f <- rd("forest_modellen_operatieve_sterfte.csv")
z <- qnorm(1 - pmax(f$p_num, 1e-4) / 2); se <- abs(log(f$or)) / z
f$exact <- !is.na(f$lo_exact); f$lo <- ifelse(f$exact, f$lo_exact, exp(log(f$or) - 1.96 * se)); f$hi <- ifelse(f$exact, f$hi_exact, exp(log(f$or) + 1.96 * se))
ML <- c(M1 = "M1 geen correctie", M2 = "M2 EuroSCORE II", M3 = "M3 + leeftijd, geslacht", M4 = "M4 + redo", `M4+RI` = "M4 + random intercept",
        M5 = "M5 M4 + centrum vast", M6 = "M6 M3 + centrum vast", M7 = "M7 M3 + jaar", M8 = "M8 M7 + centrum vast")
f$model <- factor(ML[f$model], rev(ML)); f$periode <- factor(f$periode, PER); f$duur <- factor(f$duur, c("zonder duur", "+ duur"))
f$contrast <- factor(ifelse(f$contrast == "20-25 vs <=20", "20,1-25 vs \u226420 \u00b0C", "25,1-30 vs 20,1-25 \u00b0C"), c("20,1-25 vs \u226420 \u00b0C", "25,1-30 vs 20,1-25 \u00b0C"))
g <- ggplot(f, aes(or, model, colour = periode)) + geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, position = position_dodge(width = 0.6)) +
  geom_point(aes(shape = exact), position = position_dodge(width = 0.6), size = 2.2, fill = "white") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), labels = c(`TRUE` = "BI zoals geprint", `FALSE` = "BI herberekend uit OR en p")) +
  scale_colour_manual(values = COL) + scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8)) + facet_grid(duur ~ contrast) +
  labs(x = "OR operatieve sterfte (95%-BI), log-schaal", y = NULL, title = "Operatieve sterfte per temperatuurgroep in alle modellen (met stilstand)",
       caption = "Alleen patienten met circulatiestilstand, non-acuut. '+ duur' = model + duur stilstand per 10 min. Open punt: 95%-BI herberekend uit OR en p (Wald-benadering).") + th
sv(g, "figuur_forest_modellen.png", 11, 8)

# 2. absolute risk per duration
r <- rd("risico_per_duur.csv")
gr <- unique(r[, c("periode", "uitkomst", "n_events", "p_verband", "p_nietlin")]); gr <- merge(gr, data.frame(duur = seq(15, 95, 5)), by = NULL)
r <- merge(gr, r, all.x = TRUE); r <- r[order(r$periode, r$uitkomst, r$duur), ]   # missing durations as NA so the line breaks
r$periode <- factor(r$periode, PER)
NM <- c("Operatieve sterfte", "Ziekenhuissterfte", "30-dagensterfte", "Eenjaarssterfte", "Major complicatie", "Nierfalen", "Beroerte (elk)",
        "Beroerte met restverschijnselen", "Beademing >24 uur", "Bloeding/tamponade", "GI-complicatie", "Delier (vanaf 2022)")
r$uitkomst <- factor(r$uitkomst, NM)
lab <- unique(r[, c("periode", "uitkomst", "p_verband", "p_nietlin")])
lab <- do.call(rbind, lapply(split(lab, lab$uitkomst, drop = TRUE), function(q) data.frame(uitkomst = q$uitkomst[1],
  tekst = paste(sprintf("%s: p %s, niet-lin. %s", q$periode, q$p_verband, q$p_nietlin), collapse = "\n"))))
g <- ggplot(r, aes(duur, risico, colour = periode, fill = periode)) + geom_ribbon(aes(ymin = lo, ymax = hi, group = periode), alpha = 0.18, colour = NA) +
  geom_line(aes(group = periode), linewidth = 1) + geom_point(size = 1) +
  geom_text(data = lab, aes(x = 14, y = Inf, label = tekst), inherit.aes = FALSE, hjust = 0, vjust = 1.2, size = 2.3, colour = "grey25") +
  facet_wrap(~ uitkomst, ncol = 3, scales = "free_y") + coord_cartesian(ylim = c(0, NA)) + scale_x_continuous(breaks = seq(15, 95, 15)) +
  scale_colour_manual(values = COL) + scale_fill_manual(values = COL) +
  labs(x = "Duur circulatiestilstand (min)", y = "Gestandaardiseerd risico (%) met 95%-band", title = "Absoluut risico versus duur circulatiestilstand",
       caption = "Duur (spline) + temperatuur (spline) + leeftijd, geslacht, EuroSCORE II + random intercept ziekenhuis; gemiddeld ziekenhuis. Alleen P5-P95 en ondersteunde waarden.\nAlleen patienten met circulatiestilstand, non-acuut. Onderbrekingen = te weinig events rond die duur.") + th
sv(g, "figuur_risico_per_duur.png", 11, 13)

# 3. four groups (replication study 3), observed %
G <- c("\u226420", "20,1-24", "24,1-28", ">28")
q <- data.frame(periode = rep(PER, each = 20), uitkomst = rep(rep(c("Operatieve sterfte", "Nierfalen", "Beroerte (elk)", "Beademing >24 uur", "Delier (vanaf 2022)"), each = 4), 2),
  groep = rep(G, 10), pct = c(7.4, 3.3, 7.8, 5.4, 8.2, 4.6, 5.9, 5.6, 6.7, 9.7, 10.3, 10.8, 7.1, 9.1, 18.4, 18.9, 25.0, 11.4, 5.3, 16.7,
                               7.1, 5.2, 7.7, 5.0, 7.7, 4.6, 5.0, 7.7, 6.8, 9.3, 10.7, 10.0, 8.0, 11.1, 19.4, 17.5, 25.0, 11.4, 5.3, 16.7),
  n = c(rep(c(270, 329, 321, 37), 4), 36, 79, 95, 12, rep(c(340, 461, 418, 40), 4), 36, 79, 95, 12))
q$groep <- factor(q$groep, G); q$periode <- factor(q$periode, PER); q$uitkomst <- factor(q$uitkomst, unique(q$uitkomst))
pv <- data.frame(uitkomst = factor(levels(q$uitkomst), levels(q$uitkomst)), tekst = c("p .054 | .501", "p .351 | .213", "p .397 | .313", "p <.001 | <.001", "p .016 | .012"))
g <- ggplot(q, aes(groep, pct, fill = periode)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = sprintf("%.1f", pct)), position = position_dodge(width = 0.8), vjust = -0.3, size = 2.5) +
  geom_text(data = pv, aes(x = 0.6, y = Inf, label = tekst), inherit.aes = FALSE, hjust = 0, vjust = 1.3, size = 2.7, colour = "grey25") +
  facet_wrap(~ uitkomst, ncol = 5, scales = "free_y") + scale_y_continuous(expand = expansion(mult = c(0, 0.2))) + scale_fill_manual(values = COL) +
  labs(x = "Nadirtemperatuur (\u00b0C)", y = "Geobserveerd (%)", title = "Uitkomsten per temperatuurgroep (ruw)",
       caption = "Alleen patienten met circulatiestilstand, non-acuut. p = chi-kwadraat/Fisher over 4 groepen (2018-2024 | 2013-2024). n per groep 2018-2024: 270/329/321/37; 2013-2024: 340/461/418/40 (delier: 36/79/95/12, alleen vanaf 2022).") + th
sv(g, "figuur_4groepen.png", 13, 4.8)
cat("Klaar\n")
