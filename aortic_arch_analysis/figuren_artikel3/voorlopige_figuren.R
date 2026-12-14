# Provisional figures for paper 3, drawn from aggregated results (main model: centre fixed effect + CR2)
# transcribed from the R output of artikel3_mediatie_curven.R (run of 14 December 2026).
# No patient-level data. Final figures: artikel3_figuren.R in myDRE (reads the CSV output directly).
suppressMessages({ library(data.table); library(ggplot2) })
PINE <- "#0A7353"; LIGHT <- "#8FCDB4"; INK <- "#1F2A2E"; GRID <- "#E3E8E6"; GREY <- "#7F8C8D"
POP <- c("Isolated, acute, 2013-24", "Isolated, non-acute, 2013-24", "All arch, acute, 2013-24", "All arch, non-acute, 2013-24",
         "Isolated, acute, 2018-24", "Isolated, non-acute, 2018-24", "All arch, acute, 2018-24", "All arch, non-acute, 2018-24")
th <- theme_minimal(base_size = 8.5, base_family = "DejaVu Sans") +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
        strip.text = element_text(face = "bold", colour = INK, hjust = 0), axis.text = element_text(colour = INK),
        legend.position = "bottom", legend.title = element_blank(), plot.margin = margin(6, 8, 6, 6))
logx <- function(lim, br) list(scale_x_log10(breaks = br, labels = format(br, drop0trailing = TRUE)), coord_cartesian(xlim = lim, clip = "off"))
sv <- function(p, n, w, h) ggsave(file.path("figuren_artikel3", paste0(n, ".png")), p, width = w, height = h, dpi = 300, bg = "white", device = ragg::agg_png)
rd <- function(txt) fread(text = txt, header = FALSE, sep = ";")
setwd(if (dir.exists("figuren_artikel3")) "." else "..")

# ---- Figure A: arrest duration groups (>60 and 31-60 vs <=30 min) ------------------------------------
dg <- rd("
In-hospital mortality;1;1.67;0.91;3.06;.089;2.46;1.26;4.80;.012
In-hospital mortality;2;0.90;0.34;2.40;.825;2.30;0.99;5.33;.052
In-hospital mortality;3;1.47;0.83;2.58;.167;2.29;1.22;4.29;.013
In-hospital mortality;4;1.14;0.42;3.11;.783;2.54;1.19;5.39;.019
In-hospital mortality;5;1.74;0.97;3.11;.062;2.42;1.26;4.66;.012
In-hospital mortality;6;1.20;0.20;7.02;.829;2.27;0.67;7.69;.173
In-hospital mortality;7;1.47;0.89;2.43;.122;2.24;1.30;3.85;.007
In-hospital mortality;8;1.41;0.31;6.40;.637;2.79;0.96;8.12;.059
One-year mortality;1;1.53;0.83;2.81;.155;2.64;1.41;4.97;.005
One-year mortality;2;1.14;0.52;2.51;.729;2.06;0.95;4.49;.066
One-year mortality;3;1.38;0.78;2.45;.251;2.45;1.37;4.40;.005
One-year mortality;4;1.11;0.48;2.57;.799;2.49;1.40;4.42;.004
One-year mortality;5;1.54;0.73;3.23;.232;2.73;1.24;5.99;.016
One-year mortality;6;1.42;0.50;4.04;.479;1.82;0.60;5.45;.264
One-year mortality;7;1.37;0.74;2.55;.290;2.49;1.36;4.57;.006
One-year mortality;8;1.31;0.45;3.77;.594;2.50;1.28;4.89;.011
Renal failure;1;1.00;0.58;1.72;.992;1.64;0.89;3.02;.105
Renal failure;2;1.35;0.28;6.43;.689;2.90;0.90;9.30;.070
Renal failure;3;0.99;0.62;1.59;.968;1.58;0.93;2.68;.083
Renal failure;4;1.44;0.57;3.60;.410;2.64;1.26;5.53;.014
Renal failure;5;0.86;0.48;1.55;.594;1.74;0.93;3.25;.081
Renal failure;6;1.25;0.27;5.77;.756;2.04;0.35;11.81;.399
Renal failure;7;0.87;0.52;1.46;.586;1.65;0.94;2.88;.077
Renal failure;8;1.69;0.68;4.23;.240;2.65;1.23;5.73;.017
Ventilation >24 h;1;1.93;1.06;3.53;.034;2.53;1.30;4.91;.009
Ventilation >24 h;2;3.15;1.52;6.54;.005;5.61;2.86;11.03;<.001
Ventilation >24 h;3;1.80;1.14;2.86;.016;2.25;1.34;3.76;.005
Ventilation >24 h;4;2.21;0.93;5.28;.070;4.44;1.93;10.22;.002
Ventilation >24 h;5;1.82;0.99;3.34;.054;2.93;1.57;5.48;.002
Ventilation >24 h;6;5.31;2.20;12.84;.001;7.20;2.46;21.04;.001
Ventilation >24 h;7;1.76;1.13;2.73;.016;2.58;1.61;4.12;<.001
Ventilation >24 h;8;3.82;1.07;13.67;.041;7.03;2.29;21.61;.002
")
setnames(dg, c("out", "pop", "o1", "l1", "h1", "p1", "o2", "l2", "h2", "p2"))
dA <- rbind(dg[, .(out, pop, grp = "31-60 vs ≤30 min", OR = o1, lo = l1, hi = h1, p = as.character(p1))],
            dg[, .(out, pop, grp = ">60 vs ≤30 min", OR = o2, lo = l2, hi = h2, p = as.character(p2))])
dA[, `:=`(pop = factor(POP[pop], rev(POP)), out = factor(out, unique(dg$out)), grp = factor(grp, c(">60 vs ≤30 min", "31-60 vs ≤30 min")))]
pA <- ggplot(dA, aes(OR, pop, colour = grp)) + geom_vline(xintercept = 1, colour = INK, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.55, position = position_dodge(0.6)) +
  geom_point(shape = 15, size = 1.8, position = position_dodge(0.6)) +
  scale_colour_manual(values = c(PINE, LIGHT), breaks = c(">60 vs ≤30 min", "31-60 vs ≤30 min")) +
  logx(c(0.2, 22), c(0.25, 0.5, 1, 2, 4, 8, 16)) + facet_wrap(~ out, ncol = 2) +
  labs(x = "Odds ratio, adjusted within centre (log scale)", y = NULL) + th
sv(pA, "voorlopig_A_duurgroepen", 7.2, 6.2)

# ---- Figure B: nadir temperature, coldest degree vs 24 C ---------------------------------------------
tb <- rd("
In-hospital mortality;1;17;1.04;0.46;2.34;.697
In-hospital mortality;2;18;3.38;1.11;10.25;.152
In-hospital mortality;3;17;1.16;0.60;2.23;.658
In-hospital mortality;4;18;2.52;0.95;6.63;.208
In-hospital mortality;5;18;1.46;0.68;3.09;.417
In-hospital mortality;6;18;2.69;0.67;10.88;.316
In-hospital mortality;7;18;1.56;0.84;2.88;.365
In-hospital mortality;8;18;2.15;0.59;7.86;.188
One-year mortality;1;17;1.56;1.07;2.27;.016
One-year mortality;2;18;1.92;0.85;4.30;.460
One-year mortality;3;17;1.61;1.10;2.35;.024
One-year mortality;4;18;1.45;0.81;2.59;.234
One-year mortality;5;18;2.31;1.57;3.40;<.001
One-year mortality;6;18;1.61;0.70;3.70;.492
One-year mortality;7;18;2.22;1.55;3.17;<.001
One-year mortality;8;18;1.37;0.67;2.77;.059
Renal failure;1;17;0.88;0.38;2.06;.899
Renal failure;2;18;2.36;0.89;6.26;<.001
Renal failure;3;17;1.02;0.52;2.00;.999
Renal failure;4;18;1.97;0.80;4.88;.004
Renal failure;5;18;1.17;0.61;2.25;.577
Renal failure;6;18;4.51;1.94;10.47;.002
Renal failure;7;18;1.33;0.77;2.31;.706
Renal failure;8;18;2.01;0.81;4.99;.001
")
setnames(tb, c("out", "pop", "x", "OR", "lo", "hi", "p"))
tb[, `:=`(lab = sprintf("%d °C vs 24 °C; p curve %s", x, p), acute = fifelse(pop %% 2 == 1, "Acute", "Non-acute"),
          pop = factor(POP[pop], rev(POP)), out = factor(out, unique(out)))]
pB <- ggplot(tb, aes(OR, pop, colour = acute)) + geom_vline(xintercept = 1, colour = INK, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.55) + geom_point(shape = 15, size = 1.9) +
  geom_text(aes(x = 19, label = lab), hjust = 0, size = 2.3, colour = INK, family = "DejaVu Sans") +
  scale_colour_manual(values = c(Acute = GREY, `Non-acute` = PINE)) + logx(c(0.3, 16), c(0.5, 1, 2, 4, 8)) +
  facet_wrap(~ out, ncol = 1) + labs(x = "Odds ratio for the coldest degree vs 24 °C, adjusted within centre (log scale)", y = NULL) +
  th + theme(plot.margin = margin(6, 120, 6, 6))
sv(pB, "voorlopig_B_temperatuur", 7.2, 6.4)

# ---- Figure C: the two consistent strategy contrasts ----------------------------------------------
sc <- rd("
Non-acute, renal failure: arrest ≤20 °C vs no arrest >20 °C;Isolated, 2013-24 (main);4.90;1.32;18.12;.021;14/248 vs 3/154
Non-acute, renal failure: arrest ≤20 °C vs no arrest >20 °C;All arch, 2013-24;6.09;2.47;14.98;<.001;20/288 vs 3/181
Non-acute, renal failure: arrest ≤20 °C vs no arrest >20 °C;Isolated, 2018-24;10.85;1.40;84.35;.026;14/219 vs 2/92
Non-acute, renal failure: arrest ≤20 °C vs no arrest >20 °C;All arch, 2018-24;7.31;1.27;42.00;.029;18/255 vs 2/105
Acute, stroke with deficit: arrest ≤20 °C vs arrest >28 °C;Isolated, 2013-24 (main);0.33;0.21;0.52;<.001;34/375 vs 8/35
Acute, stroke with deficit: arrest ≤20 °C vs arrest >28 °C;All arch, 2013-24;0.30;0.16;0.54;<.001;37/402 vs 9/38
Acute, stroke with deficit: arrest ≤20 °C vs arrest >28 °C;Isolated, 2018-24;0.37;0.20;0.68;.003;29/334 vs 6/29
Acute, stroke with deficit: arrest ≤20 °C vs arrest >28 °C;All arch, 2018-24;0.32;0.15;0.70;.007;32/360 vs 7/31
")
setnames(sc, c("panel", "pop", "OR", "lo", "hi", "p", "ab"))
sc[, `:=`(panel = factor(panel, unique(panel)), pop = factor(pop, rev(unique(pop))),
          lab = sprintf("%.2f (%.2f-%.2f)   p%s   %s", OR, lo, hi, ifelse(p == "<.001", "<.001", paste0("=", p)), ab))]
pC <- ggplot(sc, aes(OR, pop)) + geom_vline(xintercept = 1, colour = INK, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6, colour = PINE) + geom_point(shape = 15, size = 2.3, colour = PINE) +
  geom_text(aes(x = 110, label = lab), hjust = 0, size = 2.4, colour = INK, family = "DejaVu Sans") +
  logx(c(0.1, 100), c(0.1, 0.25, 0.5, 1, 2, 4, 10, 25, 50)) + facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  labs(x = "Odds ratio, adjusted within centre (log scale)", y = NULL) + th + theme(plot.margin = margin(6, 175, 6, 6))
sv(pC, "voorlopig_C_strategie", 7.2, 3.8)

# ---- Figure D: mediation, non-acute (within centre, centre bootstrap) ------------------------------
md <- rd("
Isolated;In-hospital;Arrest duration;4.7;-1.3;10.0;1.3;0.3;3.5
Isolated;In-hospital;Renal failure;5.7;-0.9;12.2;1.3;-1.0;2.2
Isolated;In-hospital;Re-intervention for bleeding;4.9;-1.2;16.5;1.7;0.2;6.9
Isolated;30-day;Arrest duration;4.4;-2.4;8.7;1.0;0.2;3.4
Isolated;30-day;Renal failure;5.5;-0.9;10.6;1.5;-0.3;2.7
Isolated;30-day;Re-intervention for bleeding;4.4;-1.9;15.1;1.8;0.3;6.3
Isolated;One-year;Arrest duration;5.5;-2.3;10.6;1.6;-0.1;2.5
Isolated;One-year;Renal failure;6.1;-3.4;10.6;1.2;-0.2;2.2
Isolated;One-year;Re-intervention for bleeding;5.5;-3.1;11.1;1.8;0.2;5.6
All arch;In-hospital;Arrest duration;4.1;-2.1;10.9;0.7;0.0;2.8
All arch;In-hospital;Renal failure;4.2;-2.3;15.7;1.1;-0.0;2.3
All arch;In-hospital;Re-intervention for bleeding;3.2;-2.7;17.6;1.3;0.1;5.0
All arch;30-day;Arrest duration;3.9;-0.5;8.2;0.6;-0.1;2.7
All arch;30-day;Renal failure;4.0;-1.1;12.0;1.0;-0.0;2.4
All arch;30-day;Re-intervention for bleeding;3.1;-2.3;12.2;1.3;0.1;4.8
All arch;One-year;Arrest duration;4.1;-5.2;9.1;1.3;-0.1;2.2
All arch;One-year;Renal failure;4.3;-2.5;9.9;1.1;0.0;2.6
All arch;One-year;Re-intervention for bleeding;3.9;-6.3;10.2;1.3;-0.1;4.2
")
setnames(md, c("pop", "out", "med", "t", "tl", "th", "i", "il", "ih"))
dD <- rbind(md[, .(pop, out, med, eff = "Total effect", est = t, lo = tl, hi = th)], md[, .(pop, out, med, eff = "Indirect effect via mediator", est = i, lo = il, hi = ih)])
dD[, `:=`(pop = factor(paste(pop, "arch operations"), c("Isolated arch operations", "All arch arch operations")),
          out = factor(paste(out, "mortality"), paste(c("In-hospital", "30-day", "One-year"), "mortality")),
          med = factor(med, rev(unique(md$med))), eff = factor(eff, c("Total effect", "Indirect effect via mediator")))]
levels(dD$pop) <- c("Isolated arch operations", "All arch operations")
pD <- ggplot(dD, aes(est, med, colour = eff)) + geom_vline(xintercept = 0, colour = INK, linewidth = 0.35) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.55, position = position_dodge(0.55)) +
  geom_point(shape = 15, size = 1.9, position = position_dodge(0.55)) +
  scale_colour_manual(values = c(GREY, PINE), breaks = levels(dD$eff)) + scale_x_continuous(breaks = seq(-5, 15, 5)) + facet_grid(pop ~ out) +
  labs(x = "Risk difference, deep hypothermia (≤20 °C) vs warmer, percentage points\n(non-acute; within centre; 95% CI by centre bootstrap)", y = NULL) +
  th + theme(panel.grid.major.y = element_blank())
sv(pD, "voorlopig_D_mediatie", 7.2, 4.4)
cat("klaar\n")
