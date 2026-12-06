# D12 los: draai dit NA het hoofdscript (dat moet in dezelfde R-sessie al gedraaid hebben)
if (!exists("dc")) stop("Draai eerst analyse_definitief_myocardschade.R in deze R-sessie, daarna dit bestand.")
suppressMessages({library(dplyr); library(broom); library(emmeans); library(ggplot2)})
cat("\n>> D12. Voordeel naar pomptijd ...\n"); flush.console()
dc$ecc60 <- dc$ecc_duur / 60
tgr <- quantile(dc$ecc_duur, c(1/3, 2/3), na.rm = TRUE)
dc$ecc_derde <- cut(dc$ecc_duur, c(-Inf, tgr, Inf),
  labels = c(sprintf("kortste derde (<%.0f min)", tgr[1]), sprintf("middelste derde (%.0f-%.0f min)", tgr[1], tgr[2]),
             sprintf("langste derde (>=%.0f min)", tgr[2])), right = FALSE)
d12_uitk <- list(
  list(u = "LVEF-verandering (pp)", y = "delta_lvef", x = c("pre_lvef", "tdub", "es2", "bijk"), lg = FALSE),
  list(u = "piek CK (ratio KH/CP)", y = "log_post_ck", x = c("es2", "bijk"), lg = TRUE),
  list(u = "piek CK-MB (ratio KH/CP)", y = "log_post_ck_mb", x = c("es2", "bijk"), lg = TRUE))
res_D12a <- list(); res_D12b <- list(); res_D12c <- list(); fig12 <- NULL
for (def in c("ITT", "AT")) {
  tv <- definities[[def]]
  # beschrijving per derde
  d0 <- dc[!is.na(dc[[tv]]) & !is.na(dc$ecc_derde), ]; d0$tech <- d0[[tv]]
  res_D12c[[def]] <- as.data.frame(d0 %>% group_by(ecc_derde, tech) %>% summarise(n = n(), pomptijd = mq(ecc_duur),
    klemtijd = mq(aox_duur), es2 = mq(es2), bijkomend = sum(bijk, na.rm = TRUE), n_echo = sum(!is.na(delta_lvef)),
    lvef_verandering = mq(delta_lvef), piek_ck = mq(post_ck), composiet = sum(composiet, na.rm = TRUE),
    dood30 = sum(dood30_i, na.rm = TRUE), .groups = "drop") %>% mutate(definitie = def, .before = 1))
  for (s in d12_uitk) {
    if (!s$y %in% names(dc)) next
    tf <- if (s$lg) exp else identity
    dd <- dc[complete.cases(dc[, c(s$y, s$x, "ecc60", "ecc_derde", tv)]), ]; dd$tech <- dd[[tv]]
    # a) per derde
    for (lv in levels(dd$ecc_derde)) {
      d1 <- dd[dd$ecc_derde == lv, ]; nt <- table(d1$tech)
      rij <- tibble(definitie = def, uitkomst = s$u, pomptijd = lv, n_cp = nt[["cardioplegie"]], n_kh = nt[["kloppend_hart"]],
                    effect_KH = NA_real_, ci_laag = NA_real_, ci_hoog = NA_real_, p = NA_real_)
      if (min(nt) >= 5) {
        t <- tidy(lm(as.formula(paste(s$y, "~ tech +", paste(s$x, collapse = " + "))), d1), conf.int = TRUE) %>% filter(term == kk)
        rij$effect_KH <- tf(t$estimate); rij$ci_laag <- tf(t$conf.low); rij$ci_hoog <- tf(t$conf.high); rij$p <- t$p.value }
      res_D12a[[length(res_D12a) + 1]] <- rij
    }
    # b) doorlopend: interactie techniek x pomptijd
    m <- lm(as.formula(paste(s$y, "~ tech * ecc60 +", paste(s$x, collapse = " + "))), dd)
    pint <- tidy(m) %>% filter(term == "techkloppend_hart:ecc60") %>% pull(p.value)
    rng <- range(dd$ecc60[dd$tech == "kloppend_hart"])
    pts <- c(3, 4, 5, 6); pts <- pts[pts >= rng[1] - 0.25 & pts <= rng[2] + 0.25]
    ct <- as.data.frame(summary(contrast(emmeans(m, ~ tech | ecc60, at = list(ecc60 = pts)), "revpairwise"), infer = TRUE))
    res_D12b[[length(res_D12b) + 1]] <- tibble(definitie = def, uitkomst = s$u, n = nrow(dd),
      pomptijd_min = ct$ecc60 * 60, effect_KH = tf(ct$estimate), ci_laag = tf(ct$lower.CL), ci_hoog = tf(ct$upper.CL),
      p = ct$p.value, p_interactie_techniek_x_pomptijd = pint)
    # figuurdata (ITT, LVEF en CK): effect KH over het hele bereik van pomptijd met KH-patiënten
    if (def == "ITT" && s$y %in% c("delta_lvef", "log_post_ck")) {
      g <- seq(rng[1], rng[2], length.out = 40)
      cg <- as.data.frame(summary(contrast(emmeans(m, ~ tech | ecc60, at = list(ecc60 = g)), "revpairwise"), infer = TRUE))
      fig12 <- bind_rows(fig12, tibble(uitkomst = s$u, pomptijd = cg$ecc60 * 60, effect = tf(cg$estimate),
                                       laag = tf(cg$lower.CL), hoog = tf(cg$upper.CL), log = s$lg, p_int = pint))
    }
  }
}
tab_D12a <- bind_rows(res_D12a); tab_D12b <- bind_rows(res_D12b); tab_D12c <- bind_rows(res_D12c)
schrijf(tab_D12a, "D12a_voordeel_per_derde_pomptijd"); schrijf(tab_D12b, "D12b_voordeel_vs_pomptijd_doorlopend")
schrijf(tab_D12c, "D12c_beschrijving_per_derde_pomptijd")
if (!is.null(fig12)) {
  mk <- function(u, ylab, ref, lg) {
    fd <- fig12 %>% filter(uitkomst == u)
    p <- ggplot(fd, aes(pomptijd, effect)) + geom_hline(yintercept = ref, linetype = 2, colour = "grey50") +
      geom_ribbon(aes(ymin = laag, ymax = hoog), fill = "#2166AC", alpha = .15) + geom_line(colour = "#2166AC", linewidth = 1) +
      geom_rug(data = dc %>% filter(!is.na(tech_itt), !is.na(ecc_duur)), aes(x = ecc_duur, colour = tech_itt), inherit.aes = FALSE,
               sides = "b", alpha = .6) + scale_colour_manual(values = kl, labels = lab) +
      labs(x = "Cardiopulmonary bypass time (min)", y = ylab,
           subtitle = sprintf("Interaction technique x bypass time: p = %.3f", fd$p_int[1])) + basis
    if (lg) p <- p + scale_y_log10()
    p }
  f12a <- mk("LVEF-verandering (pp)", "Adjusted difference in LVEF change,\nbeating heart minus cardioplegia (pp)", 0, FALSE) + labs(title = "A")
  f12b <- mk("piek CK (ratio KH/CP)", "Ratio of peak CK,\nbeating heart / cardioplegia (log scale)", 1, TRUE) + labs(title = "B")
  pdf(file.path(out_dir, "fig_D12_voordeel_vs_pomptijd.pdf"), width = 7, height = 5.5); print(f12a); print(f12b); dev.off()
  ggsave(file.path(out_dir, "fig_D12A_voordeel_LVEF_vs_pomptijd.png"), f12a, width = 7, height = 5.5, dpi = 300)
  ggsave(file.path(out_dir, "fig_D12B_voordeel_CK_vs_pomptijd.png"), f12b, width = 7, height = 5.5, dpi = 300)
}

###############################################################################
# TONEN
###############################################################################
toon(tab_M0, "D0. Omgezette patiënten vs kloppend hart zoals bedoeld")
toon(tab_D1, "D1. Tabel 1 per toegewezen techniek (ITT)")
toon(tab_D2, "D2. Piek-biomarkers (48 u) per techniek; ratio = kloppend hart / cardioplegie (alleen bij >= 10 metingen per groep)")
toon(tab_D3, "D3. Effect per 30 min klemtijd, per techniek")
toon(tab_D4, "D4. LVEF-verandering per techniek (procentpunten, TTE op ref-dag)")
toon(tab_D4b, "D4b. Nieuwe LV-dysfunctie (LVEF >=50 -> <50%)")
toon(tab_D5, "D5. Piek-biomarkers vs LVEF-verandering (Spearman rho; of procentpunten per verdubbeling)")
toon(tab_D5b, "D5b. Piek-biomarkers vs nieuwe LV-dysfunctie (OR per verdubbeling, Firth, ES2)")
toon(tab_D6, "D6. Gevoeligheidsanalyses LVEF (verschil KH-CP en klemtijd-helling per 30 min)")
toon(tab_D7, "D7. VERKENNEND: per subgroep pre-op LVEF (LVEF-verandering per techniek; klemtijd-helling per 30 min voor LVEF en CK)")
toon(tab_D7b, "D7b. Verschilt het techniekeffect bij lage vs normale pre-op LVEF? (interactie)")
cat("\nLET OP D7: kleine aantallen; alleen beschrijvend/hypothese-genererend.\n")
toon(tab_D8, "D8. Bijkomende procedures: gecorrigeerd, alleen geïsoleerde boog, alleen boog + CABG/klep (klemtijd-hellingen per 30 min; CK als ratio)")
toon(tab_D8b, "D8b. Interactie techniek x bijkomende procedure (verschilt het techniekeffect tussen geïsoleerde boog en boog + CABG/klep?)")
toon(tab_D12c, "D12c. FOCUS: beschrijving per derde van de pomptijd en techniek")
toon(tab_D12a, "D12a. FOCUS: effect kloppend hart per derde van de pomptijd (LVEF in pp; CK/CK-MB als ratio)")
toon(tab_D12b, "D12b. FOCUS: effect kloppend hart bij 180-360 min pomptijd + p-interactie techniek x pomptijd")
cat("\nFiguur D12 (voordeel kloppend hart tegen pomptijd): fig_D12A/B in de outputmap.\n")
