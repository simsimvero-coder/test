# ---- module: cerebral perfusion (ACP/SCP) and temperature, acute 2018-2021 (artikel 3b) ----
acp_run <- function(p0, p1) {
  need <- c("sacp_cat", "sacp_group"); if (!all(need %in% names(d0))) { cat("ACP-variabelen (sacp_cat, sacp_group) niet gevonden; deel overgeslagen.\n"); return(invisible()) }
  x <- d0[acute %in% 1L & year >= p0 & year <= p1 & arrest %in% 1L]; x <- x[complete.cases(x[, c(COVB, "centrum", "temp_min"), with = FALSE])]; x[, centrum := droplevels(centrum)]
  SL <- c("ACP unilateraal", "ACP bilateraal", "ACP zijde onbekend", "geen SCP", "retrograde/overig")
  x[, scp := factor(fcase(sacp_cat == "Antegrade unilateral", SL[1], sacp_cat == "Antegrade bilateral", SL[2], sacp_group == "Antegrade", SL[3],
                          sacp_group == "None", SL[4], sacp_group == "Retrograde/other", SL[5], default = NA_character_), SL)]
  x[, `:=`(t3 = factor(fcase(temp_min <= 20, "<=20", temp_min <= 25, "20.1-25", default = ">25"), c("20.1-25", "<=20", ">25")), Tc = temp_min - 24)]
  per <- sprintf("%d-%d", p0, p1)
  cat(sprintf("\n==== ACP/SCP EN TEMPERATUUR, ACUUT %s (%d patienten met stilstand) ====\n", per, nrow(x)))
  cat(sprintf("SCP bekend per jaar: %s\n", paste(x[, .(k = sum(!is.na(scp)), n = .N), keyby = year][, sprintf("%d %d/%d", year, k, n)], collapse = " | ")))
  cat(sprintf("Verdeling: %s | onbekend %d\n", paste(sprintf("%s %d", SL, as.integer(table(x$scp)[SL])), collapse = " | "), sum(is.na(x$scp))))
  xs <- x[!is.na(scp)]; xs[, scp := droplevels(scp)]
  tb <- table(xs$t3, xs$scp); p <- tryCatch(suppressWarnings(chisq.test(tb))$p.value, error = function(e) NA)
  cat(sprintf("SCP per temperatuurgroep (kolom-%% per groep; p %s):\n", fp(p)))
  for (g in c("<=20", "20.1-25", ">25")) { z <- xs[t3 == g]; cat(sprintf("  %-8s (n %d): %s | nadir mediaan %.1f\n", g, nrow(z), paste(sprintf("%s %.0f%%", levels(xs$scp), 100 * as.numeric(table(z$scp)[levels(xs$scp)]) / nrow(z)), collapse = " | "), median(z$temp_min))) }
  if ("sacp_min" %in% names(xs)) cat(sprintf("  ACP-duur (min), mediaan per temperatuurgroep: %s\n", paste(sapply(c("<=20", "20.1-25", ">25"), function(g) { z <- xs[t3 == g & scp %in% SL[1:3] & sacp_min > 0]$sacp_min; sprintf("%s %s", g, if (length(z)) sprintf("%.0f (n %d)", median(z), length(z)) else "-") }), collapse = " | ")))
  pauze()
  OA <- c(operm = "Operatieve sterfte", dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", comp_major = "Major complicatie", renal = "Nierfalen",
          stroke_any = "Beroerte (elk)", stroke_def = "Beroerte restverschijnselen", vent24 = "Beademing >24 uur", rethor = "Bloeding/tamponade", gi = "GI-complicatie")
  OA <- OA[names(OA) %in% names(xs)]
  cat(sprintf("\n==== UITKOMSTEN PER SCP-GROEP EN EFFECT VAN TEMPERATUUR PER SCP-GROEP, ACUUT %s ====\n", per))
  cat("Per uitkomst: ruw per SCP-groep | per groep OR per 5 C warmer en <=20 / >25 vs 20.1-25 (leeftijd, geslacht, ES II, redo + random intercept; alleen groepen met >= 10 events)\n")
  cat("Interactie temperatuur (per 1 C) x SCP-groep (LR); apart ACP unilateraal vs bilateraal. SCP is GEEN correctiefactor.\n")
  for (v in names(OA)) { z <- xs[!is.na(get(v))]; if (v == "d1y") z <- z[year <= CONFIG$d1y_last_year]; if (sum(z[[v]] == 1) < 10) next
    raw <- paste(sapply(levels(z$scp), function(s) { q <- z[scp == s]; sprintf("%s %d/%d (%.1f%%)", s, sum(q[[v]] == 1), nrow(q), 100 * mean(q[[v]] == 1)) }), collapse = " | ")
    cat(sprintf("%s\n  ruw: %s\n", OA[[v]], raw))
    for (s in levels(z$scp)) { q <- z[scp == s]; q[, centrum := droplevels(centrum)]; if (sum(q[[v]] == 1) < 10 || sum(q[[v]] == 0) < 10) next
      r <- tryCatch({ m <- fitm(paste(v, "~", rhs("Tc", COVB)), q, TRUE); w <- wz(m, "Tc", 5)
        q2 <- q[, t3 := droplevels(t3)]; m2 <- fitm(paste(v, "~", rhs("t3", COVB)), q2, TRUE)
        k <- sapply(c("<=20", ">25"), function(g) { t <- paste0("t3", g); if (!t %in% names(cf(m2))) return(sprintf("%s -", g)); u <- wz(m2, t); sprintf("%s %s p %s", g, u$txt, fp(u$p)) })
        sprintf("per 5 C warmer %s p %s | %s", w$txt, fp(w$p), paste(k, collapse = " | ")) }, error = function(e) "mislukt")
      cat(sprintf("  %s (%d pt, %d events): %s\n", s, nrow(q), sum(q[[v]] == 1), r)) }
    ia <- tryCatch({ zz <- z[, scp := droplevels(scp)]; m0 <- fitm(paste(v, "~", rhs("Tc", "scp", COVB)), zz, TRUE); m1 <- fitm(paste(v, "~", rhs("Tc * scp", COVB)), zz, TRUE); fp(lrp(m0, m1)) }, error = function(e) "-")
    ib <- tryCatch({ zz <- z[scp %in% SL[1:2]]; zz[, `:=`(scp = droplevels(scp), centrum = droplevels(centrum))]; m0 <- fitm(paste(v, "~", rhs("Tc", "scp", COVB)), zz, TRUE); m1 <- fitm(paste(v, "~", rhs("Tc * scp", COVB)), zz, TRUE); fp(lrp(m0, m1)) }, error = function(e) "-")
    cat(sprintf("  interactie temperatuur x SCP-groep p %s | unilateraal vs bilateraal p %s\n", ia, ib)) }
  pauze() }
