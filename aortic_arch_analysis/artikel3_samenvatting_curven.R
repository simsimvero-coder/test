# =============================================================================
# artikel3_samenvatting_curven.R  (standalone; run AFTER artikel3_mediatie_curven.R)   Paper 3.
# Compact summary of results/complete_case/paper3_mediation_curves/: reads the overview text
# and the CSV files written by artikel3_mediatie_curven.R; fits no models.
# Per population and outcome, one block:
#   Temperatuur: p for association / non-linearity (unadjusted CR2 and MAIN), OR versus 20 C (MAIN)
#   Duur:        p for association / non-linearity (unadjusted CR2 and MAIN), OR versus 30 min (MAIN)
#   Murana:      chi-square p and adjusted OR 31-60 and >60 versus <=30 min (MAIN)
#   Paren:       every S6 contrast, and every S5 contrast with no arrest >20 C, with p < 0.05 in the
#                MAIN analysis; count of contrasts with p < 0.05 only in another analysis
# Then all mediation rows of the MAIN analysis (centre fixed effect, bootstrap of centres).
# MAIN = centre fixed effect + CR2.
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table)); options(width = 250)
SUB <- "paper3_mediation_curves"; D <- out_dir(SUB)
f_in <- file.path(D, "overzicht_artikel3_mediatie_curven.txt")
if (!file.exists(f_in)) stop("Eerst artikel3_mediatie_curven.R draaien: ", f_in, " ontbreekt.")
L <- readLines(f_in, warn = FALSE)
MAIN <- "Centrum vast + CR2 (HOOFD)"
pnum <- function(p) suppressWarnings(ifelse(p == "<.001", 0.0005, as.numeric(p)))
abbr <- function(s) {
  s <- gsub("Geen stilstand, diep \\(<=20 C\\)", "GeenSt<=20", s); s <- gsub("Geen stilstand, matig \\(20.1-28 C\\)", "GeenSt20-28", s)
  s <- gsub("Geen stilstand, mild \\(>28 C\\)", "GeenSt>28", s); s <- gsub("Geen stilstand, <=20 C", "GeenSt<=20", s)
  s <- gsub("Geen stilstand, >20 C", "GeenSt>20", s); s <- gsub("Stilstand, diep \\(<=20 C\\)", "St<=20", s)
  s <- gsub("Stilstand, matig \\(20.1-28 C\\)", "St20-28", s); s <- gsub("Stilstand, mild \\(>28 C\\)", "St>28", s); s }
rd <- function(f) { f <- file.path(D, paste0(f, ".csv")); if (file.exists(f)) fread(f, colClasses = "character") else NULL }
csvmap <- function(prefix, tag) {  # outcome label -> file stem
  fs <- list.files(D, pattern = paste0("^", prefix, "_.+_", tag, "\\.csv$")); fs <- sub("\\.csv$", "", fs)
  if (prefix == "or_temperatuur") fs <- fs[!grepl("^or_temperatuur_ref", fs)]
  setNames(fs, vapply(fs, function(f) rd(f)$Uitkomst[1], ""))
}
orpts <- function(f, pts) {
  x <- rd(f); if (is.null(x)) return("-"); x <- x[Analyse == MAIN]; xs <- as.numeric(x$x)
  pts <- unique(c(min(xs), pts[pts > min(xs) & pts < max(xs)], max(xs)))
  paste(vapply(pts, function(p) { r <- x[xs == p]; sprintf("%g: %.2f (%.2f-%.2f)", p, as.numeric(r$OR), as.numeric(r$lo), as.numeric(r$hi)) }, ""), collapse = "; ")
}
grabp <- function(seg, lab) { i <- grep(paste0("^ ", gsub("([()+])", "\\\\\\1", lab), " "), seg); if (!length(i)) return(c("-", "-"))
  strsplit(trimws(sub(paste0("^ ", gsub("([()+])", "\\\\\\1", lab)), "", seg[i[1]])), "\\s+")[[1]][1:2] }

out <- c(sprintf("ARTIKEL 3: SAMENVATTING CURVEN, DUURGROEPEN, PAREN EN MEDIATIE - %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "HOOFD = centrum vast + CR2. Ongecorr = ongecorrigeerd met CR2. OR temperatuur t.o.v. 20 C; OR duur t.o.v. 30 min (HOOFD).",
  "St = stilstand, GeenSt = geen stilstand; <=20 diep, 20-28 matig, >28 mild (nadirtemperatuur, C).", "")
H <- grep("^#{10,} ", L); E <- grep("^==== ", L); MDS <- list()
for (h in seq_along(H)) {
  hl <- gsub("#", "", L[H[h]]); hl <- trimws(hl)
  tag <- paste0(if (grepl("ZONDER", hl)) "zonder" else "met", "_", sub(".*\\| (\\d{4})-.*", "\\1", hl), "_", if (grepl("^NON-ACUTE", hl)) "Nonacute" else "Acute")
  out <- c(out, paste0("######## ", hl, " ########"))
  hend <- if (h < length(H)) H[h + 1] - 1 else length(L)
  MT <- csvmap("or_temperatuur", tag); MD <- csvmap("or_duur", tag); M6 <- csvmap("paren_S6", tag); M5 <- csvmap("paren_S5", tag)
  for (e in E[E > H[h] & E <= hend]) {
    ol <- sub("^==== (.*) ====$", "\\1", L[e]); lab <- sub(":.*", "", ol)
    nxt <- c(E[E > e], grep("^D\\. MEDIATIE", L), H[H > e], length(L) + 1); seg <- L[e:(min(nxt) - 1)]
    if (grepl("minder dan", ol)) { out <- c(out, paste0("-- ", ol)); next }
    sect <- function(a, b) { i <- grep(a, seg); if (!length(i)) return(character()); j <- grep(b, seg); j <- j[j > i[1]]
      seg[i[1]:(if (length(j)) j[1] - 1 else length(seg))] }
    b1 <- sect("^B1\\. ", "^B1b\\. "); b2 <- sect("^B2\\. ", "^B2b\\. ")
    ci <- grep("^C\\. DUURGROEPEN", seg); cs <- if (length(ci)) seg[ci:length(seg)] else character()
    pT0 <- grabp(b1, "Ongecorrigeerd (CR2)"); pT <- grabp(b1, MAIN); pD0 <- grabp(b2, "Ongecorrigeerd (CR2)"); pD <- grabp(b2, MAIN)
    chi <- sub("^p \\(chi2\\) = ", "", grep("^p \\(chi2\\)", cs, value = TRUE)[1]); mo <- grep(paste0("^ ", gsub("([()+])", "\\\\\\1", MAIN)), cs, value = TRUE)
    mo <- if (length(mo)) gsub("\\s{2,}", " ", trimws(sub(paste0("^ ", gsub("([()+])", "\\\\\\1", MAIN)), "", mo[1]))) else "-"
    out <- c(out, paste0("-- ", ol),
      sprintf("   Temp: p verband ongecorr %s, HOOFD %s (niet-lineair %s) | OR vs 20 C: %s", pT0[1], pT[1], pT[2], if (lab %in% names(MT)) orpts(MT[[lab]], c(18, 22, 24, 26, 28)) else "-"),
      sprintf("   Duur: p verband ongecorr %s, HOOFD %s (niet-lineair %s) | OR vs 30 min: %s", pD0[1], pD[1], pD[2], if (lab %in% names(MD)) orpts(MD[[lab]], c(45, 60, 75, 90)) else "-"),
      sprintf("   Murana: p chi2 %s | HOOFD 31-60 en >60 vs <=30 min: %s", ifelse(is.na(chi), "-", chi), mo))
    P <- rbind(if (lab %in% names(M6)) rd(M6[[lab]]), if (lab %in% names(M5)) { z <- rd(M5[[lab]]); z[grepl("Geen stilstand, >20 C", Vergelijking)] })
    if (!is.null(P) && nrow(P)) {
      pm <- pnum(P[[paste0("p_", MAIN)]]); po <- sapply(c("Naief", "CR2", "Centrum vast"), function(k) pnum(P[[paste0("p_", k)]]) < 0.05)
      s <- which(!is.na(pm) & pm < 0.05)
      for (i in s) out <- c(out, sprintf("   Paar p<0.05: %s  %s vs %s  OR %s, p=%s", abbr(P$Vergelijking[i]), P$`A: events/n`[i], P$`B: events/n`[i], P[[paste0("OR (95% BI)_", MAIN)]][i], P[[paste0("p_", MAIN)]][i]))
      k <- sum((is.na(pm) | pm >= 0.05) & rowSums(po, na.rm = TRUE) > 0)
      out <- c(out, sprintf("   Paren: %d van %d met p<0.05 in HOOFD; %d alleen in naief/CR2/centrum vast", length(s), nrow(P), k))
    }
  }
  m <- rd(paste0("mediatie_", tag)); if (!is.null(m)) MDS[[tag]] <- cbind(Populatie = tag, m[Analyse == "Centrum vast | bootstrap centra"])
  out <- c(out, "")
}
if (length(MDS)) { M <- rbindlist(MDS, fill = TRUE); M[, Analyse := NULL]
  out <- c(out, "MEDIATIE (HOOFD: centrum vast, bootstrap centra; risicoverschil diep <=20 C vs warmer in %-punt)",
           capture.output(print(M, nrows = 1000, row.names = FALSE, justify = "left")), "") }
f_out <- file.path(D, "samenvatting_artikel3_curven.txt"); writeLines(out, f_out)
cat(out, sep = "\n"); cat("\nKLAAR. Samenvatting:", normalizePath(f_out), "\n")
