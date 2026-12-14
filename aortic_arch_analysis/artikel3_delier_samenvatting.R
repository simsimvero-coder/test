# =============================================================================
# artikel3_delier_samenvatting.R  (standalone; run after run_all.R and artikel3_mediatie_curven.R)   Paper 3.
# One file, two steps:
# STEP 1  Delirium (variable delier; recorded only from handbook v22.2.0, operations from July 2022):
#   the same analyses as artikel3_mediatie_curven.R (A strategy contrasts S6/S5, B curves per degree and
#   per minute with OR vs 20 C / 24 C / 30 min, C duration groups), four ways (naive, CR2, centre fixed
#   effect, centre fixed effect + CR2 = MAIN), groups D1 (acute, non-acute), without and with
#   concomitant surgery; operations 2022-2024 only; records without a delirium value excluded (complete
#   case). No mediation. Output: results/complete_case/paper3_delier/
#   (uses artikel3_mediatie_curven.R from the project folder; that script is NOT rerun for the other outcomes).
# STEP 2  Compact check summary; fits NO models. Reads the stored output of artikel3_mediatie_curven.R
#   (paper3_mediation_curves) and of step 1 (paper3_delier). MAIN = centre fixed effect + CR2. Per
#   population and outcome: n/events; A1/A2 contrasts with MAIN p < 0.10 plus the two fixed rows, with
#   centre-fixed p; B1/B2 p-values, risks and ORs at fixed points and every x whose CI excludes 1; C
#   duration groups; D all mediation rows. Output: samenvatting_artikel3_*.txt in those folders.
# =============================================================================
if (!file.exists(file.path("R", "00_config.R"))) {
  .of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
  if (!is.null(.of) && file.exists(file.path(dirname(.of), "R", "00_config.R"))) setwd(dirname(.of)) else setwd(dirname(file.choose()))
}
# ---- STEP 1: delirium analysis -------------------------------------------------------------------
if (!file.exists("artikel3_mediatie_curven.R")) stop("artikel3_mediatie_curven.R must be in the project folder: ", getwd())
.old <- options(a3.delier = TRUE)
tryCatch(source("artikel3_mediatie_curven.R", encoding = "UTF-8"), finally = options(.old))

# ---- STEP 2: check summary ------------------------------------------------------------------------
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table)); options(width = 250)
MAIN <- "Centrum vast + CR2 (HOOFD)"; UNADJ <- "Ongecorrigeerd (CR2)"; CV <- "Centrum vast"
RUNS <- list(list(sub = "paper3_mediation_curves", ov = "overzicht_artikel3_mediatie_curven.txt", out = "samenvatting_artikel3_curven.txt"),
             list(sub = "paper3_delier", ov = "overzicht_artikel3_delier.txt", out = "samenvatting_artikel3_delier.txt"))
esc <- function(s) gsub("([][(){}.+*?^$|\\\\])", "\\\\\\1", s)
pnum <- function(p) suppressWarnings(ifelse(p == "<.001", 0.0005, as.numeric(p)))
abbr <- function(s) {
  r <- c("Geen stilstand, diep \\(<=20 C\\)" = "GS diep", "Geen stilstand, matig \\(20.1-28 C\\)" = "GS matig",
         "Geen stilstand, mild \\(>28 C\\)" = "GS mild", "Geen stilstand, <=20 C" = "GS <=20", "Geen stilstand, >20 C" = "GS >20",
         "Stilstand, diep \\(<=20 C\\)" = "S diep", "Stilstand, matig \\(20.1-28 C\\)" = "S matig", "Stilstand, mild \\(>28 C\\)" = "S mild")
  for (k in names(r)) s <- gsub(k, r[[k]], s); s }
FIXED <- c("Stilstand, diep (<=20 C) vs Geen stilstand, >20 C", "Stilstand, diep (<=20 C) vs Stilstand, mild (>28 C)")
f2 <- function(v) sprintf("%.2f", as.numeric(v)); f1 <- function(v) sprintf("%.1f", as.numeric(v))

summarise_run <- function(R) {
  D <- res_path(R$sub); f_in <- file.path(D, R$ov)
  if (!file.exists(f_in)) return(NULL)
  L <- readLines(f_in, warn = FALSE)
  rd <- function(f) { f <- file.path(D, paste0(f, ".csv")); if (file.exists(f)) fread(f, colClasses = "character") else NULL }
  csvmap <- function(prefix, tag) {     # outcome label -> file stem
    fs <- sub("\\.csv$", "", list.files(D, pattern = paste0("^", prefix, "_.+_", tag, "\\.csv$")))
    if (prefix == "or_temperatuur") fs <- fs[!grepl("^or_temperatuur_ref", fs)]
    if (!length(fs)) return(character())
    setNames(fs, vapply(fs, function(f) rd(f)$Uitkomst[1], ""))
  }
  # values of the MAIN column at given x; 'excl' lists every x whose printed CI excludes 1
  pick <- function(stem, pts, col, digits) {
    x <- rd(stem); if (is.null(x)) return("niet beschikbaar"); x <- x[Analyse == MAIN]; xs <- as.numeric(x$x)
    pts <- unique(c(min(xs), pts[pts > min(xs) & pts < max(xs)], max(xs)))
    paste(vapply(pts, function(p) { r <- x[xs == p]; if (!nrow(r)) return(sprintf("%g: -", p))
      sprintf("%g: %s (%s-%s)", p, digits(r[[col]]), digits(r$lo), digits(r$hi)) }, ""), collapse = "; ")
  }
  excl <- function(stem) {
    x <- rd(stem); if (is.null(x)) return("-"); x <- x[Analyse == MAIN]
    lo <- round(as.numeric(x$lo), 2); hi <- round(as.numeric(x$hi), 2)
    k <- which(lo > 1 | hi < 1); if (!length(k)) return("geen")
    xs <- as.numeric(x$x); run <- cumsum(c(1, diff(k) != 1 | diff(xs[k]) > 1))   # consecutive x -> one range
    paste(vapply(split(k, run), function(r) { a <- r[1]; z <- r[length(r)]
      v <- function(i) sprintf("%s (%s-%s)", f2(x$OR[i]), f2(x$lo[i]), f2(x$hi[i]))
      if (a == z) sprintf("%s: %s", x$x[a], v(a)) else sprintf("%s-%s: %s ... %s", x$x[a], x$x[z], v(a), v(z)) }, ""), collapse = "; ")
  }
  ptab <- function(seg, a, b) {         # p rows of the p-table between section titles a and b
    i <- grep(a, seg); if (!length(i)) return("niet beschikbaar"); j <- grep(b, seg); j <- j[j > i[1]]
    s <- seg[i[1]:(if (length(j)) j[1] - 1 else length(seg))]
    g <- function(lab) { k <- grep(paste0("^ ", esc(lab), " "), s); if (!length(k)) return("- / -")
      v <- strsplit(trimws(sub(paste0("^ ", esc(lab)), "", s[k[1]])), "\\s+")[[1]]; paste(v[1], "/", v[2]) }
    sprintf("ongecorrigeerd %s | HOOFD %s", g(UNADJ), g(MAIN))
  }
  pairs <- function(stem, nm) {
    P <- rd(stem); if (is.null(P)) return(character())
    pm <- pnum(P[[paste0("p_", MAIN)]]); pc <- pnum(P[[paste0("p_", CV)]])
    k <- which((!is.na(pm) & pm < 0.10) | P$Vergelijking %in% FIXED | (!is.na(pc) & pc < 0.05))
    if (!length(k)) return(sprintf("   %s: geen paar met p<0.10", nm))
    c(sprintf("   %s (HOOFD OR, p; CV p):", nm),
      sprintf("     %s%s  %s vs %s  %s, p=%s; CV p=%s", ifelse(P$Vergelijking[k] %in% FIXED, "* ", "  "), abbr(P$Vergelijking[k]),
              P$`A: events/n`[k], P$`B: events/n`[k], P[[paste0("OR (95% BI)_", MAIN)]][k], P[[paste0("p_", MAIN)]][k],
              paste0(P[[paste0("p_", CV)]][k], ifelse(!is.na(pc[k]) & pc[k] < 0.05 & (is.na(pm[k]) | pm[k] >= 0.05), " [CV]", ""))))
  }
  out <- c(sprintf("ARTIKEL 3: CONTROLE-SAMENVATTING (%s) - %s", R$sub, format(Sys.time(), "%Y-%m-%d %H:%M")),
           "HOOFD = centrum vast + CR2. S = stilstand, GS = geen stilstand; diep <=20, matig 20.1-28, mild >28 C. * = vaste rij. [CV] = alleen centrum vast p<0.05.",
           "Risico in %; OR (95% BI). 'BI sluit 1 uit' volgens de afgeronde grenzen.", "")
  H <- grep("^#{10,} ", L); E <- grep("^==== ", L)
  for (h in seq_along(H)) {
    hl <- trimws(gsub("#", "", L[H[h]]))
    tag <- paste0(if (grepl("ZONDER", hl)) "zonder" else "met", "_", sub(".*\\| (\\d{4})-.*", "\\1", hl), "_",
                  if (grepl("^NON-ACUTE", hl)) "Nonacute" else "Acute")
    out <- c(out, paste0("######## ", hl, " ########"))
    hend <- if (h < length(H)) H[h + 1] - 1 else length(L)
    MT <- csvmap("or_temperatuur", tag); MT2 <- csvmap("or_temperatuur_ref24", tag); MD <- csvmap("or_duur", tag)
    CT <- csvmap("curve_temperatuur", tag); CD <- csvmap("curve_duur", tag); M6 <- csvmap("paren_S6", tag); M5 <- csvmap("paren_S5", tag)
    for (e in E[E > H[h] & E <= hend]) {
      ol <- sub("^==== (.*) ====$", "\\1", L[e]); lab <- sub(":.*", "", ol)
      nxt <- c(E[E > e], grep("^D\\. MEDIATIE", L), H[H > e], length(L) + 1); seg <- L[e:(min(nxt) - 1)]
      out <- c(out, paste0("== ", ol))
      if (grepl("minder dan", ol)) next
      g <- function(m) if (lab %in% names(m)) m[[lab]] else ""
      out <- c(out, pairs(g(M6), "A1 S6"), pairs(g(M5), "A2 S5"),
        paste0("   B1 p (verband / niet-lineair): ", ptab(seg, "^B1\\. ", "^B1b\\. ")),
        paste0("   B1 risico: ", pick(g(CT), c(20, 24, 28), "risk", f1)),
        paste0("   B1b OR vs 20 C: ", pick(g(MT), c(24, 28), "OR", f2), " | BI sluit 1 uit: ", excl(g(MT))),
        paste0("   B1c OR vs 24 C: ", pick(g(MT2), numeric(), "OR", f2), " | BI sluit 1 uit: ", excl(g(MT2))),
        paste0("   B2 p (verband / niet-lineair): ", ptab(seg, "^B2\\. ", "^B2b\\. ")),
        paste0("   B2 risico: ", pick(g(CD), c(30, 60, 90), "risk", f1)),
        paste0("   B2b OR vs 30 min: ", pick(g(MD), c(45, 60, 90), "OR", f2), " | BI sluit 1 uit: ", excl(g(MD))))
      ci <- grep("^C\\. DUURGROEPEN", seg)
      if (length(ci)) { cs <- seg[ci:length(seg)]
        grp <- trimws(grep("^ (<=30|31-60|>60) min", cs, value = TRUE))
        out <- c(out, paste0("   C: ", paste(gsub("\\s+", " ", grp), collapse = " | "), " | ", grep("^p \\(chi2\\)", cs, value = TRUE)[1]),
                 paste0("   C HOOFD (31-60 en >60 vs <=30): ", gsub("\\s{2,}", " ", trimws(sub(paste0("^ ", esc(MAIN)), "", grep(paste0("^ ", esc(MAIN)), cs, value = TRUE)[1])))))
      }
    }
    m <- rd(paste0("mediatie_", tag))
    if (!is.null(m) && nrow(m)) out <- c(out, "== D. MEDIATIE (alle rijen; risicoverschil diep vs warmer, %-punt)",
                                         capture.output(print(m, nrows = 1000, row.names = FALSE, justify = "left")))
    out <- c(out, "")
  }
  f_out <- file.path(D, R$out); writeLines(out, f_out)
  cat(out, sep = "\n"); cat("\nKLAAR. Samenvatting:", normalizePath(f_out), "\n\n")
  if (interactive()) try(file.show(f_out, title = R$out), silent = TRUE)
  invisible(f_out)
}
done <- Filter(Negate(is.null), suppressWarnings(lapply(RUNS, summarise_run)))
if (!length(done)) stop("Geen uitvoer gevonden: eerst artikel3_mediatie_curven.R en/of artikel3_delier.R draaien.")
