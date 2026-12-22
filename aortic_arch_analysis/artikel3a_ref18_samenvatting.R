# =============================================================================
# artikel3a_ref18_samenvatting.R  (standalone, ONE file; run AFTER artikel3a_revisie20dec.R)
# Reads the saved result files of deel 1 of artikel3a_revisie20dec.R (aggregated results only, no patient-level data, no new models) and
# prints a compact summary, max. 110 characters wide, for the primary model C (spline nadir temperature + duration of arrest,
# centre fixed + CR2). Output also saved as samenvatting_artikel3a_ref18.txt.
# Run: source(file.choose()) and choose this file.
# =============================================================================
# ---- find the project folder: the folder with R/00_config.R AND data/derived/cohort.rds (where run_v36.R has run) ----
# Looks in the working directory and the folder of this script, their parent folders (3 levels up) and their
# sub-folders (up to 5 levels down; newest copy if several). If not found: a window opens; choose ANY file in the project folder (e.g. run_v36.R).
.zoek <- function(d) {
  if (is.null(d) || is.na(d) || !nzchar(d) || !dir.exists(d)) return(NULL)
  d <- normalizePath(d, winslash = "/", mustWork = FALSE); up <- d
  for (.k in 1:3) up <- c(up, dirname(up[length(up)]))
  ok <- function(z) file.exists(file.path(z, "R", "00_config.R")) & file.exists(file.path(z, "data", "derived", "cohort.rds"))
  for (u in unique(up)) if (ok(u)) return(u)
  hit <- character(0)
  for (u in unique(up)[1:min(3, length(unique(up)))]) {   # breadth-first, max. 5 levels down, max. 4000 folders
    lv <- u; seen <- 0
    for (.k in 1:5) { lv <- unlist(lapply(lv, function(z) tryCatch(list.dirs(z, recursive = FALSE), error = function(e) character(0))))
      lv <- lv[!grepl("/(\\.git|results|data|alle_data|figuren_artikel[0-9])$", lv)]; seen <- seen + length(lv)
      hit <- c(hit, lv[ok(lv)]); if (!length(lv) || seen > 20000) break }
    if (length(hit)) break }
  if (length(hit)) hit[which.max(file.mtime(file.path(hit, "data", "derived", "cohort.rds")))] else NULL }
.of <- NULL; for (.i in rev(seq_len(sys.nframe()))) { .o <- sys.frame(.i)$ofile; if (!is.null(.o)) { .of <- .o; break } }
.proj <- NULL; for (.d in c(getwd(), if (!is.null(.of)) dirname(.of))) { .proj <- .zoek(.d); if (!is.null(.proj)) break }
.n <- 0
while (is.null(.proj) && .n < 3) { .n <- .n + 1
  message("Projectmap met data/derived/cohort.rds niet gevonden. Kies in het venster run_v36.R in de projectmap waarin de pipeline al gedraaid heeft.")
  .f <- tryCatch(file.choose(), error = function(e) NA_character_); if (is.na(.f)) break
  .proj <- .zoek(dirname(.f)) }
if (is.null(.proj)) stop("Geen projectmap met R/00_config.R en data/derived/cohort.rds gevonden. Start opnieuw en kies run_v36.R in de map waarin de pipeline al gedraaid heeft.")
setwd(.proj); message("Projectmap: ", .proj)
source("R/00_config.R"); source("R/functions.R")
suppressMessages(library(data.table)); options(width = 110)
# with recoding (newest) if available, otherwise without
D <- out_dir("paper3a_ref18_hercod"); if (!file.exists(file.path(D, "kern_artikel3a_ref18.txt"))) D <- out_dir("paper3a_ref18")
fk <- file.path(D, "kern_artikel3a_ref18.txt"); cat("Resultaten uit:", D, "\n")
if (!file.exists(fk)) stop("kern_artikel3a_ref18.txt niet gevonden in ", D, ". Draai eerst artikel3a_revisie20dec.R.")
K <- readLines(fk, warn = FALSE)
H <- "Centrum vast + CR2 (HOOFD)"
OUTS <- c(dzh = "Ziekenhuissterfte", d30 = "30-dagensterfte", d1y = "Eenjaarssterfte", stroke_def = "Beroerte met restverschijnselen",
          renal = "Nierfalen", vent24 = "Beademing >24 uur", rethor = "Reinterventie bloeding/tamponade",
          comp_mort_organ = "Ziekenhuissterfte of major organ injury", comp_mmm = "Major morbidity or mortality")
TAGS <- list(c("GEISOLEERDE BOOGCHIRURGIE", "geisoleerd"), c("ALLE BOOGOPERATIES (MET EN", "alleboog"),
             c("STRIKT ELECTIEF ANEURYSMA, GEISOLEERD", "strikt_geisoleerd"), c("STRIKT ELECTIEF ANEURYSMA, ALLE", "strikt_alleboog"))
rd <- function(f) { p <- file.path(D, f); if (file.exists(p)) fread(p, colClasses = "character", encoding = "UTF-8") else NULL }
sp <- function(p) sub("^0\\.", ".", p)
cc <- function(x) sub(" \\(", "(", gsub(" tot ", " to ", x))   # compact "est (lo-hi)": keeps the 95% CI
cmp <- function(o) sub(" \\(", "(", o)                       # "1.23 (0.80-1.90)" -> "1.23(0.80-1.90)"
pick <- function(x, key, col, val) { if (is.null(x)) return("-"); r <- x[Model == H & get(key) == val]; if (!nrow(r)) "-" else r[[col]][1] }
out <- c(sprintf("ARTIKEL 3a - SAMENVATTING TEMPERATUUR (18 C = referentie) EN DUUR - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
         "Model C (primair): spline temperatuur + duur stilstand + leeftijd, geslacht, EuroSCORE II, eerdere",
         "hartchirurgie + centrum vast; CR2.",
         "Stilstand met geregistreerde duur. p = HTZ (globaal) of Satterthwaite (contrast).", "OR(95% BI) p. RV = risicoverschil in %-punt.",
         "'n.b.s.' = niet betrouwbaar schatbaar. Volledige tabellen: kern_artikel3a_ref18.txt en de CSV-bestanden.", grep("^HERCODERING|^ZONDER hercodering", K, value = TRUE), "")
hdr <- grep("^######## ", K)
for (i in seq_along(hdr)) {
  h <- K[hdr[i]]; tg <- NULL; for (t in TAGS) if (grepl(t[1], h, fixed = TRUE)) tg <- t[2]
  yr <- if (grepl("| 2018-", h, fixed = TRUE)) "2018" else "2013"; if (is.null(tg)) next
  tag <- paste0(tg, "_", yr); blk <- K[hdr[i]:(if (i < length(hdr)) hdr[i + 1] - 1 else length(K))]
  out <- c(out, strrep("=", 110), sub(" ########$", "", sub("^######## ", "", h)), strrep("=", 110))
  mis <- grep("^Ontbrekende gegevens", blk, value = TRUE); if (length(mis)) out <- c(out, strwrap(mis, 110), "")
  for (v in names(OUTS)) {
    o <- OUTS[[v]]; L <- grep(paste0("^", o, ", MODEL C \\(PRIMAIR\\)"), blk, value = TRUE)
    if (!length(L)) { out <- c(out, sprintf("%s: niet geanalyseerd (te weinig events of geen resultaat)", o), ""); next }
    n <- sub(";.*", "", sub("^[^|]*\\| ", "", L)); pt <- sub(".*\\| p verband HTZ ", "", L)
    j <- which(blk == L); nx <- blk[(j + 1):length(blk)]; dl <- grep("^Duur \\(spline", nx, value = TRUE)[1]
    pd <- if (is.na(dl)) "-" else sub(" \\(LR.*", "", sub("^Duur \\(spline, 3 knopen\\): p verband HTZ ", "", dl))
    A <- rd(sprintf("1A_%s_modelC_%s.csv", v, tag)); R <- rd(sprintf("1A_risicoverschil_%s_modelC_%s.csv", v, tag))
    E <- rd(sprintf("1E_%s_modelC_%s.csv", v, tag)); C <- rd(sprintf("3_drie_groepen_%s_modelC_%s.csv", v, tag))
    S <- rd(sprintf("2_selectie_%s_metduur_%s.csv", v, tag)); Bq <- rd(sprintf("1B_%s_modelC_%s.csv", v, tag))
    F2 <- rd(sprintf("1F_%s_modelC_%s.csv", v, tag)); MN <- rd(sprintf("1M_laagste_risico_%s_modelC_%s.csv", v, tag))
    orA <- function(t) { a <- pick(A, "Contrast", "OR (95% BI)", paste0(t, " vs 18")); if (a == "niet betrouwbaar schatbaar") "n.b.s." else sprintf("%s %s", cmp(a), sp(pick(A, "Contrast", "p", paste0(t, " vs 18")))) }
    rv <- function(t) { r <- pick(R, "Temperatuur (C)", "Risicoverschil, %-punt (95% BI)", as.character(t)); sub(" tot ", " to ", r) }
    rk <- function(t) cc(pick(R, "Temperatuur (C)", "Risico % (95% BI)", as.character(t)))
    out <- c(out, sprintf("%s (%s)", toupper(o), n),
             sprintf("  Temperatuur: p verband HTZ %s", pt), sprintf("  Duur:        p verband HTZ %s", pd),
             sprintf("  Risico %% (95%% CI) bij 18/20/22 C: %s", paste(sapply(c(18, 20, 22), rk), collapse = " / ")),
             sprintf("                       24/26/28 C: %s", paste(sapply(c(24, 26, 28), rk), collapse = " / ")),
             sprintf("  OR vs 18: 20 %s | 22 %s", orA(20), orA(22)), sprintf("            24 %s | 26 %s | 28 %s", orA(24), orA(26), orA(28)),
             sprintf("  RV vs 18: 20 %s | 22 %s | 24 %s", rv(20), rv(22), rv(24)), sprintf("            26 %s | 28 %s", rv(26), rv(28)))
    if (!is.null(Bq)) { b <- Bq[Model == H]; sg <- b[p != "-" & suppressWarnings(as.numeric(sub("<", "", p))) < .05]
      out <- c(out, sprintf("  Graad vs vorige graad, p<.05: %s", if (nrow(sg)) paste(sprintf("%s %s", sg$Contrast, cc(sg$`OR (95% BI)`)), collapse = "; ") else "geen")) }
    if (!is.null(E)) { e <- E[Model == H & Contrast %in% c("18 vs 24", "20 vs 24", "28 vs 24")]
      out <- c(out, sprintf("  Vs 24 C: %s", paste(sprintf("%s %s %s", sub(" vs 24", "", e$Contrast), cmp(e$`OR (95% BI)`), sp(e$p)), collapse = " | "))) }
    if (!is.null(F2)) { f2 <- F2[Model == H & Contrast %in% c("18 vs 22", "20 vs 22", "26 vs 22", "28 vs 22")]
      out <- c(out, sprintf("  Vs 22 C: %s", paste(sprintf("%s %s %s", sub(" vs 22", "", f2$Contrast), cmp(f2$`OR (95% BI)`), sp(f2$p)), collapse = " | "))) }
    if (!is.null(MN)) out <- c(out, sprintf("  Laagste risico bij %s C (95%% interval %s C; %s%% simulaties aan de rand)", MN[[1]][1], MN[[2]][1], MN[[3]][1]))
    if (!is.null(C)) { c1 <- C[Model == H]
      out <- c(out, sprintf("  Groepen vs diep: laag-matig %s %s | hoog-matig %s %s", cmp(c1$`OR (95% BI)`[1]), sp(c1$p[1]), cmp(c1$`OR (95% BI)`[2]), sp(c1$p[2]))) }
    if (!is.null(S)) for (sel in c("alleen >=18 C", "centra met overlap (>=5 pt <=20 C en >=5 pt >20-28 C)")) { s <- S[Selectie == sel]; if (!nrow(s)) next
      out <- c(out, sprintf("  %s: p %s; OR vs 18 bij 20/24/28: %s", if (startsWith(sel, "centra")) "Centra met overlap" else "Alleen >=18 C", s$`p verband HTZ (HOOFD)`,
                            paste(strsplit(s$`OR vs 18 C bij 20/22/24/26/28 (HOOFD)`, " \\| ")[[1]][c(1, 3, 5)], collapse = " | "))) }
    out <- c(out, "")
  }
}
dg <- grep("^DIAGNOSTIEK", K); if (length(dg)) out <- c(out, strrep("=", 110), K[dg:length(K)])
f <- file.path(D, "samenvatting_artikel3a_ref18.txt"); writeLines(out, f); cat(out, sep = "\n")
cat("\nKLAAR. Samenvatting:", normalizePath(f), "\n")
