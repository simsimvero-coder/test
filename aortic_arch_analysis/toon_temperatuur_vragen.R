# toon_temperatuur_vragen.R - shows the results of artikel3a_temperatuur_vragen.R on screen in small parts; runs NOTHING again.
# Use in RGui: source(file.choose()) and choose this file. Change BLOK and DEEL below and run again for the next part.
# Lines are wrapped to the screen width, so no scrolling to the right is needed.
BLOK <- 1    # 1 = PRIMAIR stilstand 2013-2024 | 2 = PRIMAIR stilstand 2018-2024 | 3 = zonder CABG/klep 2013-2024 | 4 = zonder CABG/klep 2018-2024
             # 5 = SECUNDAIR alle bogen met en zonder stilstand 2013-2024 | 6 = idem 2018-2024   (the list of blocks is printed first)
DEEL <- "uitkomsten-1"
# "inclusie"      included vs excluded patients, numbers per temperature class
# "uitkomsten-1"  primary outcomes (operative mortality, MMM) and the other mortality outcomes
# "uitkomsten-2"  secondary outcomes (renal failure, GI, stroke, ventilation, bleeding/tamponade, delirium)
# "interactie"    temperature x duration of arrest (blocks 1-4), x concomitant surgery (blocks 1-2), x arrest yes/no (blocks 5-6)
# "toerekenbaar"  attributable fraction of mortality per complication
# "mediatie"      mediation via postoperative complications
# "methode"       methods header; "diagnostiek" warnings of the run
BREEDTE <- 150     # characters per line on screen; lower this if lines still run off the screen

zoek_in <- c("Z:/inbox", "Z:/", getwd()); map <- character(0)
for (z in zoek_in) { if (!dir.exists(z)) next
  m <- list.dirs(z, recursive = TRUE, full.names = TRUE); m <- m[basename(m) == "paper3a_temperatuur_vragen"]
  if (length(m)) { map <- m; break } }
if (!length(map)) { cat("Map 'paper3a_temperatuur_vragen' niet gevonden. Kies een bestand in die map.\n"); map <- dirname(file.choose()) }
map <- map[order(file.mtime(map), decreasing = TRUE)][1]
f <- file.path(map, "kern_temperatuur_vragen.txt"); if (!file.exists(f)) stop("Bestand niet gevonden: ", f)
x <- readLines(f, warn = FALSE)
kop <- grep("^######## ", x); dg <- grep("^DIAGNOSTIEK", x)[1]; if (is.na(dg)) dg <- length(x) + 1
eind <- c(kop[-1] - 1, dg - 1)
cat("Bestand:", f, "\nBlokken:\n"); for (i in seq_along(kop)) cat(sprintf("  %d: %s\n", i, x[kop[i]]))
toon <- function(r) { for (l in r) { w <- strwrap(l, width = BREEDTE, exdent = 6); if (!length(w)) w <- ""; writeLines(w) } }
cat("\n")
if (DEEL == "diagnostiek") toon(x[dg:length(x)]) else if (DEEL == "methode") toon(x[1:(kop[1] - 1)]) else {
  if (BLOK < 1 || BLOK > length(kop)) stop("BLOK moet tussen 1 en ", length(kop), " liggen.")
  b <- x[kop[BLOK]:eind[BLOK]]
  mk <- c(inclusie = "^INCLUSIE", `uitkomsten-1` = "\\[PRIMAIR\\]$", `uitkomsten-2` = "^---- SECUNDAIRE UITKOMSTEN",
          interactie = "^INTERACTIE", toerekenbaar = "^TOEREKENBARE", mediatie = "^MEDIATIE")
  if (!DEEL %in% names(mk)) stop("DEEL onbekend: ", DEEL)
  st <- sapply(mk, function(p) grep(p, b)[1]); st[is.na(st)] <- Inf
  s0 <- st[[DEEL]]; nxt <- st[st > s0]; e0 <- if (length(nxt)) min(nxt) - 1 else length(b)
  toon(c(b[1], if (is.finite(s0)) b[s0:e0] else "(dit deel is er niet in dit blok)")) }
cat(sprintf("\nKLAAR. Getoond: blok %d, deel '%s'. Volgende: pas BLOK of DEEL bovenaan aan en draai opnieuw.\n", BLOK, DEEL))
