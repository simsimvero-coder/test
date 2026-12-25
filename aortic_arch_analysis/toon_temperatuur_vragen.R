# toon_temperatuur_vragen.R - shows the results of artikel3a_temperatuur_vragen.R on screen in small parts; runs NOTHING again.
# Use in RGui: source(file.choose()) and choose this file. Change BLOK and DEEL below and run again for the next part.
# Lines are wrapped to the screen width, so no scrolling to the right is needed.
BLOK <- 1          # 1 = alle bogen 2013-2024 | 2 = alle bogen 2018-2024 | 3 = zonder CABG/klep 2013-2024 | 4 = zonder CABG/klep 2018-2024
DEEL <- "uitkomsten-1"   # "uitkomsten-1" (sterfte + MMM), "uitkomsten-2" (overige uitkomsten), "toerekenbaar", "mediatie", "diagnostiek"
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
if (DEEL == "diagnostiek") { toon(x[dg:length(x)]) } else {
  if (BLOK < 1 || BLOK > length(kop)) stop("BLOK moet tussen 1 en ", length(kop), " liggen.")
  b <- x[kop[BLOK]:eind[BLOK]]
  ta <- grep("^TOEREKENBARE", b)[1]; me <- grep("^MEDIATIE", b)[1]
  if (is.na(ta)) ta <- length(b) + 1; if (is.na(me)) me <- length(b) + 1
  uit <- b[1:(ta - 1)]; s <- grep("^[A-Z0-9 >()/.,-]+ \\([0-9]+ pt", uit)          # outcome headers
  hlf <- if (length(s) >= 6) s[6] else length(uit) + 1                            # first 5 outcomes = mortality (4) + MMM
  cat("\n")
  if (DEEL == "uitkomsten-1") toon(c(b[1:2], uit[min(s, length(uit)):(hlf - 1)]))
  if (DEEL == "uitkomsten-2") toon(c(b[1], if (hlf <= length(uit)) uit[hlf:length(uit)] else "(geen)"))
  if (DEEL == "toerekenbaar") toon(c(b[1], if (ta <= length(b)) b[ta:(min(me, length(b) + 1) - 1)] else "(geen)"))
  if (DEEL == "mediatie") toon(c(b[1], if (me <= length(b)) b[me:length(b)] else "(geen)")) }
cat(sprintf("\nKLAAR. Getoond: blok %d, deel '%s'. Volgende: pas BLOK of DEEL bovenaan aan en draai opnieuw.\n", BLOK, DEEL))
