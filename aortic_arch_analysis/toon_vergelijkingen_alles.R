# toon_vergelijkingen_alles.R - shows the results of artikel3a_temperatuur_vergelijkingen_alles.R in small parts; runs NOTHING again.
# Use in RGui: source(file.choose()) and choose this file. A numbered list of all parts is printed; type the number to start at
# (or just Enter). Each part is printed; press Enter for the next part, or s + Enter to stop.
zoek_in <- c("Z:/inbox", "Z:/", getwd()); f <- character(0)
for (z in zoek_in) { if (!dir.exists(z)) next
  m <- list.files(z, pattern = "^resultaten_temperatuur_vergelijkingen_alles\\.txt$", recursive = TRUE, full.names = TRUE)
  if (length(m)) { f <- m[order(file.mtime(m), decreasing = TRUE)][1]; break } }
if (!length(f)) { cat("Bestand niet gevonden. Kies resultaten_temperatuur_vergelijkingen_alles.txt\n"); f <- file.choose() }
x <- readLines(f, warn = FALSE); cat("Bestand:", f, "\n")
deel <- function(jaar, d = NULL, drempel = NULL) {
  per <- grep("^######## ", x); i <- grep(jaar, x[per])[1]; y <- x[per[i]:c(per[-1] - 1, length(x))[i]]; h <- grep("^==== ", y)
  s <- if (!is.null(drempel)) grep(sprintf("^==== DEEL 5\\. NADIR >%d ", drempel), y)[1] else if (d == 1) 1 else grep(sprintf("^==== DEEL %d", d), y)[1]
  e <- if (!is.null(drempel)) h[which(h == s) + 3] else grep(sprintf("^==== DEEL %d", d + 1), y)[1]
  if (is.na(e)) e <- length(y) + 1
  cat("\n\n"); cat(y[s:(e - 1)], sep = "\n"); cat("\n---- EINDE VAN DIT DEEL ----\n") }
keuzes <- character(0); acties <- list()
for (j in c(2013, 2018)) { lab <- if (j == 2013) "2013-2024" else "2018-2024"
  tit <- c("deel 1: geen stilstand vs stilstand per temperatuur (+ aantallen per graad)", "deel 2: binnen stilstand <=20 / 20-25 / 25-30 (kenmerken en uitkomsten)",
           "deel 3: met vs zonder stilstand", "deel 4: zonder stilstand >30 C vs rest")
  for (d in 1:4) { keuzes <- c(keuzes, sprintf("%s  %s", lab, tit[d])); acties[[length(acties) + 1]] <- list(j = j, d = d) }
  for (t in 17:30) { keuzes <- c(keuzes, sprintf("%s  deel 5: drempel %d C", lab, t)); acties[[length(acties) + 1]] <- list(j = j, t = t) } }
cat("\nOVERZICHT VAN DE DELEN:\n"); cat(sprintf("%2d  %s", seq_along(keuzes), keuzes), sep = "\n")
st <- suppressWarnings(as.integer(readline("\nBij welk nummer beginnen? (typ een nummer en Enter; alleen Enter = 1): ")))
if (is.na(st) || st < 1 || st > length(keuzes)) st <- 1
for (i in st:length(keuzes)) {
  a <- acties[[i]]; cat("\n\n######## NUMMER", i, "van", length(keuzes), ":", keuzes[i], "########\n")
  if (is.null(a$t)) deel(a$j, d = a$d) else deel(a$j, drempel = a$t)
  if (i < length(keuzes)) { r <- readline(sprintf("Foto's gemaakt? Enter = volgende (nummer %d), s + Enter = stoppen: ", i + 1)); if (tolower(trimws(r)) == "s") break }
}
cat("\nKLAAR.\n")
