# Toont deel 1 van artikel 3a (ref18, gehercodeerd) uit een eerdere run; draait niets opnieuw.
# Gebruik in RGui: source(file.choose()) en kies dit bestand.
zoek_in <- c("Z:/inbox", "Z:/", getwd())
map <- character(0)
for (z in zoek_in) {
  if (!dir.exists(z)) next
  m <- list.dirs(z, recursive = TRUE, full.names = TRUE)
  m <- m[basename(m) == "paper3a_ref18_hercod"]
  if (length(m)) { map <- m; break }
}
if (!length(map)) {
  cat("Map 'paper3a_ref18_hercod' niet gevonden. Kies een bestand in die map.\n")
  map <- dirname(file.choose())
}
map <- map[order(file.mtime(map), decreasing = TRUE)][1]
cat("Map:", map, "\n\n")
f <- list.files(map, pattern = "^kern.*\\.txt$", full.names = TRUE)
if (!length(f)) f <- list.files(map, pattern = "^overzicht.*\\.txt$", full.names = TRUE)
if (!length(f)) stop("Geen kern- of overzichtsbestand in ", map)
for (x in f) {
  cat("=====", basename(x), "=====\n")
  writeLines(readLines(x, warn = FALSE))
  cat("\n")
}
