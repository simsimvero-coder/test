# Toont deel 1 van artikel 3a (ref18, gehercodeerd) uit een eerdere run; draait niets opnieuw.
# Gebruik in RGui: source(file.choose()) en kies dit bestand.
# RGui bewaart maar een beperkt aantal regels; daarom toont dit script per keer alleen de gekozen populatie(s).
# KIES: tekst die in de kop van de populatie staat. Standaard: alle boogoperaties (2013-2024 en 2018-2024).
KIES <- "ALLE BOOGOPERATIES (MET EN ZONDER"
# Andere keuzes: "GEISOLEERDE BOOGCHIRURGIE", "STRIKT ELECTIEF ANEURYSMA, GEISOLEERD", "STRIKT ELECTIEF ANEURYSMA, ALLE"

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
f <- file.path(map, "kern_artikel3a_ref18.txt")
if (!file.exists(f)) stop("Bestand niet gevonden: ", f)
x <- readLines(f, warn = FALSE)

kop <- grep("^######## ", x)                       # begin van elke populatie
eind <- c(kop[-1] - 1, grep("^DIAGNOSTIEK", x)[1] - 1)
eind[is.na(eind)] <- length(x)
gekozen <- which(grepl(KIES, x[kop], fixed = TRUE))
if (!length(gekozen)) {
  cat("Geen populatie met '", KIES, "'. Beschikbaar:\n", sep = ""); writeLines(x[kop]); stop("Pas KIES aan.")
}
cat("Bestand:", f, "\n")
cat("Populaties in dit bestand:\n"); writeLines(paste("  ", x[kop])); cat("\n")
uit <- x[1:(kop[1] - 1)]                           # algemene kop (hercodering, modellen)
for (i in gekozen) uit <- c(uit, x[kop[i]:eind[i]], "")
writeLines(uit)
f_uit <- file.path(map, "deel1_alleen_gekozen_populatie.txt")
writeLines(uit, f_uit)
cat("\nKLAAR. Getoond:", length(gekozen), "populatie(s),", length(uit), "regels. Ook opgeslagen in:", f_uit, "\n")
