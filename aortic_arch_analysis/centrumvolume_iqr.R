# centrumvolume_iqr.R  (standalone; run after run_all.R)   Paper 2.
# Mean annual centre volume 2018-2024 (isolated arch operations, groups D1):
# median, quartiles, lowest and highest over the centres.
if (!file.exists(file.path("R", "00_config.R"))) setwd(dirname(file.choose()))
source("R/00_config.R"); source("R/functions.R"); suppressMessages(library(data.table))
co <- copy(load_derived("cohort.rds")); is1 <- function(x) !is.na(x) & suppressWarnings(as.numeric(as.character(x))) == 1
co <- co[!(is1(conc_cabg) | is1(mklepchir) | is1(tklepchir) | is1(pklepchir)) & year >= 2018 & year <= 2024]
co[, grp := group_of(co, "D1")]
v <- co[!is.na(grp), .(vol = .N / 7), by = .(centrum, grp)]
res <- v[, .(centra = .N, mediaan = round(median(vol), 1), q1 = round(quantile(vol, .25), 1), q3 = round(quantile(vol, .75), 1),
             laagste = round(min(vol), 1), hoogste = round(max(vol), 1)), by = grp]
out <- c("GEMIDDELD JAARVOLUME PER CENTRUM, 2018-2024 (D1, geisoleerde boogoperaties)", capture.output(print(res, row.names = FALSE)))
f_out <- file.path(out_dir("table1_flow"), "overzicht_centrumvolume.txt"); writeLines(out, f_out); cat(out, sep = "\n")
if (interactive()) try(file.show(f_out), silent = TRUE)
